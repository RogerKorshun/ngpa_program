#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <math.h>

#define NW 400 //Число элементов доступной памяти структуры теплового распределения
#define KX (1.01) //Корректирующий множитель сохранения нормы
#define LGUP (1.5) //Степень роста сетки по энергии
#define ERN 20 //Проверяющий индекс у структур
#define NSEK 100 //Квант секунд для функции изменения концентрации
#define NSTR 200 //Number of chars for string load
#define NOUT 100 //Число шагов по времени

#define PI 3.141593
#define EV_DJ (1.60218E-19) //Dj
#define KBOLC (8.6173E-5) //k Bolcman eV/K
#define NAVG (6.02214E+23) //moleculs in mole

#define E_NUCL (200.E+6) //eV \\до 204 МэВ по разным данным, вычисленно порядка 190 МэВ
#define CONST_N (2.6) //\\2.4 - 2.7 может быть указано в других источниках

#define TIME_RAD (48*3600) //time radiation example
#define P_REACT (1.E+7) //Wt
#define T_ZONE (300.) //K
#define V_ZONE (20000.) //cm3
#define NP_NUMB (CONST_N * P_REACT / E_NUCL / EV_DJ) //nuetrons/second

typedef struct {
    double *volume;
    double *energy;
    long long size;
} ValDeterm;
typedef struct {
	long long *size;
	double *cnst;
	double *dens;
	long long *thlf;
	short *dn;
	short *dt;
	int numb;
} ParElem;

ValDeterm* initValDeterm(long long dat_size);
ParElem* initParElem(int numb_element);
void freeValDeterm(ValDeterm *data);
void freeParElem(ParElem *data);
long long calcThermSep(ValDeterm *neutron_energy, double emin, double emax, int t);
long long datOpenFile(const char *filename, FILE **file);
long long fillCross(double *cross_el, long long size, ValDeterm *cross_energy, ValDeterm *neutron_energy);
long long funcEvolutlist(ParElem *list_El, long long time_rad);

int main()
{
	// Open cross-section data for Sm151 and Nd150
	FILE *list_file;

	int numb_dat = (int)datOpenFile("list_data.dat", &list_file);
	long long i = 0;
	char string_dat[numb_dat][NSTR];
	while(i < numb_dat && fgets(string_dat[i], NSTR, list_file) != NULL) {
        size_t len = strlen(string_dat[i]);
        if (len > 0 && string_dat[i][len - 1] == '\n') string_dat[i++][len - 1] = '\0';
    }
	fclose(list_file);

	//Memory alloceted for neutron separation and calculate its 
	ValDeterm *neutron_energy = initValDeterm(NW);
	double emin = 1.E-6, emax = 0.5;
	long long size_nu_sep = calcThermSep(neutron_energy, emin, emax, T_ZONE); 

    printf("NP_NUMB: %e\n", NP_NUMB);
	printf("Nu_cnt %lld ", size_nu_sep);
	printf("sep_nu[1] %e 1/cm3 %e eV\n", neutron_energy->volume[1], neutron_energy->energy[1]);

	ParElem *list_El = initParElem(numb_dat);

	for(int nmb = 0; nmb < list_El->numb; nmb++) {
		FILE *file_crs;
		char file_open[NSTR] = {0};
		sscanf(string_dat[nmb], "%99s\t%lf\t%lld\t%hd\t%hd", file_open, &list_El->dens[nmb], &list_El->thlf[nmb], &list_El->dn[nmb], &list_El->dt[nmb]);

		//Fill value in cross energy structure
			i = 0;
    	list_El->size[nmb] = datOpenFile(file_open, &file_crs);
		ValDeterm *cross_energy = initValDeterm(list_El->size[nmb]);
		while(fscanf(file_crs, " %lf %lf", &cross_energy->energy[i], &cross_energy->volume[i]) == 2 && i++ < list_El->size[nmb]);
    	printf("Nd[%d] %e bn %e eV\n", ERN, cross_energy->volume[ERN], cross_energy->energy[ERN]);
		fclose(file_crs);

		//Made cross-section ready to use for neutron separation
		double *El_cross = (double *) malloc(size_nu_sep * sizeof(double));
		printf("El_size %lld\n", fillCross(El_cross, size_nu_sep, cross_energy, neutron_energy));

		//Calculate special constants for include thermal separation of neutrons
			i = 0;
		for(; i < size_nu_sep; i++) list_El->cnst[nmb] += El_cross[i] * neutron_energy->volume[i];
		printf("El_const %e\n", list_El->cnst[nmb]);
		free(El_cross);
		freeValDeterm(cross_energy);
	}

	//Open output.dat for load value of concentration
	FILE* file_out;
	file_out = fopen("output.dat", "w");
    if (file_out == NULL) {
        perror("Ошибка открытия output.dat файла");
        return -1;
    }

	//Activade material some time of radiation
			i = 0;
	while(i < TIME_RAD) {
		i += NSEK * funcEvolutlist(list_El, NSEK*NOUT);
		fprintf(file_out, "%lld", i);
    	for(int i = 0; i < numb_dat; ++i) fprintf(file_out, "\t%e", list_El->dens[i]);
    	fprintf(file_out, "\n");
	}

	printf("Time %lld list_El[2] concentration of isotop %e \n", i, list_El->dens[2]);
	fclose(file_out);

	//Free mamory
	freeValDeterm(neutron_energy);
	freeParElem(list_El);

	return 0;
}

// Функция для инициализации структуры
ValDeterm* initValDeterm(long long dat_size) {
    ValDeterm *data = (ValDeterm *)malloc(sizeof(ValDeterm));
    if (data == NULL) {
        perror("Unable to allocate memory for CrossSectionData!");
        return NULL;
    }

    data->volume = (double *)malloc(dat_size * sizeof(double));
    if (data->volume == NULL) {
        perror("Unable to allocate memory for cross_iso!");
        free(data);
        return NULL;
    }

    data->energy = (double *)malloc(dat_size * sizeof(double));
    if (data->energy == NULL) {
        perror("Unable to allocate memory for cross_energy!");
        free(data->volume);
        free(data);
        return NULL;
    }

    data->size = dat_size;
    return data;
}

// Функция для освобождения памяти, выделенной для структуры
void freeValDeterm(ValDeterm *data) {
    if (data) {
        free(data->volume);
        free(data->energy);
        free(data);
    }
}

//Inition all parameters for elements
ParElem* initParElem(int numb_element){
	ParElem *data = (ParElem *)malloc(sizeof(ParElem));
    if (data == NULL) {
        perror("Unable to allocate memory for Elements parametrs date!");
        return NULL;
    }

	data->size = (long long *)malloc(numb_element * sizeof(long long));
    data->cnst = (double *)malloc(numb_element * sizeof(double));
    data->dens = (double *)malloc(numb_element * sizeof(double));
	data->thlf = (long long *)malloc(numb_element * sizeof(long long));
	data->dn = (short *)malloc(numb_element * sizeof(short));
	data->dt = (short *)malloc(numb_element * sizeof(short));
    data->numb = numb_element;

    return data;
}

// Free memory for elements parametr
void freeParElem(ParElem *data) {
	if (data) {
		free(data->size);
		free(data->cnst);
		free(data->dens);
		free(data->thlf);
		free(data->dn);
		free(data->dt);
		free(data);
	}
}

// Функция для открытия файла и подсчёта строк
long long datOpenFile(const char *filename, FILE **file) {
    *file = fopen(filename, "r");
    if (*file == NULL) {
        perror("Ошибка открытия -----.dat файла");
        return -1;
    }
    
    long long line_count = 0;
    int ch;
    while ((ch = fgetc(*file)) != EOF) if (ch == '\n') line_count++;
    rewind(*file);

	printf("%s %lld ", filename, line_count);
    return line_count;
}

// Функция расчёта распределения нейтронов на логарифмической сетке
long long calcThermSep(ValDeterm *neutron_energy, double emin, double emax, int t) {
    double val_e = 0, sum = 0, maxv_bolc;
    double delta_e = emin;
    long long cnt = 1;
    
    while(emin < emax) {
        val_e = emin;
        neutron_energy->energy[cnt] = val_e;
        maxv_bolc = 2*sqrt(1/PI) * sqrt(val_e) / pow(KBOLC*t, 1.5) * exp(-val_e/(KBOLC*t));
        emin += delta_e * pow(cnt, LGUP);
        neutron_energy->volume[cnt] = NP_NUMB * maxv_bolc * delta_e * pow(cnt, LGUP) / KX;
        sum += neutron_energy->volume[cnt++];
    }

    printf("Total summa: %e ", sum);
    return cnt;
}

//Функция для занесения значений сечения в соответсвии с сеткой в распределении нейтронов
long long fillCross(double *cross_el, long long size, ValDeterm *cross_energy, ValDeterm *neutron_energy) {
    long long ind = 1;

    for (; ind < size; ind++) {
        long long emin_j = 0, emax_j = cross_energy->size - 1;
        double val_eng = neutron_energy->energy[ind];

        while (emin_j < emax_j) {
            long long mid = emin_j + (emax_j - emin_j) / 2;
            if (cross_energy->energy[mid] < val_eng) emin_j = mid + 1;
            else emax_j = mid;
        }
		emin_j--;

        double delta_cross = (cross_energy->volume[emax_j] - cross_energy->volume[emin_j]) * (val_eng - cross_energy->energy[emin_j]);
        cross_el[ind] = cross_energy->volume[emin_j] + delta_cross/(cross_energy->energy[emax_j] - cross_energy->energy[emin_j]);
        if (ind == ERN) printf("cross_el[%lld] %e bn %e eV ", ind, cross_el[ind], val_eng);
    }

    return ind;
}

//Функция для подсчёта изменения концентраций листа изотопов за время облучения
long long funcEvolutlist(ParElem *list_El, long long t_rad) {
	long long time_rad = 0, cnt = 0;
	long long qwt = NSEK;
	double *delta_n = (double *) malloc(list_El->numb * sizeof(double));
	double *delta_t = (double *) malloc(list_El->numb * sizeof(double));
	double nu_dens = NP_NUMB / V_ZONE;

	while(time_rad < t_rad) {
		cnt++;
		time_rad += qwt;
		double tmp_op = 0;
		for(int nmb = 0; nmb < list_El->numb; nmb++) tmp_op += list_El->dens[nmb] * list_El->cnst[nmb];

		for(int nmb = 0; nmb < list_El->numb; nmb++) {
			double half_tmp = 1;
			if(list_El->thlf[nmb] < 9999999) half_tmp = exp(-log(2.) * qwt/list_El->thlf[nmb]);
			if(list_El->dn[nmb] < 0) delta_n[nmb] = 0;
			else delta_n[nmb] = delta_n[list_El->dn[nmb]];
			if(list_El->dt[nmb] < 0) delta_t[nmb] = 0;
			else delta_t[nmb] = delta_t[list_El->dt[nmb]];
			list_El->dens[nmb] += delta_n[nmb] + delta_t[nmb];
			delta_n[nmb] = nu_dens * qwt  * list_El->dens[nmb] * list_El->cnst[nmb] / tmp_op;
			list_El->dens[nmb] = (list_El->dens[nmb] - delta_n[nmb]) * half_tmp;
			delta_t[nmb] = list_El->dens[nmb] * (1 - half_tmp);
			if(time_rad == NSEK * ERN && nmb == 2) printf("time %lld n(el) %e dn %e dt %e\n", time_rad, list_El->dens[nmb], delta_n[nmb], delta_t[nmb]);
		}
	}
	free(delta_n);
	free(delta_t);

	return cnt;
}
