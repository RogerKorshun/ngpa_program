#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <math.h>

#define NW 400 //Число элементов памяти структуры теплового распределения
#define KX (1.01) //Корректирующий множитель сохранения нормы
#define LGUP (1.5) //Степень роста сетки по энергии
#define ERN 20 //Проверяющий индекс у структур
#define NSEK 500 //Квант секунд для функции измененеия концентрации

#define PI 3.141593
#define EV_DJ (1.60218E-19) //Dj
#define KBOLC (8.6173E-5) //k Bolcman eV/K
#define NAVG (6.02214E+23) //moleculs in mole

#define E_NUCL (200.E+6) //eV \\до 204 МэВ по разным данным, вычисленно порядка 190 МэВ
#define CONST_N (2.6) //\\2.4 - 2.7 может быть указано в других источниках

#define TIME_RAD (24*3600) //time radiation example
#define P_REACT (1.E+7) //Wt
#define T_ZONE 300 //K
#define V_ZONE (20000.) //cm3
#define NP_NUMB (CONST_N * P_REACT / E_NUCL / EV_DJ) //nuetrons/second

typedef struct {
    double *volume;
    double *energy;
    long long size;
} ValDeterm;

ValDeterm* initValDeterm(long long dat_size);
void freeValDeterm(ValDeterm *data);
long long calcThermSep(ValDeterm *neutron_energy, double emin, double emax, int t);
long long datOpenFile(const char *filename, FILE **file);
long long fillCross(double *cross_el, long long size, ValDeterm *cross_energy, ValDeterm *neutron_energy);

int main()
{
	// Open cross-section data for Sm151 and Nd150
	FILE *list_file;
	FILE *file_crs1, *file_crs2;
	int numb_dat = (int)datOpenFile("list_data.dat", &list_file);
	long long i = 0;
	char string_dat[numb_dat][100];
	while (fscanf(list_file, "%s ", string_dat[i]) == 1 && i++ < numb_dat);
	fclose(list_file);

	//Memory alloceted for neutron separation and calculate its 
			i = 1;
	ValDeterm *neutron_energy = initValDeterm(NW);
	double emin = 1.E-6, emax = 0.5;
	long long size_nu_sep = calcThermSep(neutron_energy, emin, emax, T_ZONE); 

    printf("NP_NUMB: %e\n", NP_NUMB);
	printf("Nu_cnt %lld ", size_nu_sep);
	printf("sep_nu[%lld] %e 1/cm3 %e eV\n", i, neutron_energy->volume[i], neutron_energy->energy[i]);

	long long *size_elem_ar = (long long*) malloc(numb_dat*sizeof(long long));
	double *El_cnstar = (double*) malloc(numb_dat*sizeof(double));
	for(int nmb = 0; nmb < numb_dat; nmb++){
		//Read file cross-section for element
			i = 0;
		FILE *file_crs;
    	size_elem_ar[nmb] = datOpenFile(string_dat[nmb], &file_crs);
		ValDeterm *cross_energy = initValDeterm(size_elem_ar[nmb]);
		while (fscanf(file_crs, " %lf %lf", &cross_energy->energy[i], &cross_energy->volume[i]) == 2 && i++ < size_elem_ar[nmb]);
    	printf("Nd[%d] %e bn %e eV\n", ERN, cross_energy->volume[ERN], cross_energy->energy[ERN]);
		fclose(file_crs);

		//Made cross-section ready to use for neutron separation
		double *El_cross = (double *) malloc(size_nu_sep * sizeof(double));
		printf("El_size %lld\n", fillCross(El_cross, size_nu_sep, cross_energy, neutron_energy));

		//Calculate special constants for include thermal separation of neutrons
			i = 0;
		for(; i < size_nu_sep; i++) El_cnstar[nmb] += El_cross[i] * neutron_energy->volume[i];
		printf("El_const %e\n", El_cnstar[nmb]);
		free(El_cross);
		freeValDeterm(cross_energy);
	}

/////////////////////////////////////////////////////////////////////////////////////////////////////////

	//Cross-section Nd and Sm loading in memory structure
			i = 0;
    long long dat_sizeNd = datOpenFile("cross_Nd150.dat", &file_crs1);
	ValDeterm *crossNd_energy = initValDeterm(dat_sizeNd);
	while (fscanf(file_crs1, " %lf %lf", &crossNd_energy->energy[i], &crossNd_energy->volume[i]) == 2 && i++ < dat_sizeNd);
    printf("Nd[%d] %e bn %e eV\n", ERN, crossNd_energy->volume[ERN], crossNd_energy->energy[ERN]);
	fclose(file_crs1);

			i = 0;
	long long dat_sizeSm = datOpenFile("cross_Sm151.dat", &file_crs2);
	ValDeterm *crossSm_energy = initValDeterm(dat_sizeSm);
    while (fscanf(file_crs2, " %lf %lf", &crossSm_energy->energy[i], &crossSm_energy->volume[i]) == 2 && i++ < dat_sizeSm);
	printf("Sm[%d] %e bn %e eV\n", ERN, crossSm_energy->volume[ERN], crossSm_energy->energy[ERN]);
	fclose(file_crs2);
	
	//Made Nd and Sm cross-section ready to use for neutron separation
	double *Nd_cross = (double *) malloc(size_nu_sep * sizeof(double));
	long long Nd_cross_size = fillCross(Nd_cross, size_nu_sep, crossNd_energy, neutron_energy);
	printf("Nd_size %lld\n", Nd_cross_size);

	double *Sm_cross = (double *) malloc(size_nu_sep * sizeof(double));
	long long Sm_cross_size = fillCross(Sm_cross, size_nu_sep, crossSm_energy, neutron_energy);
	printf("Sm_size %lld\n", Sm_cross_size);
	
	//Calculate special constants for include thermal separation of neutrons
			i = 0;
	double Nd_const = 0;
	for(; i < size_nu_sep; i++) Nd_const += Nd_cross[i] * neutron_energy->volume[i];
	printf("Nd_const %e", Nd_const);

			i = 0;
	double Sm_const = 0;
	for(; i < size_nu_sep; i++) Sm_const += Sm_cross[i] * neutron_energy->volume[i];
	printf(" Sm_const %e\n", Sm_const);
//////////////////////////////////////////////////////////////////////////////////////////////////
	
	//Загрузка начальных концентраций
	FILE *input_El;
	int input_size = datOpenFile("input.dat", &input_El);
	double *param_El = (double*) malloc(input_size * sizeof(double));
			i = 0;
	while( fscanf(input_El, " %lf", &param_El[i]) == 1 && i++ < input_size);
	printf("%e\n", param_El[0]);
	fclose(input_El);

	//Загрузка const for времён полураспада 
		FILE *half_El;
	int half_size = datOpenFile("half.dat", &half_El);
	long long *part_El = (long long*) malloc(half_size * sizeof(long long));
			i = 0;
	while( fscanf(half_El, " %lld", &part_El[i]) == 1 && i++ < half_size);
	printf("%lld\n", part_El[1]);
	fclose(half_El);
	
	//Function change for concentration isotop
	{
		long long time_rad = 0;
		long long qwt = NSEK;
		double nu_dens = NP_NUMB / V_ZONE;
		//double *delta_n = (double *) malloc(numb_dat * sizeof(double));
		//double *delta_t = (double *) malloc(numb_dat * sizeof(double));
		while(time_rad < TIME_RAD) {
			time_rad += qwt;
			double tmp_op = 0;
			for(int j = 0; j < numb_dat; j++) tmp_op += param_El[j] * El_cnstar[j];	
			double delta_n = 0, delta_t = 0;
			for(int nmb = 0; nmb < numb_dat; nmb++) {
				double half_tmp = 1;
				if(part_El[nmb] < 9999999) half_tmp = exp(-log(2.) * NSEK/part_El[nmb]);
				if(nmb == 2) delta_n = 0;
				if(nmb == 3 || nmb == 4) {
					delta_n = 0;
					delta_t = 0;
				}
				param_El[nmb] += delta_n + delta_t;
				param_El[nmb] = (param_El[nmb] - nu_dens * qwt  * param_El[nmb] * El_cnstar[nmb] / tmp_op) * half_tmp;
				delta_n = nu_dens * qwt  * param_El[nmb] * El_cnstar[nmb] / tmp_op;
				delta_t = param_El[nmb] * (1 - half_tmp);
				if(time_rad == NSEK * 6 && nmb == 2)
					printf("time %lld n(el) %e dn %e dt %e\n",i*qwt, param_El[nmb], delta_n, delta_t);
			}
			//free(delta_n);
			//free(delta_t);
		}
	}
	//Namber of neutrons reactions in cube cm3 and change concentrations of isotops
	double nu_dens = NP_NUMB / V_ZONE;
	double t_half = 28.4 * 3600;
	long long time_rad = 0, qwt = NSEK;
	double densitySm = 0, densityNd = 7.1916/149.9173 * NAVG;
	while(time_rad < TIME_RAD) {
		time_rad += qwt;
		double tmp_op =  densityNd * Nd_const + densitySm * Sm_const;
		double half_tmp =  exp(-log(2.)*time_rad/t_half);
		densitySm += nu_dens * qwt * (1 - half_tmp) * densityNd * Nd_const / tmp_op;
		densitySm -= nu_dens * qwt * densitySm * Sm_const / tmp_op;
		densityNd -= nu_dens * qwt * densityNd * Nd_const / tmp_op;
		//if(time_rad % 5000 == 0) printf("Nd %e 1/cm3 time %lld sec %lf\n", densityNd, time_rad, densityNd*Nd_const/tmp_op);
		if(time_rad == NSEK * 6) printf("Sm %e 1/cm3 time %lld sec %lf\n", densitySm, time_rad, densityNd*Nd_const/tmp_op);
	}
	
	printf("density Sm made: %e 1/cm3 for time %lld sec\n", densitySm, time_rad);
	printf("Start Nd: %e 1/cm3, finish Nd: %e 1/cm3\n", 7.1916/149.9173*NAVG, densityNd);

	//Free all structurs
	free(Sm_cross);
	free(Nd_cross);
	freeValDeterm(crossNd_energy);
	freeValDeterm(crossSm_energy);

	freeValDeterm(neutron_energy);

	free(size_elem_ar);
	free(El_cnstar);
	free(param_El);
	free(part_El);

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

// Функция для открытия файла и подсчёта строк
long long datOpenFile(const char *filename, FILE **file) {
    *file = fopen(filename, "r");
    if (*file == NULL) {
        perror("Unable to open file!");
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
        } emin_j--;
        double delta_cross = (cross_energy->volume[emax_j] - cross_energy->volume[emin_j]) * (val_eng - cross_energy->energy[emin_j]);
        cross_el[ind] = cross_energy->volume[emin_j] + delta_cross/(cross_energy->energy[emax_j] - cross_energy->energy[emin_j]);
        if (ind == ERN) printf("cross_el[%lld] %e bn %e eV ", ind, cross_el[ind], val_eng);
    }
    return ind;
}
