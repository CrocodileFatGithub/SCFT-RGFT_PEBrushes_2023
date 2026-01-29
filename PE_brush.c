/**********************************************************************/
/************************* length unit b0 *****************************/

#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include<time.h>

#include</share/apps/software/fftw-3.3.8/include/fftw3.h>


#define Pi 3.141592653589
#define Pi_sqrt pow(Pi,0.5)
#define Pi_2 Pi*2.0
#define Pi_4 Pi*4.0


double freeE(double *wA,double *wB, double *phA,double *phB,double *eta);

double getConc_DiscreteGaussian(double *phlA,double *phlB,double *wA,double *wB,double *eta);

//void sovChain_DiscreteGaussian(double **g,double **w,int ns,int sign);
void sovChain_DiscreteGaussian_CosineFFT(double **g,double *g_in,double **w,int ns,int sign);

void solve_PB(double *eta);
void solve_pot_elec_ADI();
void solve_pot_elec_ADI_linearized();


void solve_PB_CosineFFT(double *eta);
void solve_PB_linearized_CosineFFT(double *eta);


void solve_eq_tridiag(int n,double *in,double *out,double **aij);        //  Reflection BC at left end; natural BC at right end //
void solve_eq_tridiag_1st(int n,double *in,double *out,double **aij);    //  Reflection BC at both ends //
void solve_eq_tridiag_2nd(int n,double *in,double *out,double **aij);    //  Natural BC at both ends //

void write_ph(double *phA,double *phB);
void write_W(double *wA,double *wB,double *eta);
void write_elec();
void write_u();

void function_Erf();
void function_Gauss();


void find_H_brush(double *phA);


//void getSelfenergy_1D();
void getSelfenergy();
void get_u_Short();
void get_u_Long();

void get_u_Long_trial();

void solve_Green(int n,double *gA,double *gB,double gC,double gD,int gj); // 1D //
void solve_Green_ADI(int nx,int ny,int nz,double *f_in,double *f_out,double *kappa_term);


void Simpson_integral(int n,double h_simp,double *y_simp);
void Simpson_integral_diff_h(int n,double *h_simp,double *y_simp);


void PB_err_check();


//void check_CosineFFT();



int MaxIT;  //Maximum iteration steps


int Nx,Ny,Nz;
int NyNz;
int NxNyNz;
int NxNyNz_yz_minus;

int Nx2,Ny2,Nz2;

double lx,ly,lz;
double dx,dy,dz;
double dxdy,dxdz;
double dxyz;

double A_yz;

double dx_sq;


int Nx_LG;
int NxNyNz_LG;
double lx_LG; // larger box for psi calculation //


double lx_LG_old;
int Nx_LG_old;
int NxNyNz_LG_old;


double lx_old;
int Nx_old;
int NxNyNz_old;




double A_r;
double Sm1,Sm2,wopt,wcmp;

double Q1,Q2;


//double *wA,*wB,*eta,*phA,*phB;

double dens_graft;
double chi;
int np_y,np_z,np;
int Nm,Nm_half;
double p0,b0,v0;
double b0_sq;
double zs;
int Ns0;
double ds0;

double H0,V_p;
double H_brush,V_brush;
int j_grafting_site;
double *rx;
//double *dx_rx_plus,*dx_rx_minus;
double *rx_sq;

double q0,q0_sq;

double mu_s;

double free_elec_ion_bulk;

double rsqt;
double integ_cons;

int iter;

/// electric ///
double Z_minus,Z_plus;
double *pot_elec,*rho_elec;
double *rho_elec_plus,*rho_elec_minus,*rho_elec_polym;
//double *field_elec,*field_elec_sq;
double *eps_prof,*eps_r_prof;
double fugac_plus,fugac_minus;
double c0_plus,c0_minus;
double c0_scale;
double eps_0,eps_r_P,eps_r_S,eps_P,eps_S;

double delt_PS_v0;

double L_Deby_S,L_Bjer_S;
double multip_Deby,multip_Deby_y;

double Length,Temp,Charge,kbT;  // SI unit //




// Self energy //
double a_plus,a_minus;
double v_plus,v_minus;
double v_plus_ratio,v_minus_ratio;
double u1_plus,u1_minus;
double u2_plus,u2_minus;
double *u_plus,*u_minus;
int SelfEnergy_type;


double kappa_bulk,kappa_sq_bulk;
double *kappa,*kappa_sq;  // inverse local Debye length //
double a_kap_Pi;  // a*kappa/Pi_sqrt //

int N_Erf;
double *x_Erf,*y_Erf,*y_Erfc;
int i_Erf;
double dx_Erf;

double wopt_u;
//////////////////


double wopt_PB,Sm_PB,err_PB;
int MaxIT_PB;

double wopt_ADI,Sm_ADI;
int MaxIT_ADI;
///////////////


double tt_mask;
//////////////////////////////



//////////////////////
	double freeEnergy,freeOld;
	double freeW,freeU,freeS,free_elec,freeDiff;
	double free_elec_polym,free_elec_laplace,free_elec_ion;
	double free_eta;



double phB_bulk,eta_bulk;

int PB_step;

double e1,e2,e3,e4,e5,e6,e7,e8,e9,e10,e11,e12;


double eps_r_W,Delta_image;
double eps_ratio_WS;


/////// Green's function ////////
int G_Nk;  // discretization number in k-space //
double G_k_max;  // cutoff in k-space // 
double G_dk_log;
double *G_dk,*G_k;
double G_out;
double *u_plus_S,*u_minus_S;
double *u_plus_L,*u_minus_L;

double gk,gk_sq;

double *G_diff_k,*G_diff_k_exact;

double G_diff_k_sum;

int SelfEnergy_long;

	////// 3D /////
	double **f_Green,**f_Green0;
	int MaxIT_Green_ADI;

	double R_Green;
	int Nx_Green_half,Ny_Green_half,Nz_Green_half;
	int Nx_Green,Ny_Green,Nz_Green;
	int NxNyNz_Green;

	int Step_u_L;
	///////////////

/////////////////////////////////


///////// surface charge ////////
double Chg_surf;
/////////////////////////////////






double err_max_Laplace_Pot;
double *err_Laplace_Pot;


/////// Gaussian func ////////
int N_Gauss;
double *x_Gauss,*f_Gauss;
int i_Gauss;
double dx_Gauss;

double Gauss_prefactor_3D;

double Rmax_Gauss;
int Nmax_Gauss;
//////////////////////////////


double func_out_Simpson;


///// self-energy for polymer /////
double Z_polym;

double a_polym;
double *u_polym,*u_polym_S,*u_polym_L;
double **wA_tot;
///////////////////////////////////



//////////// partially charged polymer ///////////
int Nm_chg;
int Nm_chg_check;
int step_chg,step_chg_half;
double f_chg;

int *chg_index;
double *phA_chg;
//////////////////////////////////////////////////




//////////// with counterion ///////////
int N_ctr;
double Z_ctr;
double a_ctr,v_ctr,v_ctr_ratio;
double *u_ctr,*u_ctr_S,*u_ctr_L;
double u2_ctr;
double *rho_elec_ctr;

double Q_ctr;
////////////////////////////////////////


double u_plus_ref,u_minus_ref,u_polym_ref,u_ctr_ref;  // to rescale self energy input //







///////////// Cosine FFT /////////////
double *kx,*ky,*kz;
double *kx_sq,*ky_sq,*kz_sq;
double *kyz,*kxyz;
double *connect_k;  // connection function //

double *kx_LG;
double *kx_sq_LG;
double *kxyz_LG;
//////////////////////////////////////


int ADI_Linear;




////////// immobile grafting //////////
double logQ1;
int *grf_SiteY,*grf_SiteZ;

int SpaceY,SpaceZ;
int SpaceY_half,SpaceZ_half;
//////////////////////////////////////


double Z_plus_sq,Z_minus_sq,Z_polym_sq,Z_ctr_sq;


int grf_type; // "1" for discrete; "0" for continous //
 




char FEname[30],phname[30],phname_elec[30],phname_u[30],Wname[30];

int main(int argc, char **argv)
{
	double *wA,*wB,*eta,*phA,*phB;
	int i,j,k,in,iseed=-3;
	long jk,ijk;
	long ijk1;
	int ip_site,j_site,k_site;
	int i1,i2;

	int is;

	double kb0;

	double xx,yy,zz,rsqt;
	double R0;



	double *wA_old,*wB_old,*eta_old;
	double *pot_elec_old,*rho_elec_plus_old,*rho_elec_minus_old,*rho_elec_ctr_old;
	double *u_plus_old,*u_minus_old,*u_polym_old,*u_ctr_old;

	double wA_END,wB_END,eta_END;
	double pot_elec_END,rho_elec_plus_END,rho_elec_minus_END,rho_elec_ctr_END;
	double u_plus_END,u_minus_END,u_polym_END,u_ctr_END;




	FILE *fp;
	char comment[201];
	srand48(iseed);





	fp=fopen("ab.txt","r");
	fscanf(fp,"%d",&MaxIT);
	fscanf(fp,"%d,%d,%d,%d,%d",&in,&SelfEnergy_type,&SelfEnergy_long,&ADI_Linear,&grf_type);		//in=1: idens_graftuting configuration is given;
	fscanf(fp,"%d,%d,%d",&Ny,&Nz,&Nx);
	fscanf(fp,"%lf,%lf,%lf,%lf",&ly,&lz,&lx,&lx_old);
	fscanf(fp,"%lf,%lf",&lx_LG,&lx_LG_old);
	fscanf(fp,"%lf,%lf",&chi,&Chg_surf);
	fscanf(fp,"%d,%d",&Nm,&Nm_chg);
	fscanf(fp,"%d,%d,%lf",&np_y,&np_z,&dens_graft);
	fscanf(fp,"%lf,%lf",&b0,&v0);
	fscanf(fp,"%lf,%lf,%lf",&eps_r_P,&eps_r_S,&eps_r_W);
	fscanf(fp,"%lf,%lf",&c0_plus,&c0_minus);
	fscanf(fp,"%lf,%lf,%lf",&Z_plus,&Z_minus,&Z_polym);
	fscanf(fp,"%lf,%lf,%lf,%lf",&a_plus,&a_minus,&a_polym,&a_ctr);
	fscanf(fp,"%lf,%lf",&Length,&Temp);
	fscanf(fp,"%s",FEname);		//output file name for parameters;
	fscanf(fp,"%s",phname);		//output file name for configuration;
	fscanf(fp,"%s",phname_elec);		//output file name for configuration;
	fscanf(fp,"%s",phname_u);		//output file name for configuration;
	fscanf(fp,"%s",Wname);		//output file name for W field;
	fscanf(fp,"%lf",&A_r);
	fscanf(fp,"%lf,%lf",&wopt,&wcmp);
	fscanf(fp,"%lf,%lf",&Sm1,&Sm2);
	fscanf(fp,"%lf,%lf,%d",&wopt_PB,&Sm_PB,&MaxIT_PB);
	fscanf(fp,"%d",&PB_step);
		fscanf(fp,"%lf,%lf,%d",&wopt_u,&G_k_max,&G_Nk);
	fscanf(fp,"%lf,%d,%d",&R_Green,&MaxIT_Green_ADI,&Step_u_L);
	fclose(fp);






	dx=lx/Nx;
	dy=ly/Ny;
	dz=lz/Nz;

	dxdy=pow((dx/dy),2);
	dxdz=pow((dx/dz),2);

	dxyz=dx*dy*dz;

	dx_sq=dx*dx;

	A_yz=ly*lz;


	np=np_y*np_z;

	if(grf_type==1)dens_graft=1.0*np/A_yz;
	printf("dens_graft=%10.3e\n",dens_graft);


	SpaceY=Ny/np_y;
	SpaceZ=Nz/np_z;

	SpaceY_half=SpaceY/2;
	SpaceZ_half=SpaceZ/2;

	//printf("SpaceY=%d,SpaceY_half=%d\n",SpaceY,SpaceY_half);exit(0);



	Nm_half=Nm/2;


	Nx_LG=(int)(lx_LG/dx);
	Nx_LG_old=(int)(lx_LG_old/dx);
	printf("lx_LG=%10.3e,Nx_LG=%d\n",lx_LG,Nx_LG);printf("lx_LG_old=%10.3e,Nx_LG_old=%d\n",lx_LG_old,Nx_LG_old); //exit(0);


	Nx_old=(int)(lx_old/dx);
	printf("lx=%10.3e,Nx=%d\n",lx,Nx);printf("lx_old=%10.3e,Nx_old=%d\n",lx_old,Nx_old); //exit(0);




	NyNz=Ny*Nz;
	NxNyNz=Nx*Ny*Nz;

	NxNyNz_yz_minus=Nx*(Ny-1)*(Nz-1);

	NxNyNz_LG=Nx_LG*Ny*Nz;

	NxNyNz_LG_old=Nx_LG_old*Ny*Nz;

	NxNyNz_old=Nx_old*Ny*Nz;



	Nx2=Nx*2;
	Ny2=Ny*2;
	Nz2=Nz*2;



	wA=(double *)malloc(sizeof(double)*NxNyNz);
	wB=(double *)malloc(sizeof(double)*NxNyNz);
	phA=(double *)malloc(sizeof(double)*NxNyNz);
	phA_chg=(double *)malloc(sizeof(double)*NxNyNz);

	chg_index=(int *)malloc(sizeof(double)*(Nm+1));



	if(Nm_chg==0)
	{
		for(is=0;is<=Nm;is++)
		{
			chg_index[is]=0;
		}

		Nm_chg_check=0;
	}
	else if(Nm_chg<=Nm_half)
	{
		for(is=0;is<=Nm;is++)
		{
			chg_index[is]=0;
		}

		step_chg=(int)(1.0*Nm/Nm_chg);

		step_chg_half=(int)(0.5*step_chg);


		Nm_chg_check=0;
		for(is=step_chg_half;is<=Nm;is+=step_chg)
		{
			chg_index[is]=1;
			Nm_chg_check+=1;
		}
	}
	else if(Nm_chg<Nm)
	{
		for(is=1;is<=Nm;is++)
		{
			chg_index[is]=1;
		}

		step_chg=(int)(1.0*Nm/(Nm-Nm_chg));

		step_chg_half=(int)(0.5*step_chg);


		Nm_chg_check=Nm;
		for(is=step_chg_half;is<=Nm;is+=step_chg)
		{
			chg_index[is]=0;
			Nm_chg_check-=1;
		}
	}
	else // Nm_chg==Nm
	{
		for(is=1;is<=Nm;is++)
		{
			chg_index[is]=1;
		}

		Nm_chg_check=Nm;
	}


	/*
	///////// check /////////
	Nm_chg_check=0;
	for(is=0;is<=Nm;is++)
	{
		if(is<=5)
		{
			chg_index[is]=0;
		}
		else
		{
			chg_index[is]=1;

			Nm_chg_check+=1;
		}
	}
	/////////////////////////
	*/



	
	//Z_ctr=-Z_polym/abs(Z_polym);
	if(Z_polym>0)
	{
		Z_ctr=-1.0;
	}
	else
	{
		Z_ctr=1.0;
	}
	N_ctr=Nm_chg_check*(-Z_polym/Z_ctr);

	printf("Z_polym=%10.2e,Z_ctr=%10.2e\n",Z_polym,Z_ctr);//exit(0);
	printf("Nm_chg=%d,Nm_chg_check=%d,N_ctr=%d\n",Nm_chg,Nm_chg_check,N_ctr);

	f_chg=1.0*Nm_chg_check/Nm;
	printf("f_chg=%10.3e\n",f_chg);


	fp=fopen("chg_index_check.dat","w");
	for(is=0;is<=Nm;is++)
	{
		fprintf(fp,"%d %d\n",is,chg_index[is]);
	}
	fclose(fp);


	Z_plus_sq=Z_plus*Z_plus;
	Z_minus_sq=Z_minus*Z_minus;

	//Z_polym_sq=Z_polym*Z_polym;
	if(Z_polym>0)
	{
		Z_polym_sq=Z_polym*1.0*1.0;  // regarded as Z_polym monovalent charges //
	}
	else
	{
		Z_polym_sq=-Z_polym*1.0*1.0;  // regarded as Z_polym monovalent charges //
	}
	
	Z_ctr_sq=Z_ctr*Z_ctr;





	rx=(double *)malloc(sizeof(double)*Nx_LG);
	rx_sq=(double *)malloc(sizeof(double)*Nx_LG);


	phB=(double *)malloc(sizeof(double)*NxNyNz);

	eta=(double *)malloc(sizeof(double)*NxNyNz);


	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		eta[ijk]=0.0;
	}



	pot_elec=(double *)malloc(sizeof(double)*NxNyNz_LG);

	if(in==3)
	{
		for(ijk=0;ijk<NxNyNz_LG;ijk++)
		{
			pot_elec[ijk]=0.0;  // initial //
		}
	}


	rho_elec=(double *)malloc(sizeof(double)*NxNyNz_LG);
	rho_elec_plus=(double *)malloc(sizeof(double)*NxNyNz_LG);
	rho_elec_minus=(double *)malloc(sizeof(double)*NxNyNz_LG);
	rho_elec_polym=(double *)malloc(sizeof(double)*NxNyNz_LG);  // in smaller box //
	rho_elec_ctr=(double *)malloc(sizeof(double)*NxNyNz_LG);

	//field_elec=(double *)malloc(sizeof(double)*NxNyNz_LG);
	//field_elec_sq=(double *)malloc(sizeof(double)*NxNyNz_LG);

	eps_prof=(double *)malloc(sizeof(double)*NxNyNz_LG);
	eps_r_prof=(double *)malloc(sizeof(double)*NxNyNz_LG);

	err_Laplace_Pot=(double *)malloc(sizeof(double)*NxNyNz_LG);



	u_plus=(double *)malloc(sizeof(double)*NxNyNz);
	u_minus=(double *)malloc(sizeof(double)*NxNyNz);
	u_polym=(double *)malloc(sizeof(double)*NxNyNz);
	u_ctr=(double *)malloc(sizeof(double)*NxNyNz);


	u_plus_S=(double *)malloc(sizeof(double)*NxNyNz);
	u_minus_S=(double *)malloc(sizeof(double)*NxNyNz);
	u_polym_S=(double *)malloc(sizeof(double)*NxNyNz);
	u_ctr_S=(double *)malloc(sizeof(double)*NxNyNz);


	kappa=(double *)malloc(sizeof(double)*NxNyNz);
	kappa_sq=(double *)malloc(sizeof(double)*NxNyNz);


	/*
	for(ijk1=0;ijk1<NxNyNz;ijk1++)
	{
		for(ijk=0;ijk<NxNyNz;ijk++)
		{
			f_Green[ijk1][ijk]=0.0;
			f_Green0[ijk1][ijk]=0.0;
		}
	}
	*/



	wA_tot=(double **)malloc(sizeof(double)*NxNyNz);
	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		wA_tot[ijk]=(double *)malloc(sizeof(double)*(Nm+1));
	}


	/////// Error function ///////
	N_Erf=400000;
	dx_Erf=40.0/N_Erf;

	x_Erf=(double *)malloc(sizeof(double)*N_Erf);
	y_Erf=(double *)malloc(sizeof(double)*N_Erf);
	y_Erfc=(double *)malloc(sizeof(double)*N_Erf);

	function_Erf();





	Charge=1.6e-19;
	kbT=1.38e-23*Temp;

	c0_scale=6.022e23*1e3*pow(Length,3.0);

	c0_plus*=c0_scale;  // dimensionless cation concentration //
	c0_minus*=c0_scale;  // dimensionless anion concentration //
	eps_0=8.854e-12*kbT*Length/(Charge*Charge);  // dimensionless permittivity in vaccum //
	eps_P=eps_0*eps_r_P;  // dimensionless dielectric constant of polymer //
	eps_S=eps_0*eps_r_S;  // dimensionless dielectric constant of solvent //
	L_Bjer_S=1.0/(Pi_4*eps_0*eps_r_S);  // dimensionless Bjerrum length in solvent //
	L_Deby_S=sqrt(eps_0*eps_r_S/(Z_plus_sq*c0_plus+Z_minus_sq*c0_minus));  // dimensionless Debye length in solvent //

	kappa_bulk=1.0/L_Deby_S;
	kappa_sq_bulk=kappa_bulk*kappa_bulk;


	//b0=1.0;
	b0_sq=b0*b0;


	p0=pow(b0,3.0)/v0;

	V_p=1.0*Nm*v0;
	H0=V_p*dens_graft;



	v_plus=0.0; //4.0*Pi/3*pow(a_plus,3.0);
	v_minus=0.0; //4.0*Pi/3*pow(a_minus,3.0);
	v_ctr=0.0; //4.0*Pi/3*pow(a_ctr,3.0);



	v_plus_ratio=v_plus/v0;
	v_minus_ratio=v_minus/v0;
	v_ctr_ratio=v_ctr/v0;


	Delta_image=(eps_r_S-eps_r_W)/(eps_r_S+eps_r_W);
	eps_ratio_WS=eps_r_W/eps_r_S;





	j_grafting_site=0; //(int)(0.10/dx);
	//printf("j_grafting_site=%d\n",j_grafting_site);exit(0);

	integ_cons=dxyz/v0;
	//printf("integ_cons=%10.3e\n",integ_cons);




	phB_bulk=1.0-v_plus*c0_plus-v_minus*c0_minus;
	zs=phB_bulk*exp(-phB_bulk);
	mu_s=log(zs);

	eta_bulk=-1.0; // without ion volume //



	delt_PS_v0=0.5*(eps_P-eps_S)*v0;

	
	a_kap_Pi=a_plus*kappa_bulk/Pi_sqrt;
	i_Erf=(int)(a_kap_Pi/dx_Erf);

	u2_plus=1.0/a_plus;   // Born term //
	u2_plus-=kappa_bulk*exp(a_kap_Pi*a_kap_Pi)*y_Erfc[i_Erf];  // correlation term //
	u2_plus*=Z_plus_sq/eps_r_S*28.47;


	a_kap_Pi=a_minus*kappa_bulk/Pi_sqrt;
	i_Erf=(int)(a_kap_Pi/dx_Erf);

	u2_minus=1.0/a_minus;   // Born term //
	u2_minus-=kappa_bulk*exp(a_kap_Pi*a_kap_Pi)*y_Erfc[i_Erf];  // correlation term //
	u2_minus*=Z_minus_sq/eps_r_S*28.47;


	a_kap_Pi=a_ctr*kappa_bulk/Pi_sqrt;
	i_Erf=(int)(a_kap_Pi/dx_Erf);

	u2_ctr=1.0/a_ctr;   // Born term //
	u2_ctr-=kappa_bulk*exp(a_kap_Pi*a_kap_Pi)*y_Erfc[i_Erf];  // correlation term //
	u2_ctr*=Z_ctr_sq/eps_r_S*28.47;




	////////////// Green's function /////////////
	/*
	G_dk_log=log(G_k_max)/G_Nk;  //printf("G_dk_log=%10.4e\n",G_dk_log); exit(0);
	G_k=(double *)malloc(sizeof(double)*G_Nk);
	G_dk=(double *)malloc(sizeof(double)*G_Nk);

	G_diff_k=(double *)malloc(sizeof(double)*G_Nk);
	G_diff_k_exact=(double *)malloc(sizeof(double)*G_Nk);

	for(k=0;k<G_Nk;k++)
	{
		G_k[k]=exp(k*G_dk_log)-1.0; //printf("%d %10.4e\n",k,G_k[k]);
	}

	for(k=0;k<G_Nk-1;k++)
	{
		G_dk[k]=G_k[k+1]-G_k[k]; //printf("%d %10.4e\n",k,G_dk[k]);
	}

	u_plus_L=(double *)malloc(sizeof(double)*Nx);
	u_minus_L=(double *)malloc(sizeof(double)*Nx);
	u_polym_L=(double *)malloc(sizeof(double)*Nx);
	u_ctr_L=(double *)malloc(sizeof(double)*Nx);
	*/


	Nx_Green_half=(int)(R_Green/dx);
	Ny_Green_half=(int)(R_Green/dy);
	Nz_Green_half=(int)(R_Green/dz);

	Nx_Green=2*Nx_Green_half;
	Ny_Green=2*Ny_Green_half;
	Nz_Green=2*Nz_Green_half;

	NxNyNz_Green=Nx_Green*Ny_Green*Nz_Green;



	f_Green=(double **)malloc(sizeof(double)*NxNyNz);
	f_Green0=(double **)malloc(sizeof(double)*NxNyNz);
	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		f_Green[ijk]=(double *)malloc(sizeof(double)*NxNyNz_Green);
		f_Green0[ijk]=(double *)malloc(sizeof(double)*NxNyNz_Green);
	}


	u_plus_L=(double *)malloc(sizeof(double)*NxNyNz);
	u_minus_L=(double *)malloc(sizeof(double)*NxNyNz);
	u_polym_L=(double *)malloc(sizeof(double)*NxNyNz);
	u_ctr_L=(double *)malloc(sizeof(double)*NxNyNz);
	/////////////////////////////////////////////



	if(SelfEnergy_type==1)
	{
		/*
		fugac_plus=c0_plus*exp(u2_plus);
		fugac_minus=c0_minus*exp(u2_minus);
		*/
		
		fugac_plus=c0_plus*exp(u2_plus-v_plus_ratio*phB_bulk);
		fugac_minus=c0_minus*exp(u2_minus-v_plus_ratio*phB_bulk);
		
	}
	else
	{
		fugac_plus=c0_plus*exp(-v_plus_ratio*phB_bulk);
		fugac_minus=c0_minus*exp(-v_plus_ratio*phB_bulk);
	}


	for(i=0;i<Nx_LG;i++)
	{
		rx[i]=i*dx;
		rx_sq[i]=rx[i]*rx[i];
	}




	/////// Gaussian function ///////
	Gauss_prefactor_3D=pow(3.0/(Pi_2*b0_sq),1.5);
	//printf("Gauss_prefactor_3D=%10.3e\n",Gauss_prefactor_3D);exit(0);

	Rmax_Gauss=2.5*b0;
	Nmax_Gauss=(int)(Rmax_Gauss/dx)+2;

	N_Gauss=50000;
	dx_Gauss=5.0*b0/N_Gauss;

	x_Gauss=(double *)malloc(sizeof(double)*N_Gauss);
	f_Gauss=(double *)malloc(sizeof(double)*N_Gauss);

	function_Gauss();



	if(f_chg!=0)
	{
		free_elec_ion_bulk=0.0;

		for(ijk=0;ijk<NxNyNz_LG;ijk++)
		{
			free_elec_ion_bulk-=(c0_plus+c0_minus);
		}

		free_elec_ion_bulk*=integ_cons*v0/A_yz;
	}





	//******************** cosine transform ************************
	kx=(double *)malloc(sizeof(double)*Nx);
	ky=(double *)malloc(sizeof(double)*Ny);
	kz=(double *)malloc(sizeof(double)*Nz);

	kx_sq=(double *)malloc(sizeof(double)*Nx);
	ky_sq=(double *)malloc(sizeof(double)*Ny);
	kz_sq=(double *)malloc(sizeof(double)*Nz);


	kyz=(double *)malloc(sizeof(double)*NyNz);
	kxyz=(double *)malloc(sizeof(double)*NxNyNz);

	connect_k=(double *)malloc(sizeof(double)*NyNz);



	for(i=0;i<Nx;i++)
	{
		kx[i]=Pi*i*1.0/lx;
		kx_sq[i]=kx[i]*kx[i];
	}

	for(j=0;j<Ny;j++)
	{
		ky[j]=Pi*j*1.0/ly;
		//ky[j]=Pi*(j+0.5)*1.0/ly;  // shift 0.5 //
		ky_sq[j]=ky[j]*ky[j];
	}

	for(k=0;k<Nz;k++)
	{
		kz[k]=Pi*k*1.0/lz;
		//kz[k]=Pi*(k+0.5)*1.0/lz;  // shift 0.5 //
		kz_sq[k]=kz[k]*kz[k];
	}


	for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)  //for(i=0;i<Nx;i++)
	{
		jk=(long)(k*Ny+j);
		kyz[jk]=ky_sq[j]+kz_sq[k];

		connect_k[jk]=exp(-1.0/6.0*b0_sq*kyz[jk]);  // Discrete Gaussian chain (DGC) //

		/*
		kb0=sqrt(kxyz[ijk])*b0;
		if(kb0==0)
		{
			connect_k[ijk]=1.0;  // Freely jointed chain (FJC) //
		}
		else
		{
			connect_k[ijk]=sin(kb0)/kb0;  // Freely jointed chain (FJC) //
		}
		*/

	}



	kx_LG=(double *)malloc(sizeof(double)*Nx_LG);
	kx_sq_LG=(double *)malloc(sizeof(double)*Nx_LG);
	kxyz_LG=(double *)malloc(sizeof(double)*NxNyNz_LG);

	for(i=0;i<Nx_LG;i++)
	{
		kx_LG[i]=Pi*i*1.0/lx_LG;
		kx_sq_LG[i]=kx_LG[i]*kx_LG[i];
	}

	for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)for(i=0;i<Nx_LG;i++)
	{
		ijk=(long)((k*Ny+j)*Nx_LG+i);
		kxyz_LG[ijk]=kx_sq_LG[i]+ky_sq[j]+kz_sq[k];
	}
	//******************** cosine transform ************************







	//******************** grafting sites ************************
	grf_SiteY=(int *)malloc(sizeof(int)*np);
	grf_SiteZ=(int *)malloc(sizeof(int)*np);

	for(k_site=0;k_site<np_z;k_site++)for(j_site=0;j_site<np_y;j_site++)
	{
		ip_site=k_site*np_y+j_site;

		grf_SiteY[ip_site]=SpaceY_half+j_site*SpaceY;
		grf_SiteZ[ip_site]=SpaceZ_half+k_site*SpaceZ;

		printf("%d,%d,SiteY=%10.3e,SiteZ=%10.3e\n",j_site,k_site,grf_SiteY[ip_site]*dy,grf_SiteZ[ip_site]*dz);
	}
	//exit(0);
	//******************** grafting sites ************************





	//**************************definition of surface field and confinement***********************
	for(ijk=0;ijk<NxNyNz_LG;ijk++)
	{
		pot_elec[ijk]=0.0;
	}
	///////////////////////////////////////////////////////////////////////


	/***************Initialize wA, wB******************/
	if(in==1)
	{
		fp=fopen("pha.dat","r");

	    for(ijk=0;ijk<NxNyNz;ijk++)
		{
			fscanf(fp,"%lf %lf",&e2,&e3);

			phA[ijk]=e2;
			phB[ijk]=e3;

			wA[ijk]=chi*phB[ijk];
			wB[ijk]=chi*phA[ijk];

			wA[ijk]*=(1.0+A_r*(drand48()-0.5));
			wB[ijk]*=(1.0+A_r*(drand48()-0.5));
		}
	}
    else if(in==2)
	{
		fp=fopen("W.dat","r");
	    for(ijk=0;ijk<NxNyNz;ijk++)
		{
			fscanf(fp,"%lf %lf %lf",&e1,&e2,&e3);

			wA[ijk]=e1*(1.0+A_r*(drand48()-0.5));
			wB[ijk]=e2*(1.0+A_r*(drand48()-0.5));
			eta[ijk]=e3*(1.0+A_r*(drand48()-0.5));
		}
		fclose(fp);


		fp=fopen("pha_elec.dat","r");
	    for(ijk=0;ijk<NxNyNz_LG;ijk++)
		{
			fscanf(fp,"%lf %lf %lf %lf",&e1,&e2,&e3,&e4);

			pot_elec[ijk]=e1*(1.0+A_r*(drand48()-0.5));
			rho_elec_plus[ijk]=e2*c0_scale*(1.0+A_r*(drand48()-0.5));
			rho_elec_minus[ijk]=e3*c0_scale*(1.0+A_r*(drand48()-0.5));
			rho_elec_ctr[ijk]=e4*c0_scale*(1.0+A_r*(drand48()-0.5));
		}
		fclose(fp);


		if(f_chg==0)
		{
			for(ijk=0;ijk<NxNyNz_LG;ijk++)
			{
				pot_elec[ijk]=0.0;
			}
		}

	}
    else if(in==20) // initial Born //
	{
		fp=fopen("W.dat","r");
	    for(ijk=0;ijk<NxNyNz;ijk++)
		{
			fscanf(fp,"%lf %lf %lf",&e1,&e2,&e3);

			wA[ijk]=e1*(1.0+A_r*(drand48()-0.5));
			wB[ijk]=e2*(1.0+A_r*(drand48()-0.5));
			eta[ijk]=e3*(1.0+A_r*(drand48()-0.5));
		}
		fclose(fp);


		fp=fopen("pha_elec.dat","r");
	    for(ijk=0;ijk<NxNyNz_LG;ijk++)
		{
			fscanf(fp,"%lf %lf %lf %lf",&e1,&e2,&e3,&e4);

			pot_elec[ijk]=e1*(1.0+A_r*(drand48()-0.5));
			rho_elec_plus[ijk]=e2*c0_scale*(1.0+A_r*(drand48()-0.5));
			rho_elec_minus[ijk]=e3*c0_scale*(1.0+A_r*(drand48()-0.5));
			rho_elec_ctr[ijk]=e4*c0_scale*(1.0+A_r*(drand48()-0.5));
		}
		fclose(fp);


		if(f_chg==0)
		{
			for(ijk=0;ijk<NxNyNz;ijk++)
			{
				pot_elec[ijk]=0.0;
			}
		}


		if(SelfEnergy_type==1)
		{
			for(ijk=0;ijk<NxNyNz;ijk++)
			{
				u_plus[ijk]=u2_plus;
				u_minus[ijk]=u2_minus;
				u_polym[ijk]=(Z_polym_sq/a_polym)/(Z_minus_sq/a_minus)*u_minus[ijk];
				u_ctr[ijk]=u2_ctr;
			}
		}

	}
    else if(in==21) // read Born from the same parameters //
	{
		fp=fopen("W.dat","r");
	    for(ijk=0;ijk<NxNyNz;ijk++)
		{
			fscanf(fp,"%lf %lf %lf",&e1,&e2,&e3);

			wA[ijk]=e1*(1.0+A_r*(drand48()-0.5));
			wB[ijk]=e2*(1.0+A_r*(drand48()-0.5));
			eta[ijk]=e3*(1.0+A_r*(drand48()-0.5));
		}
		fclose(fp);


		fp=fopen("pha_elec.dat","r");
	    for(ijk=0;ijk<NxNyNz_LG;ijk++)
		{
			fscanf(fp,"%lf %lf %lf %lf",&e1,&e2,&e3,&e4);

			pot_elec[ijk]=e1*(1.0+A_r*(drand48()-0.5));
			rho_elec_plus[ijk]=e2*c0_scale*(1.0+A_r*(drand48()-0.5));
			rho_elec_minus[ijk]=e3*c0_scale*(1.0+A_r*(drand48()-0.5));
			rho_elec_ctr[ijk]=e4*c0_scale*(1.0+A_r*(drand48()-0.5));
		}
		fclose(fp);



		if(f_chg==0)
		{
			for(ijk=0;ijk<NxNyNz_LG;ijk++)
			{
				pot_elec[ijk]=0.0;
			}
		}


		if(SelfEnergy_type==1)
		{

			fp=fopen("u.dat","r");
			for(ijk=0;ijk<NxNyNz;ijk++)
			{
				fscanf(fp,"%lf %lf %lf %lf\n",&e1,&e2,&e3,&e4);

				u_plus[ijk]=e1;
				u_minus[ijk]=e2;
				u_polym[ijk]=e3;
				u_ctr[ijk]=e4;

			}
			fclose(fp);

		}

	}
	else if(in==210) // read Born from the same parameters with changed lx //
	{

		///  read old fields  ///
		wA_old=(double *)malloc(sizeof(double)*NxNyNz_old);
		wB_old=(double *)malloc(sizeof(double)*NxNyNz_old);
		eta_old=(double *)malloc(sizeof(double)*NxNyNz_old);

		fp=fopen("W.dat","r");
		for(ijk=0;ijk<NxNyNz_old;ijk++)
		{
			fscanf(fp,"%lf %lf %lf",&e1,&e2,&e3);

			wA_old[ijk]=e1*(1.0+A_r*(drand48()-0.5));
			wB_old[ijk]=e2*(1.0+A_r*(drand48()-0.5));
			eta_old[ijk]=e3*(1.0+A_r*(drand48()-0.5));
		}
		fclose(fp);
		///  read old fields over  ///


		///  chenge fields  ///
		for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)
		{
			jk=(long)(k*Ny+j);

			if(Nx_old<Nx)  // larger lx //
			{
				for(i=0;i<Nx_old;i++)
				{
					ijk=(long)(jk*Nx+i);
					ijk1=(long)(jk*Nx_old+i);

					wA[ijk]=wA_old[ijk1];
					wB[ijk]=wB_old[ijk1];
					eta[ijk]=eta_old[ijk1];
				}

				wA_END=wA_old[NxNyNz_old-1];
				wB_END=wB_old[NxNyNz_old-1];
				eta_END=eta_old[NxNyNz_old-1];

				for(i=Nx_old;i<Nx;i++)
				{
					ijk=(long)(jk*Nx+i);

					wA[ijk]=wA_END;
					wB[ijk]=wB_END;
					eta[ijk]=eta_END;
				}
				
			}
			else  // smaller lx //
			{
				for(i=0;i<Nx;i++)
				{
					ijk=(long)(jk*Nx+i);
					ijk1=(long)(jk*Nx_old+i);

					wA[ijk]=wA_old[ijk1];
					wB[ijk]=wB_old[ijk1];
					eta[ijk]=eta_old[ijk1];
				}
			}
		}
		free(wA_old);
		free(wB_old);
		free(eta_old);
		///  chahnge fields over  ///




		fp=fopen("pha_elec.dat","r");
	    for(ijk=0;ijk<NxNyNz_LG;ijk++)
		{
			fscanf(fp,"%lf %lf %lf %lf",&e1,&e2,&e3,&e4);

			pot_elec[ijk]=e1*(1.0+A_r*(drand48()-0.5));
			rho_elec_plus[ijk]=e2*c0_scale*(1.0+A_r*(drand48()-0.5));
			rho_elec_minus[ijk]=e3*c0_scale*(1.0+A_r*(drand48()-0.5));
			rho_elec_ctr[ijk]=e4*c0_scale*(1.0+A_r*(drand48()-0.5));
		}
		fclose(fp);



		if(f_chg==0)
		{
			for(ijk=0;ijk<NxNyNz_LG;ijk++)
			{
				pot_elec[ijk]=0.0;
			}
		}


		if(SelfEnergy_type==1)
		{

			///  read old self energy  ///
			u_plus_old=(double *)malloc(sizeof(double)*NxNyNz_old);
			u_minus_old=(double *)malloc(sizeof(double)*NxNyNz_old);
			u_polym_old=(double *)malloc(sizeof(double)*NxNyNz_old);
			u_ctr_old=(double *)malloc(sizeof(double)*NxNyNz_old);
	
			fp=fopen("u.dat","r");
			for(ijk=0;ijk<NxNyNz_old;ijk++)
			{
				fscanf(fp,"%lf %lf %lf %lf\n",&e1,&e2,&e3,&e4);

				u_plus_old[ijk]=e1*(1.0+A_r*(drand48()-0.5));
				u_minus_old[ijk]=e2*(1.0+A_r*(drand48()-0.5));
				u_polym_old[ijk]=e3*(1.0+A_r*(drand48()-0.5));
				u_ctr_old[ijk]=e4*(1.0+A_r*(drand48()-0.5));
			}
			fclose(fp);
			///  read old self energy over  ///



			///  change self energy  ///
			fp=fopen("u.dat","r");

			for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)
			{
				jk=(long)(k*Ny+j);

				if(Nx_old<Nx)  // larger lx //
				{
					for(i=0;i<Nx_old;i++)
					{
						ijk=(long)(jk*Nx+i);
						ijk1=(long)(jk*Nx_old+i);

						u_plus[ijk]=u_plus_old[ijk1];
						u_minus[ijk]=u_minus_old[ijk1];
						u_polym[ijk]=u_polym_old[ijk1];
						u_ctr[ijk]=u_ctr_old[ijk1];
					}

					u_plus_END=u_plus_old[NxNyNz_old-1];
					u_minus_END=u_minus_old[NxNyNz_old-1];
					u_polym_END=u_polym_old[NxNyNz_old-1];
					u_ctr_END=u_ctr_old[NxNyNz_old-1];

					for(i=Nx_old;i<Nx;i++)
					{
						ijk=(long)(jk*Nx+i);

						u_plus[ijk]=u_plus_END;
						u_minus[ijk]=u_minus_END;
						u_polym[ijk]=u_polym_END;
						u_ctr[ijk]=u_ctr_END;
					}
				
				}
				else  // smaller lx //
				{
					for(i=0;i<Nx;i++)
					{
						ijk=(long)(jk*Nx+i);
						ijk1=(long)(jk*Nx_old+i);

						u_plus[ijk]=u_plus_old[ijk1];
						u_minus[ijk]=u_minus_old[ijk1];
						u_polym[ijk]=u_polym_old[ijk1];
						u_ctr[ijk]=u_ctr_old[ijk1];
					}
				}
			}
			fclose(fp);
			///  change self energy over ///

		}
		free(u_plus_old);
		free(u_minus_old);
		free(u_polym_old);
		free(u_ctr_old);

	}
    else if(in==211) // read Born from the same parameters with changed lx_LG //
	{

		fp=fopen("W.dat","r");
	    for(ijk=0;ijk<NxNyNz;ijk++)
		{
			fscanf(fp,"%lf %lf %lf",&e1,&e2,&e3);

			wA[ijk]=e1*(1.0+A_r*(drand48()-0.5));
			wB[ijk]=e2*(1.0+A_r*(drand48()-0.5));
			eta[ijk]=e3*(1.0+A_r*(drand48()-0.5));
		}
		fclose(fp);


		if(SelfEnergy_type==1)
		{

			fp=fopen("u.dat","r");
			for(ijk=0;ijk<NxNyNz;ijk++)
			{
				fscanf(fp,"%lf %lf %lf %lf\n",&e1,&e2,&e3,&e4);

				u_plus[ijk]=e1;
				u_minus[ijk]=e2;
				u_polym[ijk]=e3;
				u_ctr[ijk]=e4;

			}
			fclose(fp);
		}


		///  read old fields  ///
		pot_elec_old=(double *)malloc(sizeof(double)*NxNyNz_LG_old);
		rho_elec_plus_old=(double *)malloc(sizeof(double)*NxNyNz_LG_old);
		rho_elec_minus_old=(double *)malloc(sizeof(double)*NxNyNz_LG_old);
		rho_elec_ctr_old=(double *)malloc(sizeof(double)*NxNyNz_LG_old);

		fp=fopen("pha_elec.dat","r");
		for(ijk=0;ijk<NxNyNz_LG_old;ijk++)
		{
			fscanf(fp,"%lf %lf %lf %lf",&e1,&e2,&e3,&e4);

			pot_elec_old[ijk]=e1*(1.0+A_r*(drand48()-0.5));
			rho_elec_plus_old[ijk]=e2*(1.0+A_r*(drand48()-0.5));
			rho_elec_minus_old[ijk]=e3*(1.0+A_r*(drand48()-0.5));
			rho_elec_ctr_old[ijk]=e4*(1.0+A_r*(drand48()-0.5));
		}
		fclose(fp);
		///  read old fields over  ///



		///  chenge fields  ///
		for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)
		{
			jk=(long)(k*Ny+j);

			if(lx_LG_old<lx_LG)  // larger lx_LG //
			{
				for(i=0;i<Nx_LG_old;i++)
				{
					ijk=(long)(jk*Nx_LG+i);
					ijk1=(long)(jk*Nx_LG_old+i);

					pot_elec[ijk]=pot_elec_old[ijk1];
					rho_elec_plus[ijk]=rho_elec_plus_old[ijk1];
					rho_elec_minus[ijk]=rho_elec_minus_old[ijk1];
					rho_elec_ctr[ijk]=rho_elec_ctr_old[ijk1];
				}

				pot_elec_END=pot_elec_old[NxNyNz_LG_old-1];
				rho_elec_plus_END=rho_elec_plus_old[NxNyNz_LG_old-1];
				rho_elec_minus_END=rho_elec_minus_old[NxNyNz_LG_old-1];
				rho_elec_ctr_END=rho_elec_ctr_old[NxNyNz_LG_old-1];

				for(i=Nx_LG_old;i<Nx_LG;i++)
				{
					ijk=(long)(jk*Nx_LG+i);

					pot_elec[ijk]=pot_elec_END;
					rho_elec_plus[ijk]=rho_elec_plus_END;
					rho_elec_minus[ijk]=rho_elec_minus_END;
					rho_elec_ctr[ijk]=rho_elec_ctr_END;
				}
				
			}
			else  // smaller lx_LG //
			{
				for(i=0;i<Nx_LG;i++)
				{
					ijk=(long)(jk*Nx_LG+i);
					ijk1=(long)(jk*Nx_LG_old+i);

					pot_elec[ijk]=pot_elec_old[ijk1];
					rho_elec_plus[ijk]=rho_elec_plus_old[ijk1];
					rho_elec_minus[ijk]=rho_elec_minus_old[ijk1];
					rho_elec_ctr[ijk]=rho_elec_ctr_old[ijk1];
				}
			}
		}
		free(pot_elec_old);
		free(rho_elec_plus_old);
		free(rho_elec_minus_old);
		free(rho_elec_ctr_old);
		///  chahnge fields over  ///


		if(f_chg==0)
		{
			for(ijk=0;ijk<NxNyNz_LG;ijk++)
			{
				pot_elec[ijk]=0.0;
			}
		}

	}
    else if(in==22) // read Born from different parameters //
	{
		fp=fopen("W.dat","r");

	    for(ijk=0;ijk<NxNyNz;ijk++)
		{
			fscanf(fp,"%lf %lf %lf",&e1,&e2,&e3);

			wA[ijk]=e1*(1.0+A_r*(drand48()-0.5));
			wB[ijk]=e2*(1.0+A_r*(drand48()-0.5));
			eta[ijk]=e3*(1.0+A_r*(drand48()-0.5));
		}

		if(f_chg==0)
		{
			for(ijk=0;ijk<NxNyNz;ijk++)
			{
				pot_elec[ijk]=0.0;
			}
		}


		if(SelfEnergy_type==1)
		{

			fp=fopen("pha_elec.dat","r");
			for(ijk=0;ijk<NxNyNz_LG;ijk++)
			{
				fscanf(fp,"%lf %lf %lf %lf\n",&e1,&e2,&e3,&e4);

				pot_elec[ijk]=e1;
				rho_elec_plus[ijk]=e2*c0_scale;
				rho_elec_minus[ijk]=e3*c0_scale;
				rho_elec_ctr[ijk]=e4*c0_scale;
			}
			fclose(fp);


			fp=fopen("u.dat","r");
			for(ijk=0;ijk<NxNyNz;ijk++)
			{
				fscanf(fp,"%lf %lf %lf %lf\n",&e1,&e2,&e3,&e4);

				u_plus[ijk]=e1;
				u_minus[ijk]=e2;
				u_polym[ijk]=e3;
				u_ctr[ijk]=e4;

			}
			fclose(fp);

			u_plus_ref=u_plus[NxNyNz-1];
			u_minus_ref=u_minus[NxNyNz-1];
			u_polym_ref=u_polym[NxNyNz-1];
			u_ctr_ref=u_ctr[NxNyNz-1];

			for(ijk=0;ijk<NxNyNz;ijk++) // rescale //
			{
				u_plus[ijk]*=u2_plus/u_plus_ref;
				u_minus[ijk]*=u2_minus/u_minus_ref;
				u_polym[ijk]=(Z_polym_sq/a_polym)/(Z_minus_sq/a_minus)*u_minus[ijk];
				u_ctr[ijk]*=u2_ctr/u_ctr_ref;
			}

		}

	}
	else if(in==3)
	{
		for(ijk=0;ijk<NxNyNz;ijk++)
		{
			phA[ijk]=0.0;phB[ijk]=1.0;
			pot_elec[ijk]=0.0;
		}

	    for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)for(i=0;i<Nx;i++)
		{
			ijk=(long)((k*Ny+j)*Nx+i);

    		if(rx[i]>=0.1&&rx[i]<=H0+0.1)  // with a depletion layer //
    		//if(rx[i]>lx/2-H0&&rx[i]<=lx/2+H0)  // with a depletion layer //
			{
				phA[ijk]=1.0;phB[ijk]=0.0;
			}
			else
			{
				phA[ijk]=0.0;phB[ijk]=1.0;
			}


			wA[ijk]=chi*phB[ijk];
			wB[ijk]=chi*phA[ijk];

			wA[ijk]*=(1.0+A_r*(drand48()-0.5));
			wB[ijk]*=(1.0+A_r*(drand48()-0.5));

		}
	}
	else if(in==4)   // Sph
	{

		for(ijk=0;ijk<NxNyNz;ijk++)
		{
			phA[ijk]=0.0;
			phB[ijk]=1.0;
		}


		R0=pow(dens_graft*A_yz*Nm*v0*0.5,1.0/3); printf("R0=%10.3e\n",R0);


		for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)for(i=0;i<Nx;i++)
		{
			zz=(k+0.5)*dz-lz*0.5;
			yy=(j+0.5)*dy-ly*0.5;
			xx=(i+0.5)*dx;

			rsqt=pow(xx,2)+pow(yy,2)+pow(zz,2);
			rsqt=sqrt(rsqt);

			ijk=(long)((k*Ny+j)*Nx+i);

			if(rsqt<R0)
			{
				phA[ijk]=1.0;
				phB[ijk]=0.0;
			}
		}

		for(ijk=0;ijk<NxNyNz;ijk++)
		{
			wA[ijk]=(chi*phB[ijk])*(1.0+A_r*(drand48()-0.5));
			wB[ijk]=(chi*phA[ijk])*(1.0+A_r*(drand48()-0.5));
		}
	}
	else if(in==41)   // 1/4 Sph  (to be completed) //
	{

		for(ijk=0;ijk<NxNyNz;ijk++)
		{
			phA[ijk]=0.0;
			phB[ijk]=1.0;
		}


		R0=pow(4.0*dens_graft*A_yz*Nm*v0*0.5,1.0/3); printf("R0=%10.3e\n",R0);  // 4.0 to be corrected or improved //


		for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)for(i=0;i<Nx;i++)
		{
			zz=(k+0.5)*dz; //-lz*0.5;
			yy=(j+0.5)*dy; //-ly*0.5;
			xx=(i+0.5)*dx;

			rsqt=pow(xx,2)+pow(yy,2)+pow(zz,2);
			rsqt=sqrt(rsqt);

			ijk=(long)((k*Ny+j)*Nx+i);

			if(rsqt<R0)
			{
				phA[ijk]=1.0;
				phB[ijk]=0.0;
			}
		}

		for(ijk=0;ijk<NxNyNz;ijk++)
		{
			wA[ijk]=(chi*phB[ijk])*(1.0+A_r*(drand48()-0.5));
			wB[ijk]=(chi*phA[ijk])*(1.0+A_r*(drand48()-0.5));
		}
	}
	///////////////////////////////////////////////////////////////////////




	//for(i_fc=0;i_fc<N_fc;i_fc++)
	//{
		//fc=fc_m+i_fc*delt_fc;
		//printf("fc=%lf\n",fc);


		//////////////////////////
    	fp=fopen(FEname,"w");
    	fprintf(fp,"MaxIT=%d\n",MaxIT);
    	fprintf(fp,"chi=%10.4e,Nm=%d\n",chi,Nm);
    	fprintf(fp,"Nm_chg=%d,N_ctr=%d,f_chg=%10.3e\n",Nm_chg,N_ctr,f_chg);
    	if(grf_type==1)fprintf(fp,"np=%d,np_y=%d,np_z=%d\n",np,np_y,np_z);
    	fprintf(fp,"dens_graft=%10.4e\n",dens_graft);
    		fprintf(fp,"\n");
    	fprintf(fp,"Chg_surf=%10.3e\n",Chg_surf);
    	fprintf(fp,"L_Deby_S=%10.4e,L_Bjer_S=%10.4e\n",L_Deby_S,L_Bjer_S);
    	fprintf(fp,"H0=%10.4e,V_p=%10.4e\n",H0,V_p);
		fprintf(fp,"lx=%10.3e,ly=%10.3e,lz=%10.3e\n",lx,ly,lz);
		fprintf(fp,"Nx=%d,Ny=%d,Nz=%d\n",Nx,Ny,Nz);
		fprintf(fp,"dx=%10.3e,dy=%10.3e,dz=%10.3e\n",dx,dy,dz);
		fprintf(fp,"lx_LG=%10.4e,Nx_LG=%d\n",lx_LG,Nx_LG);
			fprintf(fp,"lx_LG_old=%10.4e,Nx_LG_old=%d\n",lx_LG_old,Nx_LG_old);
		fprintf(fp,"b0=%10.2e,v0=%10.2e,p0=%10.3e\n",b0,v0,p0);
			fprintf(fp,"Rmax_Gauss=%10.3e,Nmax_Gauss=%d\n",Rmax_Gauss,Nmax_Gauss);
			fprintf(fp,"\n");
		fprintf(fp,"c0_plus=%10.4e,c0_minus=%10.4e\n",c0_plus/c0_scale,c0_minus/c0_scale);
		fprintf(fp,"Z_plus=%10.2e,Z_minus=%10.2e,Z_polym=%10.2e,Z_ctr=%10.2e\n",Z_plus,Z_minus,Z_polym,Z_ctr);
		fprintf(fp,"a_plus=%10.3e,a_minus=%10.3e,a_polym=%10.3e,a_ctr=%10.3e\n",a_plus,a_minus,a_polym,a_ctr);
		fprintf(fp,"v_plus=%10.3e,v_minus=%10.3e,v_ctr=%10.3e\n",v_plus,v_minus,v_ctr);
		fprintf(fp,"v_plus_ratio=%10.3e,v_minus_ratio=%10.3e,v_ctr_ratio=%10.3e\n",v_plus_ratio,v_minus_ratio,v_ctr_ratio);
		fprintf(fp,"eps_r_P=%10.4e,eps_r_S=%10.4e,eps_r_W=%10.4e\n",eps_r_P,eps_r_S,eps_r_W);
		fprintf(fp,"eps_P=%10.4e,eps_S=%10.4e\n",eps_P,eps_S);
		fprintf(fp,"phB_bulk=%10.5e\n",phB_bulk);
		fprintf(fp,"mu_s=%10.3e,zs=%10.7e\n",mu_s,zs);
		fprintf(fp,"A_r=%10.3e\n",A_r);
		fprintf(fp,"wopt=%10.3e,wcmp=%10.3e\n",wopt,wcmp);
		fprintf(fp,"Sm1=%10.4e,Sm2=%10.4e\n",Sm1,Sm2);
		fprintf(fp,"wopt_PB=%10.4e,Sm_PB=%10.4e,MaxIT_PB=%d\n",wopt_PB,Sm_PB,MaxIT_PB);
		fprintf(fp,"PB_step=%d\n",PB_step);
		//fprintf(fp,"u1_plus=%10.3e,u1_minus=%10.3e\n",u1_plus,u1_minus);
		fprintf(fp,"kappa_bulk=%10.4e,u2_plus=%10.4e,u2_minus=%10.4e,u2_ctr=%10.4e\n",kappa_bulk,u2_plus,u2_minus,u2_ctr);
		fprintf(fp,"eps_r_W=%10.4e,Delta_image=%10.4e\n",eps_r_W,Delta_image);
			fprintf(fp,"wopt_u=%10.3e,G_k_max=%10.2e,G_Nk=%d\n",wopt_u,G_k_max,G_Nk);
		fprintf(fp,"MaxIT_Green_ADI=%d,Step_u_L=%d\n",MaxIT_Green_ADI,Step_u_L);
			fprintf(fp,"R_Green=%10.3e\n",R_Green);
		fprintf(fp,"Nx_Green=%d,Ny_Green=%d,Nz_Green=%d,NxNyNz_Green=%d\n",Nx_Green,Ny_Green,Nz_Green,NxNyNz_Green);

		fprintf(fp,"\n");
		if(in==0)fprintf(fp, "Random initial\n");
		    if(in==1)fprintf(fp, "Read pha initial\n");
		if(in==2)fprintf(fp, "Read W initial\n");
			if(in==20||in==21)fprintf(fp, "Read W initial & self energy rescaled\n");
		if(in==3)
		{
    		fprintf(fp,"H0=%10.2e\n",H0);
    	}
    	if(in==4)fprintf(fp, "Sph initial\n");

		if(SelfEnergy_type==0)fprintf(fp, "without self energy\n");
		if(SelfEnergy_type==1)
		{
			fprintf(fp, "with self energy; ");
			if(SelfEnergy_long==0)fprintf(fp,"without long term self energy\n");if(SelfEnergy_long==1)fprintf(fp,"with long term self energy\n");
		}


		if(ADI_Linear==0)fprintf(fp, "PB with ADI\n");if(ADI_Linear==1)fprintf(fp, "Linearized PB with ADI\n");

		if(grf_type==0)fprintf(fp,"Continous grafting\n");if(grf_type==1)fprintf(fp,"Discrete grafting\n");
		fclose(fp);
		//////////////////////////

		printf("parameter over\n");


		//check_CosineFFT();exit(0);



		freeE(wA,wB,phA,phB,eta);



	free(wA);
	free(wB);

	free(phA);
	free(phA_chg);
	free(phB);

	free(chg_index);


	free(eta);

	free(rx);

	//free(dx_rx_plus);
	//free(dx_rx_minus);

	free(rx_sq);

	free(pot_elec);
	free(rho_elec);
	free(rho_elec_plus);
	free(rho_elec_minus);
	free(rho_elec_polym);
	free(rho_elec_ctr);


	//free(field_elec);
	//free(field_elec_sq);

	free(eps_prof);
	free(eps_r_prof);

	free(kappa);
	free(kappa_sq);


	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		free(f_Green[ijk]);
		free(f_Green0[ijk]);
	}
	free(f_Green);
	free(f_Green0);


	free(x_Erf);
	free(y_Erf);
	free(y_Erfc);

	free(x_Gauss);
	free(f_Gauss);
	
	free(u_plus);
	free(u_minus);
	free(u_polym);
	free(u_ctr);

	free(u_plus_S);
	free(u_minus_S);
	free(u_polym_S);
	free(u_ctr_S);

	free(u_plus_L);
	free(u_minus_L);
	free(u_polym_L);
	free(u_ctr_L);

	free(G_k);
	free(G_dk);


	free(G_diff_k);

	free(G_diff_k_exact);


	free(err_Laplace_Pot);



	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		free(wA_tot[ijk]);
	}
	free(wA_tot);


	free(kx);
	//free(ky);
	//free(kz);

	free(kx_sq);

	free(kxyz);


	free(grf_SiteY);
	free(grf_SiteZ);

}

//********************Output configuration******************************

void write_ph(double *phA,double *phB)
{
	int ijk;

	FILE *fp=fopen(phname,"w");

	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		fprintf(fp,"%10.5e %10.5e\n",phA[ijk],phB[ijk]);
	}

	fclose(fp);
}



void write_W(double *wA,double *wB,double *eta)
{
	int ijk;

	FILE *fp=fopen(Wname,"w");

	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		fprintf(fp,"%10.4e %10.4e %10.4e\n",wA[ijk],wB[ijk],eta[ijk]);
	}

	fclose(fp);
}





void write_elec()
{
	int ijk;

	FILE *fp=fopen(phname_elec,"w");

	for(ijk=0;ijk<NxNyNz_LG;ijk++)
	{
		fprintf(fp,"%10.4e %10.4e %10.4e %10.4e\n",pot_elec[ijk],rho_elec_plus[ijk]/c0_scale,rho_elec_minus[ijk]/c0_scale,rho_elec_ctr[ijk]/c0_scale);
	}

	fclose(fp);
}




void write_u()
{
	int ijk;

	FILE *fp=fopen(phname_u,"w");

	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		fprintf(fp,"%10.4e %10.4e %10.4e %10.4e\n",u_plus[ijk],u_minus[ijk],u_polym[ijk],u_ctr[ijk]);
	}

	fclose(fp);
}



//*************************************main loop****************************************

double freeE(double *wA,double *wB,double *phA,double *phB,double *eta)
{
	int i,j,k,maxIter;
	long jk,ijk,ijk_LG;
	int is;

	double UAB;
	double psum,fpsum;

	double *waDiff,*wbDiff,inCompMax;

	double phA_M,phB_M;

	double epsAB_phAB_delt_psi;
	
	
        double *wAnew, *wBnew, err;


		waDiff=(double *)malloc(sizeof(double)*NxNyNz);
		wbDiff=(double *)malloc(sizeof(double)*NxNyNz);
		wAnew=(double *)malloc(sizeof(double)*NxNyNz);
		wBnew=(double *)malloc(sizeof(double)*NxNyNz);



    	maxIter=MaxIT;


    iter=0;		

	freeEnergy=0.0;


	FILE *fp=fopen("Iteration_sequence.dat","w");fclose(fp); // clear //

	do
	{
        iter=iter+1;

        getConc_DiscreteGaussian(phA,phB,wA,wB,eta);

        /*
        for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)for(i=0;i<Nx_LG;i++)
        {
        	ijk=(long)((k*Ny+j)*Nx+i);

        	if(i<Nx)
        	{
        		eps_r_prof[ijk]=(phA[ijk]*eps_r_P+phB[ijk]*eps_r_S)/(phA[ijk]+phB[ijk]);  // eps_r //
        	}
        	else
        	{
        		eps_r_prof[ijk]=eps_r_S;  // eps_r //
        	}

        	eps_prof[ijk]=eps_0*eps_r_prof[ijk];  // eps_r*eps_0 //
        }
        */


        for(ijk=0;ijk<NxNyNz_LG;ijk++)  // homogeneous epsilon //
        {
        	eps_r_prof[ijk]=eps_r_S;

        	eps_prof[ijk]=eps_0*eps_r_prof[ijk];  // eps_r*eps_0 //
        }



        /**************************************** PB ****************************************/
        if(f_chg!=0)
        {
        	if(iter%PB_step==0)
        	{
        		solve_PB(eta);
        		//solve_PB_CosineFFT(eta);
        		//solve_PB_linearized_CosineFFT(eta);
        	}
        	//PB_err_check();
        }
        /************************************** PB over **************************************/




		freeW=0.0;
		freeU=0.0;
		freeS=0.0;
		free_elec_polym=0.0;
		free_elec_laplace=0.0;
		free_elec_ion=0.0;
		free_eta=0.0;
		inCompMax=0.0;



			for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)
			{

				jk=(long)(k*Ny+j);

				for(i=0;i<Nx;i++)
				{
					ijk=(long)(jk*Nx+i);
					ijk_LG=(long)(jk*Nx_LG+i);

					epsAB_phAB_delt_psi=0.0; //delt_PS_v0*field_elec_sq[ijk]/(phA[ijk]+phB[ijk])/(phA[ijk]+phB[ijk]);
                
	                eta[ijk]=0.5*(wA[ijk]+wB[ijk]-chi*(1.0-v_plus*rho_elec_plus[ijk_LG]-v_minus*rho_elec_minus[ijk_LG]-v_ctr*rho_elec_ctr[ijk_LG])
    	            +epsAB_phAB_delt_psi*(phB[ijk]-phA[ijk])); //+fc*pot_elec[ijk]

        	        psum=phA[ijk]+phB[ijk]+v_plus*rho_elec_plus[ijk_LG]+v_minus*rho_elec_minus[ijk_LG]+v_ctr*rho_elec_ctr[ijk_LG]-1.0;



					fpsum=fabs(psum);
					if(fpsum>inCompMax)inCompMax=fpsum;

	                wAnew[ijk]=chi*phB[ijk]+eta[ijk]-epsAB_phAB_delt_psi*phB[ijk];
    	            wBnew[ijk]=chi*phA[ijk]+eta[ijk]+epsAB_phAB_delt_psi*phA[ijk];


    	            waDiff[ijk]=wAnew[ijk]-wA[ijk];
        	        wbDiff[ijk]=wBnew[ijk]-wB[ijk];

            	    waDiff[ijk]+=wcmp*psum;
					wbDiff[ijk]+=wcmp*psum;

					freeU+=chi*phA[ijk]*phB[ijk];
    	            freeW-=(wA[ijk]*phA[ijk]+wB[ijk]*phB[ijk]);

        	        free_eta-=eta[ijk]*(1.0-phA[ijk]-phB[ijk]);

				}

			}

			/*
        	for(ijk=0;ijk<NxNyNz;ijk++)
			{

                epsAB_phAB_delt_psi=0.0; //delt_PS_v0*field_elec_sq[ijk]/(phA[ijk]+phB[ijk])/(phA[ijk]+phB[ijk]);

                
                eta[ijk]=0.5*(wA[ijk]+wB[ijk]-chi*(1.0-v_plus*rho_elec_plus[ijk]-v_minus*rho_elec_minus[ijk]-v_ctr*rho_elec_ctr[ijk])
                +epsAB_phAB_delt_psi*(phB[ijk]-phA[ijk])); //+fc*pot_elec[ijk]
                

                psum=phA[ijk]+phB[ijk]+v_plus*rho_elec_plus[ijk]+v_minus*rho_elec_minus[ijk]+v_ctr*rho_elec_ctr[ijk]-1.0;




				fpsum=fabs(psum);
				if(fpsum>inCompMax)inCompMax=fpsum;

                wAnew[ijk]=chi*phB[ijk]+eta[ijk]-epsAB_phAB_delt_psi*phB[ijk];
                wBnew[ijk]=chi*phA[ijk]+eta[ijk]+epsAB_phAB_delt_psi*phA[ijk];


                waDiff[ijk]=wAnew[ijk]-wA[ijk];
                wbDiff[ijk]=wBnew[ijk]-wB[ijk];

                waDiff[ijk]+=wcmp*psum;
				wbDiff[ijk]+=wcmp*psum;



				freeU+=chi*phA[ijk]*phB[ijk];
                freeW-=(wA[ijk]*phA[ijk]+wB[ijk]*phB[ijk]);

                free_eta-=eta[ijk]*(1.0-phA[ijk]-phB[ijk]);

        	}
        	*/

			freeU*=integ_cons/A_yz;
			freeW*=integ_cons/A_yz;
			free_eta*=integ_cons/A_yz;


			if(f_chg!=0)
			{
				for(ijk=0;ijk<NxNyNz_LG;ijk++)
            	{
					//free_elec_polym-=fc/v0*phA[ijk]*pot_elec[ijk];      // without this term for discrete Gaussian chain with self-energy //

                	free_elec_laplace-=0.5*pot_elec[ijk]*rho_elec[ijk];  // 0.5*eps_prof[ijk]*field_elec_sq[ijk]; //
                	free_elec_ion-=(rho_elec_plus[ijk]+rho_elec_minus[ijk]);

                }

				free_elec_laplace*=integ_cons*v0/A_yz;
				free_elec_ion*=integ_cons*v0/A_yz;
				free_elec_ion-=free_elec_ion_bulk;

				free_elec=free_elec_laplace+free_elec_ion;
			}

			freeS=-zs*Q2-dens_graft*log(Q1)-dens_graft*N_ctr*log(Q_ctr);

			//freeS=-zs*Q2-logQ1/A_yz-dens_graft*N_ctr*log(Q_ctr);


		freeOld=freeEnergy;
		freeEnergy=freeU+freeW+freeS+free_eta+free_elec;

                
			for(ijk=0;ijk<NxNyNz;ijk++)
			{
				wA[ijk]+=wopt*waDiff[ijk];
                wB[ijk]+=wopt*wbDiff[ijk];
			}


			freeDiff=fabs((freeEnergy-freeOld)/freeEnergy);
 

        	if(iter%10==0||iter>=maxIter)
        	{

        		find_H_brush(phA);


				FILE *fp=fopen("printout.dat","w");
				fprintf(fp,"%d %10.3e %10.8e %10.8e %10.8e %10.8e %10.8e %10.8e %10.8e %10.8e %10.3e %10.3e\n",
					iter,lx,freeEnergy,freeU,freeW+freeS,free_eta,free_elec,freeDiff,inCompMax,err_PB,H_brush,V_brush);
				fclose(fp);


				fp=fopen("Iteration_sequence.dat","a");
				fprintf(fp,"%d %10.8e %10.8e %10.8e %10.8e %10.8e %10.8e %10.8e %10.8e %10.8e %10.8e %10.3e %10.3e\n",
					iter,freeEnergy,freeU,freeW+freeS,freeW,freeS,free_eta,free_elec,freeDiff,inCompMax,err_PB,H_brush,V_brush);
				fclose(fp);

				//fp=fopen("freeS_terms.dat","a");
				//fprintf(fp,"%d %10.8e %10.8e %10.8e %10.8e\n",iter,freeS,Q1,Q2,Q_ctr);
				//fclose(fp);


				fp=fopen("dens_x-axis_k=j=N.dat","w");
				k=Nz-1;j=Ny-1;
				for(i=0;i<Nx;i++)
				{
					ijk=(long)((k*Ny+j)*Nx+i);
					ijk_LG=(long)((k*Ny+j)*Nx_LG+i);

					fprintf(fp,"%10.3e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e\n",
						rx[i],phA[ijk],phB[ijk],pot_elec[ijk_LG],rho_elec_plus[ijk_LG]/c0_scale,rho_elec_minus[ijk_LG]/c0_scale,rho_elec_ctr[ijk_LG]/c0_scale,rho_elec[ijk_LG]/c0_scale,
						u_plus[ijk],u_minus[ijk],u_polym[ijk],u_ctr[ijk]);
				}
				fclose(fp);


				fp=fopen("dens_x-axis_k=j=half.dat","w");
				k=(int)(Nz*0.5);j=(int)(Ny*0.5);
				for(i=0;i<Nx;i++)
				{
					ijk=(long)((k*Ny+j)*Nx+i);
					ijk_LG=(long)((k*Ny+j)*Nx_LG+i);

					fprintf(fp,"%10.3e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e\n",
						rx[i],phA[ijk],phB[ijk],pot_elec[ijk_LG],rho_elec_plus[ijk_LG]/c0_scale,rho_elec_minus[ijk_LG]/c0_scale,rho_elec_ctr[ijk_LG]/c0_scale,rho_elec[ijk_LG]/c0_scale,
						u_plus[ijk],u_minus[ijk],u_polym[ijk],u_ctr[ijk]);

				}
				fclose(fp);

				
				fp=fopen("dens_x-axis_k=j=0.dat","w");
				k=0;j=0;
				for(i=0;i<Nx;i++)
				{
					ijk=(long)((k*Ny+j)*Nx+i);
					ijk_LG=(long)((k*Ny+j)*Nx_LG+i);

					fprintf(fp,"%10.3e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e %10.4e\n",
						rx[i],phA[ijk],phB[ijk],pot_elec[ijk_LG],rho_elec_plus[ijk_LG]/c0_scale,rho_elec_minus[ijk_LG]/c0_scale,rho_elec_ctr[ijk_LG]/c0_scale,rho_elec[ijk_LG]/c0_scale,
						u_plus[ijk],u_minus[ijk],u_polym[ijk],u_ctr[ijk]);

				}
				fclose(fp);


				fp=fopen("dens_x-axis_elec_k=j=N.dat","w");
				k=Nz-1;j=Ny-1;
				for(i=0;i<Nx_LG;i++)
				{
					ijk=(long)((k*Ny+j)*Nx_LG+i);

					fprintf(fp,"%10.3e %10.4e %10.4e %10.4e %10.4e %10.4e\n",
						rx[i],pot_elec[ijk],rho_elec_plus[ijk]/c0_scale,rho_elec_minus[ijk]/c0_scale,rho_elec_polym[ijk]/c0_scale,rho_elec_ctr[ijk]/c0_scale);
				}
				fclose(fp);


				fp=fopen("dens_x-axis_elec_k=j=half.dat","w");
				k=(int)(Nz*0.5);j=(int)(Ny*0.5);
				for(i=0;i<Nx_LG;i++)
				{
					ijk=(long)((k*Ny+j)*Nx_LG+i);

					fprintf(fp,"%10.3e %10.4e %10.4e %10.4e %10.4e %10.4e\n",
						rx[i],pot_elec[ijk],rho_elec_plus[ijk]/c0_scale,rho_elec_minus[ijk]/c0_scale,rho_elec_polym[ijk]/c0_scale,rho_elec_ctr[ijk]/c0_scale);
				}
				fclose(fp);


				fp=fopen("dens_x-axis_elec_k=j=0.dat","w");
				k=0;j=0;
				for(i=0;i<Nx_LG;i++)
				{
					ijk=(long)((k*Ny+j)*Nx_LG+i);

					fprintf(fp,"%10.3e %10.4e %10.4e %10.4e %10.4e %10.4e\n",
						rx[i],pot_elec[ijk],rho_elec_plus[ijk]/c0_scale,rho_elec_minus[ijk]/c0_scale,rho_elec_polym[ijk]/c0_scale,rho_elec_ctr[ijk]/c0_scale);
				}
				fclose(fp);

				fp=fopen("selfenergy_S_and_L.dat","w");
				k=0;j=0;
				for(i=0;i<Nx;i++)
				{
					ijk=(long)((k*Ny+j)*Nx+i);

					fprintf(fp,"%10.3e %10.4e %10.4e\n",rx[i],u_plus_S[ijk],u_plus_L[ijk]);
				}
				fclose(fp);

				/*
				fp=fopen("PB_err.dat","w");
				fprintf(fp,"err_max_Laplace_Pot=%10.5e\n",err_max_Laplace_Pot);
				for(i=0;i<Nx;i++)
				{
					fprintf(fp,"%10.3e %10.5e\n",rx[i],err_Laplace_Pot[i]);

				}
				fclose(fp);
				*/

			}


			printf(" %5d : %.5e, %.5e, %.5e, %.3e\n",iter, freeEnergy, freeDiff, inCompMax, V_brush); //, err_max_Laplace_Pot);

			if(iter%10==0)
			{
				write_ph(phA,phB);
				write_W(wA,wB,eta);
				write_elec();
				write_u();
			}



		}while(iter<maxIter&&(inCompMax>Sm1||freeDiff>Sm2||err_PB>Sm_PB||iter<230));

		write_ph(phA,phB);
		write_W(wA,wB,eta);
		write_elec();
		write_u();



	free(waDiff);
	free(wbDiff);

    free(wAnew);
    free(wBnew);


}




double getConc_DiscreteGaussian(double *phlA,double *phlB,double *wA,double *wB,double *eta)
{
	int i,j,k,is;
	long jk,ijk,ijk0,ijk_LG;
	int ip_site,j_site,k_site;
	int ZDIMM;

	double **qA,**qcA;
	double *qInt;
	double fflA,fflB,ffl_ctr;

	double exp_ctr;

	double u_ctr_LG,eta_LG;



	ZDIMM=Nm+1;


	//////////////////////// Polymer //////////////////////////
	qA=(double **)malloc(sizeof(double)*NxNyNz);
	qcA=(double **)malloc(sizeof(double)*NxNyNz);
	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		qA[ijk]=(double *)malloc(sizeof(double)*ZDIMM);
		qcA[ijk]=(double *)malloc(sizeof(double)*ZDIMM);
	}

	qInt=(double *)malloc(sizeof(double)*NxNyNz);


	for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)
	{

		jk=(long)(k*Ny+j);

		for(i=0;i<Nx;i++)
		{
			ijk=(long)(jk*Nx+i);
			ijk_LG=(long)(jk*Nx_LG+i);

			for(is=0;is<=Nm;is++)
			{
				if(is==0)
				{
					wA_tot[ijk][is]=0.0;  // No interaction for 0-th segment //
				}
				else
				{
					wA_tot[ijk][is]=wA[ijk]+(Z_polym*pot_elec[ijk_LG]+u_polym[ijk])*chg_index[is];
				}
			}
		}
	}


	//////////////// q-backward first //////////////
	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		qInt[ijk]=1.0;
	}
	sovChain_DiscreteGaussian_CosineFFT(qcA,qInt,wA_tot,Nm,-1);



	//////////////// q-forward //////////////
	/// continous grafting ///
	if(grf_type==0)
	{
		for(ijk=0;ijk<NxNyNz;ijk++)
		{
			qInt[ijk]=0.0;
		}

		i=0;
		for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)
		{
			ijk=(long)((k*Ny+j)*Nx+i);

			qInt[ijk]=dens_graft*v0/dx/qcA[ijk][0];
		}
	}
	/// continous grafting ///


	/// discrete grafting ///
	if(grf_type==1)
	{
		for(ijk=0;ijk<NxNyNz;ijk++)
		{
			qInt[ijk]=0.0;
		}

		i=0;
		for(k_site=0;k_site<np_z;k_site++)for(j_site=0;j_site<np_y;j_site++)
		{
			ip_site=k_site*np_y+j_site;

			j=grf_SiteY[ip_site];
			k=grf_SiteZ[ip_site];


			ijk=(long)((k*Ny+j)*Nx+i);

			qInt[ijk]=v0/dxyz/qcA[ijk][0]; //printf("qInt=%10.3e\n",qInt[ijk]);
		}
	}
	/// discrete grafting ///

	sovChain_DiscreteGaussian_CosineFFT(qA,qInt,wA_tot,Nm,1);


	/*
	for(is=0;is<=Nm;is+=10)
	{
		printf("%d %10.3e %10.3e %10.3e %10.3e\n",is,qA[20][is],qA[100][is],qA[200][is],qcA[20][is]);
	}
	*/

	/*
	//FILE *fp=fopen("check_Q1.dat","w");
	for(is=0;is<=Nm;is++)
	{
		Q1=0.0;
		for(ijk=0;ijk<NxNyNz;ijk++)
		{
			Q1+=qA[ijk][is]*qcA[ijk][is]*exp(wA_tot[ijk][is]);
		}
		Q1*=integ_cons/A_yz;

		printf("%d %10.3e\n",is,Q1);
	}
	//fclose(fp);
	exit(0);
	*/



	/*
	Q1=0.0;
	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		Q1+=qA[ijk][Nm];
	}
	Q1*=integ_cons/A_yz;
	//printf("Q1(from q)=%10.3e\n",Q1);//exit(0);
	*/
	


	Q1=0.0;
	i=0;
	for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)
  	{
  		ijk=(long)((k*Ny+j)*Nx+i);
		Q1+=qcA[ijk][0];
	}
	Q1*=dy*dz/A_yz;
	//printf("Q1(from q+)=%10.3e\n",Q1);exit(0);





	//fflA=dens_graft/Q1;

	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		phlA[ijk]=0.0;

		for(is=1;is<=Nm;is++)
		{
			phlA[ijk]+=qA[ijk][is]*exp(wA_tot[ijk][is])*qcA[ijk][is];
		}
		//phlA[ijk]*=fflA;
	}


	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		phA_chg[ijk]=0.0;

		for(is=1;is<=Nm;is++)
		{
			phA_chg[ijk]+=qA[ijk][is]*exp(wA_tot[ijk][is])*qcA[ijk][is]*chg_index[is];
		}
		//phA_chg[ijk]*=fflA;
	}



	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		free(qA[ijk]);
		free(qcA[ijk]);
	}
	free(qA);
	free(qcA);

	free(qInt);
  	///////////////////////////////////////////////////////////



  	//////////////////////// Solvent //////////////////////////
  	Q2=0.0;
  	for(ijk=0;ijk<NxNyNz;ijk++)
  	{
  		phlB[ijk]=zs*exp(-wB[ijk]);
  		Q2+=exp(-wB[ijk]);
  	}
  	Q2*=integ_cons/A_yz;

  	//phlB[0]=1.0-phlA[0];
  	///////////////////////////////////////////////////////////



  	//////////////////////// counterion //////////////////////////
  	Q_ctr=0.0;
  	for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)
  	{
  		jk=(long)(k*Ny+j);

  		for(i=0;i<Nx;i++)
  		{
  			ijk0=(long)(jk*Nx+i);
  			ijk=(long)(jk*Nx_LG+i);

	  		exp_ctr=exp(-Z_ctr*pot_elec[ijk]-u_ctr[ijk0]-v_ctr_ratio*eta[ijk0]);

  			rho_elec_ctr[ijk]=exp_ctr;

  			Q_ctr+=exp_ctr;
  		}

  		ijk0=(long)(jk*Nx+Nx-1);

  		u_ctr_LG=u_ctr[ijk0];
  		eta_LG=eta[ijk0];


  		for(i=Nx;i<Nx_LG;i++)
  		{
  			ijk=(long)(jk*Nx_LG+i);

	  		exp_ctr=exp(-Z_ctr*pot_elec[ijk]-u_ctr_LG-v_ctr_ratio*eta_LG);

  			rho_elec_ctr[ijk]=exp_ctr;

  			Q_ctr+=exp_ctr;
  		}
  	}
  	Q_ctr*=integ_cons/A_yz;


  	ffl_ctr=dens_graft*N_ctr/(v0*Q_ctr);

  	for(ijk=0;ijk<NxNyNz_LG;ijk++)
  	{
  		rho_elec_ctr[ijk]*=ffl_ctr;

  		//rho_elec_ctr[ijk]=0.0; // check pure salt ions //
  	}
  	///////////////////////////////////////////////////////////


}




/*
void sovChain_DiscreteGaussian(double **g,double **w,int ns,int sign)
{
    int i,j,k,is;
	double *func_in;
	double delt_x;
	int i_G;
	int ZDIMM;


	func_in=(double *)malloc(sizeof(double)*Nx);


	if(sign==1)
	{

    	is=0;
    	for(i=0;i<Nx;i++)  // q(x,0) //
    	{
    		if(i>j_grafting_site)
        	{
        		delt_x=rx[i]-rx[j_grafting_site];
        	}
        	else
        	{
        		delt_x=rx[j_grafting_site]-rx[i];
        	}

    		if(delt_x<2.5)
        	{
        		i_Gauss=(int)(delt_x/dx_Gauss);
        		g[i][is]=f_Gauss[i_Gauss]*exp(-w[i][is]-w[j_grafting_site][is]);
        	}
        	else
        	{
        		g[i][is]=0.0;
        	}
    	}


    	//for(is=2;is<=ns;is++)
    	for(is=1;is<=ns;is++)
    	{

        	for(i=0;i<Nx;i++)
        	{

        		for(j=0;j<Nx;j++)
        		{
        			if(j>i)
        			{
        				delt_x=rx[j]-rx[i];
        			}
        			else
        			{
        				delt_x=rx[i]-rx[j];
        			}

        			if(delt_x<2.5)
        			{
        				i_Gauss=(int)(delt_x/dx_Gauss);
        				func_in[j]=f_Gauss[i_Gauss]*g[j][is-1];
        			}
        			else
        			{
        				func_in[j]=0.0;
        			}
        		}

        		Simpson_integral(Nx,dx,func_in);
        		//printf("func_out_Simpson=%10.3e\n",func_out_Simpson);exit(0);

        		g[i][is]=func_out_Simpson*exp(-w[i][is]);
        	}

    	}

	}


	if(sign==-1)
	{
		is=ns;
		for(i=0;i<Nx;i++)  // q(x,ns) //
    	{
    		g[i][is]=exp(-w[i][is]);
    	}

    	for(is=ns-1;is>=0;is--)
    	{
    		for(i=0;i<Nx;i++)
        	{

        		for(j=0;j<Nx;j++)
        		{
        			if(j>i)
        			{
        				delt_x=rx[j]-rx[i];
        			}
        			else
        			{
        				delt_x=rx[i]-rx[j];
        			}

        			if(delt_x<2.5)
        			{
        				i_Gauss=(int)(delt_x/dx_Gauss);
        				func_in[j]=f_Gauss[i_Gauss]*g[j][is+1];
        			}
        			else
        			{
        				func_in[j]=0.0;
        			}
        		}

        		Simpson_integral(Nx,dx,func_in);
        		//printf("func_out_Simpson=%10.3e\n",func_out_Simpson);exit(0);

        		g[i][is]=func_out_Simpson*exp(-w[i][is]);
        	}

    	}

	}


	free(func_in);


}  // sovDif_CR_brush_DiscreteGaussian over //
*/






void sovChain_DiscreteGaussian_CosineFFT(double **g,double *g_in,double **w,int ns,int sign)
{
    int i,j,k,is;
    int i1;
    long jk,ijk,ijk1;

    double delt_x;

    double **exp_w;
    double connect_g_x;
	double *func_in,*func_out;

	int i1_L,i1_R;


	fftw_plan p_forward, p_backward;



	func_in=(double *)malloc(sizeof(double)*NyNz);
	func_out=(double *)malloc(sizeof(double)*NyNz);

	exp_w=(double **)malloc(sizeof(double)*NxNyNz);
	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		exp_w[ijk]=(double *)malloc(sizeof(double)*(Nm+1));
	}


	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		for(is=0;is<=Nm;is++)
		{
			exp_w[ijk][is]=exp(-w[ijk][is]);
		}
	}


	//p_forward = fftw_plan_r2r_1d(Nx, func_in, func_out, FFTW_REDFT10, FFTW_ESTIMATE);
	//p_backward = fftw_plan_r2r_1d(Nx, func_out, func_in, FFTW_REDFT01, FFTW_ESTIMATE);

	//p_forward = fftw_plan_r2r_3d(Nz, Ny, Nx, func_in, func_out, FFTW_REDFT10, FFTW_REDFT10, FFTW_REDFT10, FFTW_ESTIMATE);
	//p_backward = fftw_plan_r2r_3d(Nz, Ny, Nx, func_out, func_in, FFTW_REDFT01, FFTW_REDFT01, FFTW_REDFT01, FFTW_ESTIMATE);

	p_forward = fftw_plan_r2r_2d(Nz, Ny, func_in, func_out, FFTW_REDFT10, FFTW_REDFT10, FFTW_ESTIMATE);
	p_backward = fftw_plan_r2r_2d(Nz, Ny, func_out, func_in, FFTW_REDFT01, FFTW_REDFT01, FFTW_ESTIMATE);


	if(sign==1)
	{

		is=0;
		for(ijk=0;ijk<NxNyNz;ijk++)
		{
			g[ijk][is]=g_in[ijk];
		}


    	for(is=1;is<=ns;is++)
    	{

    		for(i=0;i<Nx;i++)
        	{

        		for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)
        		{
        			jk=(long)(k*Ny+j);


        			func_in[jk]=0.0;

        			i1_L=i-Nmax_Gauss;if(i1_L<0)i1_L=0;
	        		i1_R=i+Nmax_Gauss;if(i1_R>Nx)i1_R=Nx;

   					for(i1=i1_L;i1<i1_R;i1++)
	        		{

    	    			if(i1>i)
        				{
        					delt_x=rx[i1]-rx[i];
        				}
        				else
	        			{
    	    				delt_x=rx[i]-rx[i1];
        				}

        				ijk1=(long)(jk*Nx+i1);

        				i_Gauss=(int)(delt_x/dx_Gauss);
	        			connect_g_x=f_Gauss[i_Gauss]*g[ijk1][is-1];

	        			func_in[jk]+=connect_g_x;

        			} // i1-loop //

        			func_in[jk]*=dx;

   				} // jk-loop //


        		fftw_execute(p_forward);

        		for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)
        		{
        			jk=(long)(k*Ny+j);

					func_out[jk]*=connect_k[jk];
				}
				fftw_execute(p_backward);

				for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)
        		{
        			jk=(long)(k*Ny+j);
        			ijk=(long)((k*Ny+j)*Nx+i);

					g[ijk][is]=exp_w[ijk][is]*func_in[jk]/(4.0*NyNz);
				}


        	} // i-loop //


    		/*
    		//////////// Full FFT /////////////
    		for(ijk=0;ijk<NxNyNz;ijk++)
			{
				func_in[ijk]=g[ijk][is-1];
			}
			fftw_execute(p_forward);

			for(ijk=0;ijk<NxNyNz;ijk++)
			{
				func_out[ijk]*=connect_k[ijk];
			}
			fftw_execute(p_backward);

			for(ijk=0;ijk<NxNyNz;ijk++)
			{
				g[ijk][is]=exp_w[ijk][is]*func_in[ijk]/(8.0*NxNyNz);
			}
			//////////// Full FFT /////////////
			*/

    	}  // is-loop //

	}



	if(sign==-1)
	{
		is=ns;
		for(ijk=0;ijk<NxNyNz;ijk++)
		{
    		g[ijk][is]=g_in[ijk]*exp_w[ijk][is];
    	}

    	for(is=ns-1;is>=0;is--)
    	{

    		for(i=0;i<Nx;i++)
        	{

        		for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)
        		{
        			jk=(long)(k*Ny+j);


        			func_in[jk]=0.0;

   					i1_L=i-Nmax_Gauss;if(i1_L<0)i1_L=0;
	        		i1_R=i+Nmax_Gauss;if(i1_R>Nx)i1_R=Nx;

   					for(i1=i1_L;i1<i1_R;i1++)
	        		{

    	    			if(i1>i)
        				{
        					delt_x=rx[i1]-rx[i];
        				}
        				else
	        			{
    	    				delt_x=rx[i]-rx[i1];
        				}

        				ijk1=(long)(jk*Nx+i1);

        				i_Gauss=(int)(delt_x/dx_Gauss);
	        			connect_g_x=f_Gauss[i_Gauss]*g[ijk1][is+1];

	        			func_in[jk]+=connect_g_x;

        			} // i1-loop //

        			func_in[jk]*=dx;

   				} // jk-loop //

        		fftw_execute(p_forward);

        		for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)
        		{
        			jk=(long)(k*Ny+j);

					func_out[jk]*=connect_k[jk];
				}
				fftw_execute(p_backward);

				for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)
        		{
        			jk=(long)(k*Ny+j);
        			ijk=(long)((k*Ny+j)*Nx+i);

					g[ijk][is]=exp_w[ijk][is]*func_in[jk]/(4.0*NyNz);
				}


        	} // i-loop //


    		/*
    		for(ijk=0;ijk<NxNyNz;ijk++)
			{
				func_in[ijk]=g[ijk][is+1];
			}
			fftw_execute(p_forward);

			for(ijk=0;ijk<NxNyNz;ijk++)
			{
				func_out[ijk]*=connect_k[ijk];
			}
			fftw_execute(p_backward);

			for(ijk=0;ijk<NxNyNz;ijk++)
			{
				g[ijk][is]=exp_w[ijk][is]*func_in[ijk]/(8.0*NxNyNz);
			}
			*/

    	}  // is-loop //

	}



	fftw_destroy_plan(p_forward);
	fftw_destroy_plan(p_backward);


	free(func_in);
	free(func_out);

	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		free(exp_w[ijk]);
	}
	free(exp_w);


}  // sovDif_CR_brush_DiscreteGaussian over //





void solve_PB(double *eta)  // ADI without latger box (Nx_LG=Nx) //
{
    int i,j,k;
    long jk,ijk0,ijk;
    int iter_PB;

    double err_max,err_check;

    double *pot_elec_old;

    double u_plus_LG,u_minus_LG,eta_LG;


    pot_elec_old=(double *)malloc(sizeof(double)*NxNyNz_LG);



    iter_PB=0;

	do
	{
        iter_PB=iter_PB+1;


        for(ijk=0;ijk<NxNyNz_LG;ijk++)
        {
        	pot_elec_old[ijk]=pot_elec[ijk];
        }

        /*
		for(ijk=0;ijk<NxNyNz;ijk++)
		{
			rho_elec_plus[ijk]=fugac_plus*exp(-Z_plus*pot_elec[ijk]-u_plus[ijk]-v_plus_ratio*eta[ijk]);
			rho_elec_minus[ijk]=fugac_minus*exp(-Z_minus*pot_elec[ijk]-u_minus[ijk]-v_minus_ratio*eta[ijk]);
			rho_elec_polym[ijk]=phA_chg[ijk]/v0;
			rho_elec[ijk]=Z_plus*rho_elec_plus[ijk]+Z_minus*rho_elec_minus[ijk]+Z_polym*rho_elec_polym[ijk]+Z_ctr*rho_elec_ctr[ijk];
		}
		*/

		for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)
		{

			jk=(long)(k*Ny+j);

			for(i=0;i<Nx;i++)
			{
				ijk0=(long)(jk*Nx+i);
				ijk=(long)(jk*Nx_LG+i);

				rho_elec_plus[ijk]=fugac_plus*exp(-Z_plus*pot_elec[ijk]-u_plus[ijk0]-v_plus_ratio*eta[ijk0]);
				rho_elec_minus[ijk]=fugac_minus*exp(-Z_minus*pot_elec[ijk]-u_minus[ijk0]-v_minus_ratio*eta[ijk0]);
				rho_elec_polym[ijk]=phA_chg[ijk0]/v0;
				rho_elec[ijk]=Z_plus*rho_elec_plus[ijk]+Z_minus*rho_elec_minus[ijk]+Z_polym*rho_elec_polym[ijk]+Z_ctr*rho_elec_ctr[ijk];
			}

			ijk0=(long)(jk*Nx+Nx-1);
			u_plus_LG=u_plus[ijk0];
			u_minus_LG=u_minus[ijk0];
			eta_LG=eta[ijk0];

			for(i=Nx;i<Nx_LG;i++)
			{
				ijk=(long)(jk*Nx_LG+i);

				rho_elec_plus[ijk]=fugac_plus*exp(-Z_plus*pot_elec[ijk]-u_plus_LG-v_plus_ratio*eta_LG);
				rho_elec_minus[ijk]=fugac_minus*exp(-Z_minus*pot_elec[ijk]-u_minus_LG-v_minus_ratio*eta_LG);
				//rho_elec_polym[ijk]=0.0;
				rho_elec[ijk]=Z_plus*rho_elec_plus[ijk]+Z_minus*rho_elec_minus[ijk]+Z_ctr*rho_elec_ctr[ijk]; // +Z_polym*rho_elec_polym[ijk]
			}

		}



        ////////////////////////// self energy ////////////////////////// 
        getSelfenergy();
        /////////////////////////////////////////////////////////////////



        ////////////////////////////// ADI //////////////////////////////
        if(ADI_Linear==0)solve_pot_elec_ADI();
        if(ADI_Linear==1)solve_pot_elec_ADI_linearized();
        /////////////////////////////////////////////////////////////////



		for(ijk=0;ijk<NxNyNz_LG;ijk++)
		{
    		pot_elec[ijk]=wopt_PB*pot_elec[ijk]+(1.0-wopt_PB)*pot_elec_old[ijk];
   		}

		err_max=0.0;
		for(ijk=0;ijk<NxNyNz_LG;ijk++)
		{
			err_check=pow((pot_elec[ijk]-pot_elec_old[ijk]),2);
			if(err_check>err_max)err_max=err_check;
		}
		err_max=sqrt(err_max);



			//printf("iter_PB=%d,err_max_PB=%10.5e\n",iter_PB,err_max);  // check //


	}while(err_max>Sm_PB&&iter_PB<MaxIT_PB);

	//if(iter%20==0)printf("iter=%d,err_max_PB=%10.5e,iter_PB=%d\n",iter,err_max,iter_PB);  // check //

	err_PB=err_max;




	///// get electric field /////
	//////////////////////////////


	free(pot_elec_old);


}
//////////////////// solve_PB over ///////////////////////////




void solve_pot_elec_ADI()  // for homogeneous epsilon //
{
	int i, j, k;
    long ijk;
    long ijk_i1,ijk_i2;
    long ijk_j1,ijk_j2;
    long ijk_k1,ijk_k2;

    double V_out_x1,V_out_x2;
    double V_out_y1,V_out_y2;
    double V_out_z1,V_out_z2;


    double **Aij,*V_out,*V_in;
    double *V_out_zero,*V_out_onethird,*V_out_twothirds,*V_out_one;



    V_out_zero = (double *)malloc(sizeof(double)*NxNyNz_LG);
    V_out_onethird = (double *)malloc(sizeof(double)*NxNyNz_LG);
    V_out_twothirds = (double *)malloc(sizeof(double)*NxNyNz_LG);
    V_out_one = (double *)malloc(sizeof(double)*NxNyNz_LG);



    for(ijk=0;ijk<NxNyNz_LG;ijk++)
    {
		V_out_zero[ijk]=pot_elec[ijk];
    }




		//  along y-direction //
		Aij = (double **)malloc(sizeof(double)*Ny);
    	for(j=0;j<Ny;j++)
    	{
        	Aij[j] = (double *)malloc(sizeof(double)*3);
    	}
    	V_out = (double *)malloc(sizeof(double)*Ny);
    	V_in = (double *)malloc(sizeof(double)*Ny);


    	for(k=0;k<Nz;k++)for(i=0;i<Nx_LG;i++)
        {

        	Aij[0][1]=-1.0;Aij[0][2]=1.0;
    		for(j=1;j<Ny-1;j++)
    		{
    			ijk=(long)((k*Ny+j)*Nx_LG+i);

    			Aij[j][0]=dxdy;
    			Aij[j][1]=-2.0*(1.0+dxdy+dxdz);
    			Aij[j][2]=dxdy;
    		}
    		Aij[Ny-1][0]=-1.0;Aij[Ny-1][1]=1.0;


    		V_in[0]=0.0;
    		for(j=1;j<Ny-1;j++)
    		{
    			ijk=(long)((k*Ny+j)*Nx_LG+i);

    			ijk_i1=(long)((k*Ny+j)*Nx_LG+i-1);
    			ijk_i2=(long)((k*Ny+j)*Nx_LG+i+1);

    			ijk_k1=(long)(((k-1)*Ny+j)*Nx_LG+i);
    			ijk_k2=(long)(((k+1)*Ny+j)*Nx_LG+i);

    			if(i==0)
    			{
    				V_out_x1=V_out_zero[ijk_i2];
    			}
    			else
    			{
    				V_out_x1=V_out_zero[ijk_i1];
    			}

    			if(i==Nx_LG-1)
    			{
    				V_out_x2=V_out_zero[ijk_i1];
    			}
    			else
    			{
    				V_out_x2=V_out_zero[ijk_i2];
    			}

    			if(k==0)
    			{
    				V_out_z1=V_out_zero[ijk_k2];
    			}
    			else
    			{
    				V_out_z1=V_out_zero[ijk_k1];
    			}

    			if(k==Nz-1)
    			{
    				V_out_z2=V_out_zero[ijk_k1];
    			}
    			else
    			{
    				V_out_z2=V_out_zero[ijk_k2];
    			}


    			V_in[j]=-dx_sq/eps_prof[ijk]*rho_elec[ijk]-(V_out_x1+V_out_x2)-dxdz*(V_out_z1+V_out_z2);

    		}
    		V_in[Ny-1]=0.0;

    		solve_eq_tridiag_1st(Ny,V_in,V_out,Aij);



    		for(j=0;j<Ny;j++)
    		{
    			ijk=(long)((k*Ny+j)*Nx_LG+i);
    			V_out_onethird[ijk]=V_out[j];
    		}

        }

        free(V_out);
    	free(V_in);
    	for(j=0;j<Ny;j++)
		{
			free(Aij[j]);
		}
		free(Aij);
		//  along y-direction over //





    	//  along x-direction //
    	Aij = (double **)malloc(sizeof(double)*Nx_LG);
    	for(i=0;i<Nx_LG;i++)
    	{
        	Aij[i] = (double *)malloc(sizeof(double)*3);
    	}
    	V_out = (double *)malloc(sizeof(double)*Nx_LG);
    	V_in = (double *)malloc(sizeof(double)*Nx_LG);


    	for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)
        {

        	Aij[0][1]=-1.0;Aij[0][2]=1.0;
    		for(i=1;i<Nx_LG-1;i++)
    		{
    			ijk=(long)((k*Ny+j)*Nx_LG+i);

    			Aij[i][0]=1.0;
    			Aij[i][1]=-2.0*(1.0+dxdy+dxdz);
    			Aij[i][2]=1.0;
    		}
    		Aij[Nx_LG-1][0]=-1.0;Aij[Nx_LG-1][1]=1.0;


    		V_in[0]=0.0;
    		for(i=1;i<Nx_LG-1;i++)
    		{
    			ijk=(long)((k*Ny+j)*Nx_LG+i);

    			ijk_j1=(long)((k*Ny+j-1)*Nx_LG+i);
    			ijk_j2=(long)((k*Ny+j+1)*Nx_LG+i);

    			ijk_k1=(long)(((k-1)*Ny+j)*Nx_LG+i);
    			ijk_k2=(long)(((k+1)*Ny+j)*Nx_LG+i);

    			if(j==0)
    			{
    				V_out_y1=V_out_onethird[ijk_j2];
    			}
    			else
    			{
    				V_out_y1=V_out_onethird[ijk_j1];
    			}

    			if(j==Ny-1)
    			{
    				V_out_y2=V_out_onethird[ijk_j1];
    			}
    			else
    			{
    				V_out_y2=V_out_onethird[ijk_j2];
    			}

    			if(k==0)
    			{
    				V_out_z1=V_out_onethird[ijk_k2];
    			}
    			else
    			{
    				V_out_z1=V_out_onethird[ijk_k1];
    			}

    			if(k==Nz-1)
    			{
    				V_out_z2=V_out_onethird[ijk_k1];
    			}
    			else
    			{
    				V_out_z2=V_out_onethird[ijk_k2];
    			}


    			V_in[i]=-dx_sq/eps_prof[ijk]*rho_elec[ijk]-dxdy*(V_out_y1+V_out_y2)-dxdz*(V_out_z1+V_out_z2);

    		}
    		V_in[Nx_LG-1]=0.0;

    		solve_eq_tridiag_1st(Nx_LG,V_in,V_out,Aij);



    		for(i=0;i<Nx_LG;i++)
    		{
    			ijk=(long)((k*Ny+j)*Nx_LG+i);
    			V_out_twothirds[ijk]=V_out[i];
    		}


        }

        free(V_out);
    	free(V_in);
    	for(i=0;i<Nx_LG;i++)
		{
			free(Aij[i]);
		}
		free(Aij);
		//  along x-direction over //





		//  along z-direction //
		Aij = (double **)malloc(sizeof(double)*Nz);
    	for(k=0;k<Nz;k++)
    	{
        	Aij[k] = (double *)malloc(sizeof(double)*3);
    	}
    	V_out = (double *)malloc(sizeof(double)*Nz);
    	V_in = (double *)malloc(sizeof(double)*Nz);


    	for(j=0;j<Ny;j++)for(i=0;i<Nx_LG;i++)
        {

        	Aij[0][1]=-1.0;Aij[0][2]=1.0;
    		for(k=1;k<Nz-1;k++)
    		{
    			ijk=(long)((k*Ny+j)*Nx_LG+i);

    			Aij[k][0]=dxdz;
    			Aij[k][1]=-2.0*(1.0+dxdy+dxdz);
    			Aij[k][2]=dxdz;
    		}
    		Aij[Nz-1][0]=-1.0;Aij[Nz-1][1]=1.0;


    		V_in[0]=0.0;
    		for(k=1;k<Nz-1;k++)
    		{
    			ijk=(long)((k*Ny+j)*Nx_LG+i);

    			ijk_i1=(long)((k*Ny+j)*Nx_LG+i-1);
    			ijk_i2=(long)((k*Ny+j)*Nx_LG+i+1);

    			ijk_j1=(long)((k*Ny+j-1)*Nx_LG+i);
    			ijk_j2=(long)((k*Ny+j+1)*Nx_LG+i);

    			if(i==0)
    			{
    				V_out_x1=V_out_twothirds[ijk_i2];
    			}
    			else
    			{
    				V_out_x1=V_out_twothirds[ijk_i1];
    			}

    			if(i==Nx_LG-1)
    			{
    				V_out_x2=V_out_twothirds[ijk_i1];
    			}
    			else
    			{
    				V_out_x2=V_out_twothirds[ijk_i2];
    			}

    			if(j==0)
    			{
    				V_out_y1=V_out_twothirds[ijk_j2];
    			}
    			else
    			{
    				V_out_y1=V_out_twothirds[ijk_j1];
    			}

    			if(j==Ny-1)
    			{
    				V_out_y2=V_out_twothirds[ijk_j1];
    			}
    			else
    			{
    				V_out_y2=V_out_twothirds[ijk_j2];
    			}


    			V_in[k]=-dx_sq/eps_prof[ijk]*rho_elec[ijk]-(V_out_x1+V_out_x2)-dxdy*(V_out_y1+V_out_y2);

    		}
    		V_in[Nz-1]=0.0;

    		solve_eq_tridiag_1st(Nz,V_in,V_out,Aij);


    		for(k=0;k<Nz;k++)
    		{
    			ijk=(long)((k*Ny+j)*Nx_LG+i);
    			V_out_one[ijk]=V_out[k];
    		}

        }

        free(V_out);
    	free(V_in);
    	for(k=0;k<Nz;k++)
		{
			free(Aij[k]);
		}
		free(Aij);
		//  along z-direction over //




    for(ijk=0;ijk<NxNyNz_LG;ijk++)
    {
		pot_elec[ijk]=V_out_one[ijk];
    }


    	/*
    	///////// check //////
		FILE *fp=fopen("check_ADI.dat","w");
		for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)for(i=0;i<Nx;i++)
		{
			ijk=(long)((k*Ny+j)*Nx+i);
			fprintf(fp,"%d %d %d %10.4e\n",i,j,k,V_out_one[ijk]);
		}
		fclose(fp);exit(0);
		*/



	free(V_out_zero);
    free(V_out_onethird);
    free(V_out_twothirds);
    free(V_out_one);


}  //////////////////// ADI over ///////////////////////////






void solve_pot_elec_ADI_linearized()  // for homogeneous epsilon //
{
	int i, j, k;
    long ijk;
    long ijk_i1,ijk_i2;
    long ijk_j1,ijk_j2;
    long ijk_k1,ijk_k2;

    double V_out_x1,V_out_x2;
    double V_out_y1,V_out_y2;
    double V_out_z1,V_out_z2;


    double **Aij,*V_out,*V_in;
    double *V_out_zero,*V_out_onethird,*V_out_twothirds,*V_out_one;



    V_out_zero = (double *)malloc(sizeof(double)*NxNyNz_LG);
    V_out_onethird = (double *)malloc(sizeof(double)*NxNyNz_LG);
    V_out_twothirds = (double *)malloc(sizeof(double)*NxNyNz_LG);
    V_out_one = (double *)malloc(sizeof(double)*NxNyNz_LG);



    for(ijk=0;ijk<NxNyNz_LG;ijk++)
    {
		V_out_zero[ijk]=pot_elec[ijk];
    }




		//  along y-direction //
		Aij = (double **)malloc(sizeof(double)*Ny);
    	for(j=0;j<Ny;j++)
    	{
        	Aij[j] = (double *)malloc(sizeof(double)*3);
    	}
    	V_out = (double *)malloc(sizeof(double)*Ny);
    	V_in = (double *)malloc(sizeof(double)*Ny);


    	for(k=0;k<Nz;k++)for(i=0;i<Nx_LG;i++)
        {

        	Aij[0][1]=-1.0;Aij[0][2]=1.0;
    		for(j=1;j<Ny-1;j++)
    		{
    			ijk=(long)((k*Ny+j)*Nx_LG+i);

    			Aij[j][0]=dxdy;
    			Aij[j][1]=-(2.0*(1.0+dxdy+dxdz)+dx_sq/eps_prof[ijk]*(Z_plus_sq*rho_elec_plus[ijk]+Z_minus_sq*rho_elec_minus[ijk]));
    			Aij[j][2]=dxdy;
    		}
    		Aij[Ny-1][0]=-1.0;Aij[Ny-1][1]=1.0;


    		V_in[0]=0.0;
    		for(j=1;j<Ny-1;j++)
    		{
    			ijk=(long)((k*Ny+j)*Nx_LG+i);

    			ijk_i1=(long)((k*Ny+j)*Nx_LG+i-1);
    			ijk_i2=(long)((k*Ny+j)*Nx_LG+i+1);

    			ijk_k1=(long)(((k-1)*Ny+j)*Nx_LG+i);
    			ijk_k2=(long)(((k+1)*Ny+j)*Nx_LG+i);

    			if(i==0)
    			{
    				V_out_x1=V_out_zero[ijk_i2];
    			}
    			else
    			{
    				V_out_x1=V_out_zero[ijk_i1];
    			}

    			if(i==Nx_LG-1)
    			{
    				V_out_x2=V_out_zero[ijk_i1];
    			}
    			else
    			{
    				V_out_x2=V_out_zero[ijk_i2];
    			}

    			if(k==0)
    			{
    				V_out_z1=V_out_zero[ijk_k2];
    			}
    			else
    			{
    				V_out_z1=V_out_zero[ijk_k1];
    			}

    			if(k==Nz-1)
    			{
    				V_out_z2=V_out_zero[ijk_k1];
    			}
    			else
    			{
    				V_out_z2=V_out_zero[ijk_k2];
    			}


    			V_in[j]=-dx_sq/eps_prof[ijk]*(Z_polym*rho_elec_polym[ijk]+Z_ctr*rho_elec_ctr[ijk]
    					+Z_plus*rho_elec_plus[ijk]*(1.0+Z_plus*V_out_zero[ijk])+Z_minus*rho_elec_minus[ijk]*(1.0+Z_minus*V_out_zero[ijk]))
    					-(V_out_x1+V_out_x2)-dxdz*(V_out_z1+V_out_z2);

    		}
    		V_in[Ny-1]=0.0;

    		solve_eq_tridiag_1st(Ny,V_in,V_out,Aij);



    		for(j=0;j<Ny;j++)
    		{
    			ijk=(long)((k*Ny+j)*Nx_LG+i);
    			V_out_onethird[ijk]=V_out[j];
    		}

        }

        free(V_out);
    	free(V_in);
    	for(j=0;j<Ny;j++)
		{
			free(Aij[j]);
		}
		free(Aij);
		//  along y-direction over //




    	//  along x-direction //
    	Aij = (double **)malloc(sizeof(double)*Nx_LG);
    	for(i=0;i<Nx_LG;i++)
    	{
        	Aij[i] = (double *)malloc(sizeof(double)*3);
    	}
    	V_out = (double *)malloc(sizeof(double)*Nx_LG);
    	V_in = (double *)malloc(sizeof(double)*Nx_LG);


    	for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)
        {

        	Aij[0][1]=-1.0;Aij[0][2]=1.0;
    		for(i=1;i<Nx_LG-1;i++)
    		{
    			ijk=(long)((k*Ny+j)*Nx_LG+i);

    			Aij[i][0]=1.0;
    			Aij[i][1]=-(2.0*(1.0+dxdy+dxdz)+dx_sq/eps_prof[ijk]*(Z_plus_sq*rho_elec_plus[ijk]+Z_minus_sq*rho_elec_minus[ijk]));
    			Aij[i][2]=1.0;
    		}
    		Aij[Nx_LG-1][0]=-1.0;Aij[Nx_LG-1][1]=1.0;


    		V_in[0]=0.0;
    		for(i=1;i<Nx_LG-1;i++)
    		{
    			ijk=(long)((k*Ny+j)*Nx_LG+i);

    			ijk_j1=(long)((k*Ny+j-1)*Nx_LG+i);
    			ijk_j2=(long)((k*Ny+j+1)*Nx_LG+i);

    			ijk_k1=(long)(((k-1)*Ny+j)*Nx_LG+i);
    			ijk_k2=(long)(((k+1)*Ny+j)*Nx_LG+i);

    			if(j==0)
    			{
    				V_out_y1=V_out_onethird[ijk_j2];
    			}
    			else
    			{
    				V_out_y1=V_out_onethird[ijk_j1];
    			}

    			if(j==Ny-1)
    			{
    				V_out_y2=V_out_onethird[ijk_j1];
    			}
    			else
    			{
    				V_out_y2=V_out_onethird[ijk_j2];
    			}

    			if(k==0)
    			{
    				V_out_z1=V_out_onethird[ijk_k2];
    			}
    			else
    			{
    				V_out_z1=V_out_onethird[ijk_k1];
    			}

    			if(k==Nz-1)
    			{
    				V_out_z2=V_out_onethird[ijk_k1];
    			}
    			else
    			{
    				V_out_z2=V_out_onethird[ijk_k2];
    			}


    			V_in[i]=-dx_sq/eps_prof[ijk]*(Z_polym*rho_elec_polym[ijk]+Z_ctr*rho_elec_ctr[ijk]
    					+Z_plus*rho_elec_plus[ijk]*(1.0+Z_plus*V_out_onethird[ijk])+Z_minus*rho_elec_minus[ijk]*(1.0+Z_minus*V_out_onethird[ijk]))
    					-dxdy*(V_out_y1+V_out_y2)-dxdz*(V_out_z1+V_out_z2);

    		}
    		V_in[Nx_LG-1]=0.0;

    		solve_eq_tridiag_1st(Nx_LG,V_in,V_out,Aij);



    		for(i=0;i<Nx_LG;i++)
    		{
    			ijk=(long)((k*Ny+j)*Nx_LG+i);
    			V_out_twothirds[ijk]=V_out[i];
    		}

        }

        free(V_out);
    	free(V_in);
    	for(i=0;i<Nx_LG;i++)
		{
			free(Aij[i]);
		}
		free(Aij);
		//  along x-direction over //





		//  along z-direction //
		Aij = (double **)malloc(sizeof(double)*Nz);
    	for(k=0;k<Nz;k++)
    	{
        	Aij[k] = (double *)malloc(sizeof(double)*3);
    	}
    	V_out = (double *)malloc(sizeof(double)*Nz);
    	V_in = (double *)malloc(sizeof(double)*Nz);


    	for(j=0;j<Ny;j++)for(i=0;i<Nx_LG;i++)
        {

        	Aij[0][1]=-1.0;Aij[0][2]=1.0;
    		for(k=1;k<Nz-1;k++)
    		{
    			ijk=(long)((k*Ny+j)*Nx_LG+i);

    			Aij[k][0]=dxdz;
    			Aij[k][1]=-(2.0*(1.0+dxdy+dxdz)+dx_sq/eps_prof[ijk]*(Z_plus_sq*rho_elec_plus[ijk]+Z_minus_sq*rho_elec_minus[ijk]));
    			Aij[k][2]=dxdz;
    		}
    		Aij[Nz-1][0]=-1.0;Aij[Nz-1][1]=1.0;


    		V_in[0]=0.0;
    		for(k=1;k<Nz-1;k++)
    		{
    			ijk=(long)((k*Ny+j)*Nx_LG+i);

    			ijk_i1=(long)((k*Ny+j)*Nx_LG+i-1);
    			ijk_i2=(long)((k*Ny+j)*Nx_LG+i+1);

    			ijk_j1=(long)((k*Ny+j-1)*Nx_LG+i);
    			ijk_j2=(long)((k*Ny+j+1)*Nx_LG+i);

    			if(i==0)
    			{
    				V_out_x1=V_out_twothirds[ijk_i2];
    			}
    			else
    			{
    				V_out_x1=V_out_twothirds[ijk_i1];
    			}

    			if(i==Nx_LG-1)
    			{
    				V_out_x2=V_out_twothirds[ijk_i1];
    			}
    			else
    			{
    				V_out_x2=V_out_twothirds[ijk_i2];
    			}

    			if(j==0)
    			{
    				V_out_y1=V_out_twothirds[ijk_j2];
    			}
    			else
    			{
    				V_out_y1=V_out_twothirds[ijk_j1];
    			}

    			if(j==Ny-1)
    			{
    				V_out_y2=V_out_twothirds[ijk_j1];
    			}
    			else
    			{
    				V_out_y2=V_out_twothirds[ijk_j2];
    			}


    			V_in[k]=-dx_sq/eps_prof[ijk]*(Z_polym*rho_elec_polym[ijk]+Z_ctr*rho_elec_ctr[ijk]
    					+Z_plus*rho_elec_plus[ijk]*(1.0+Z_plus*V_out_twothirds[ijk])+Z_minus*rho_elec_minus[ijk]*(1.0+Z_minus*V_out_twothirds[ijk]))
    					-(V_out_x1+V_out_x2)-dxdy*(V_out_y1+V_out_y2);

    		}
    		V_in[Nz-1]=0.0;

    		solve_eq_tridiag_1st(Nz,V_in,V_out,Aij);


    		for(k=0;k<Nz;k++)
    		{
    			ijk=(long)((k*Ny+j)*Nx_LG+i);
    			V_out_one[ijk]=V_out[k];
    		}

        }

        free(V_out);
    	free(V_in);
    	for(k=0;k<Nz;k++)
		{
			free(Aij[k]);
		}
		free(Aij);
		//  along z-direction over //




    for(ijk=0;ijk<NxNyNz_LG;ijk++)
    {
		pot_elec[ijk]=V_out_one[ijk];
    }


    	/*
    	///////// check //////
		FILE *fp=fopen("check_ADI.dat","w");
		for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)for(i=0;i<Nx;i++)
		{
			ijk=(long)((k*Ny+j)*Nx+i);
			fprintf(fp,"%d %d %d %10.4e\n",i,j,k,V_out_one[ijk]);
		}
		fclose(fp);exit(0);
		*/



	free(V_out_zero);
    free(V_out_onethird);
    free(V_out_twothirds);
    free(V_out_one);


}  //////////////////// ADI_linearized over ///////////////////////////





void solve_PB_CosineFFT(double *eta)
{
    int i,j,k;
    int i1,i2;
    long ijk;

    int iter_PB;

    double err_max,err_check;

    double *pot_elec_old;

    double u_plus_LG,u_minus_LG,eta_LG;

    double *func_in,*func_out;

    fftw_plan p_forward, p_backward;


    pot_elec_old=(double *)malloc(sizeof(double)*NxNyNz_LG);

    func_in=(double *)malloc(sizeof(double)*NxNyNz_LG);
    func_out=(double *)malloc(sizeof(double)*NxNyNz_LG);



    p_forward = fftw_plan_r2r_3d(Nz, Ny, Nx_LG, func_in, func_out, FFTW_REDFT10, FFTW_REDFT10, FFTW_REDFT10, FFTW_ESTIMATE);
	p_backward = fftw_plan_r2r_3d(Nz, Ny, Nx_LG, func_out, func_in, FFTW_REDFT01, FFTW_REDFT01, FFTW_REDFT01, FFTW_ESTIMATE);

	//p_forward = fftw_plan_r2r_1d(Nx_LG, func_in, func_out, FFTW_REDFT10, FFTW_ESTIMATE);
	//p_backward = fftw_plan_r2r_1d(Nx_LG, func_out, func_in, FFTW_REDFT01, FFTW_ESTIMATE);




    iter_PB=0;

	do
	{
        iter_PB=iter_PB+1;

        for(ijk=0;ijk<NxNyNz_LG;ijk++)
        {
       		pot_elec_old[ijk]=pot_elec[ijk];
       	}

        for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)
        {

			for(i=0;i<Nx;i++)
			{
				ijk=(long)((k*Ny+j)*Nx_LG+i);

				rho_elec_plus[ijk]=fugac_plus*exp(-Z_plus*pot_elec[ijk]-u_plus[ijk]-v_plus_ratio*eta[ijk]);
				rho_elec_minus[ijk]=fugac_minus*exp(-Z_minus*pot_elec[ijk]-u_minus[ijk]-v_minus_ratio*eta[ijk]);
				rho_elec_polym[ijk]=phA_chg[ijk]/v0;
			}

			ijk=(long)((k*Ny+j)*Nx+Nx-1);
			u_plus_LG=u_plus[ijk];
			u_minus_LG=u_minus[ijk];
			eta_LG=eta[ijk];

			for(i=Nx;i<Nx_LG;i++)
			{
				ijk=(long)((k*Ny+j)*Nx_LG+i);

				rho_elec_plus[ijk]=fugac_plus*exp(-Z_plus*pot_elec[ijk]-u_plus_LG-v_plus_ratio*eta_LG);
				rho_elec_minus[ijk]=fugac_minus*exp(-Z_minus*pot_elec[ijk]-u_minus_LG-v_minus_ratio*eta_LG);
				rho_elec_polym[ijk]=0.0;
			}
        }


		for(ijk=0;ijk<NxNyNz_LG;ijk++)
		{
			rho_elec[ijk]=Z_plus*rho_elec_plus[ijk]+Z_minus*rho_elec_minus[ijk]+Z_polym*rho_elec_polym[ijk]+Z_ctr*rho_elec_ctr[ijk];
		}



        //************************** self energy **************************
        getSelfenergy();
        //************************** self energy over **************************



        ////////// Cosine FFT solver //////////// 
        for(ijk=0;ijk<NxNyNz_LG;ijk++)
        {
			func_in[ijk]=rho_elec[ijk];
		}
		fftw_execute(p_forward);



		func_out[0]=0.0;
		for(ijk=0;ijk<NxNyNz_LG;ijk++)
        {
			func_out[0]+=pot_elec[ijk];
		}
		func_out[0]*=dxyz;

		//printf("func_out_Simple=%10.3e\n",func_out[0]);


		for(ijk=1;ijk<NxNyNz_LG;ijk++) // ijk != 0 //
        {
        	func_out[ijk]/=kxyz_LG[ijk]*eps_prof[ijk];
		}
		fftw_execute(p_backward);

		for(ijk=0;ijk<NxNyNz_LG;ijk++)
		{
			func_in[ijk]/=(8.0*NxNyNz_LG);
		}


		/*
		FILE *fp=fopen("psi_check.dat","w");
		for(i=0;i<Nx_LG;i++)
		{
			fprintf(fp,"%d %10.3e %10.3e\n",i,func_out[ijk],func_in[ijk]);
		}
		fclose(fp);exit(0);
		*/
		/////////////////////////////////////////



		for(ijk=0;ijk<NxNyNz_LG;ijk++)
		{
    		pot_elec[ijk]=wopt_PB*func_in[ijk]+(1.0-wopt_PB)*pot_elec_old[ijk];
   		}

		err_max=0.0;
		for(ijk=0;ijk<NxNyNz_LG;ijk++)
		{
			err_check=pow((pot_elec[ijk]-pot_elec_old[ijk]),2);
			if(err_check>err_max)err_max=err_check;
		}
		err_max=sqrt(err_max);



				if(SelfEnergy_type==0||SelfEnergy_long==0)
				{
					if(iter_PB%50==0)
					{
						printf("iter_PB=%d,err_max_PB=%10.5e\n",iter_PB,err_max);  // check //
					}
				}
				else
				{
					if(iter_PB%1==0)
					{
						printf("iter_PB=%d,err_max_PB=%10.5e\n",iter_PB,err_max);  // check //
					}
				}


	}while(err_max>Sm_PB&&iter_PB<MaxIT_PB);

	//if(iter%20==0)printf("iter=%d,err_max_PB=%10.5e,iter_PB=%d\n",iter,err_max,iter_PB);  // check //

	err_PB=err_max;


	/*
	///// get electric field /////
	for(i=0;i<Nx_LG;i++)
	{
		if((i>0)&&(i<Nx_LG-1))
		{
			i1=i-1;
			i2=i+1;
			field_elec[i]=0.5*(pot_elec[i1]-pot_elec[i2])/dx;
		}
	}

	i=0;i2=i+1;
	field_elec[i]=field_elec[i2];

	i=Nx_LG-1;i2=i-1;
	field_elec[i]=field_elec[i2];


	for(i=0;i<Nx_LG;i++)
	{
		field_elec_sq[i]=field_elec[i]*field_elec[i];
	}
	*/


	free(pot_elec_old);

	free(func_in);
	free(func_out);


}
//////////////////// solve_PB_CosineFFT over ///////////////////////////





void solve_PB_linearized_CosineFFT(double *eta)
{
    int i,j,k;
    int i1,i2;
    long ijk;

    int iter_PB;

    double err_max,err_check;

    double *pot_elec_old;

    double u_plus_LG,u_minus_LG,eta_LG;

    double *func_in,*func_out;

    double prefactor_psi;

    fftw_plan p_forward, p_backward;


    pot_elec_old=(double *)malloc(sizeof(double)*NxNyNz_LG);

    func_in=(double *)malloc(sizeof(double)*NxNyNz_LG);
    func_out=(double *)malloc(sizeof(double)*NxNyNz_LG);



    p_forward = fftw_plan_r2r_3d(Nz, Ny, Nx_LG, func_in, func_out, FFTW_REDFT10, FFTW_REDFT10, FFTW_REDFT10, FFTW_ESTIMATE);
	p_backward = fftw_plan_r2r_3d(Nz, Ny, Nx_LG, func_out, func_in, FFTW_REDFT01, FFTW_REDFT01, FFTW_REDFT01, FFTW_ESTIMATE);




	prefactor_psi=1e3*kappa_sq_bulk;



    iter_PB=0;

	do
	{
        iter_PB=iter_PB+1;

        for(ijk=0;ijk<NxNyNz_LG;ijk++)
        {
       		pot_elec_old[ijk]=pot_elec[ijk];
       	}

        for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)
        {

			for(i=0;i<Nx;i++)
			{
				ijk=(long)((k*Ny+j)*Nx_LG+i);

				rho_elec_plus[ijk]=fugac_plus*exp(-Z_plus*pot_elec[ijk]-u_plus[ijk]-v_plus_ratio*eta[ijk]);
				rho_elec_minus[ijk]=fugac_minus*exp(-Z_minus*pot_elec[ijk]-u_minus[ijk]-v_minus_ratio*eta[ijk]);
				rho_elec_polym[ijk]=phA_chg[ijk]/v0;
			}

			ijk=(long)((k*Ny+j)*Nx+Nx-1);
			u_plus_LG=u_plus[ijk];
			u_minus_LG=u_minus[ijk];
			eta_LG=eta[ijk];

			for(i=Nx;i<Nx_LG;i++)
			{
				ijk=(long)((k*Ny+j)*Nx_LG+i);

				rho_elec_plus[ijk]=fugac_plus*exp(-Z_plus*pot_elec[ijk]-u_plus_LG-v_plus_ratio*eta_LG);
				rho_elec_minus[ijk]=fugac_minus*exp(-Z_minus*pot_elec[ijk]-u_minus_LG-v_minus_ratio*eta_LG);
				rho_elec_polym[ijk]=0.0;
			}
        }


		for(ijk=0;ijk<NxNyNz_LG;ijk++)
		{
			rho_elec[ijk]=Z_plus*rho_elec_plus[ijk]+Z_minus*rho_elec_minus[ijk]+Z_polym*rho_elec_polym[ijk]+Z_ctr*rho_elec_ctr[ijk];
		}



        //************************** self energy **************************
        getSelfenergy();
        //************************** self energy over **************************



        ////////// Cosine FFT solver //////////// 
        for(ijk=0;ijk<NxNyNz_LG;ijk++)
        {
			func_in[ijk]=rho_elec[ijk]/eps_prof[ijk]+prefactor_psi*pot_elec_old[ijk];
		}
		fftw_execute(p_forward);


		/*
		func_out[0]=0.0;
		for(ijk=0;ijk<NxNyNz_LG;ijk++)
        {
			func_out[0]+=pot_elec[ijk];
		}
		func_out[0]*=dxyz;
		*/


		for(ijk=0;ijk<NxNyNz_LG;ijk++)
        {
        	func_out[ijk]/=(kxyz_LG[ijk]+prefactor_psi);
		}
		fftw_execute(p_backward);

		for(ijk=0;ijk<NxNyNz_LG;ijk++)
		{
			func_in[ijk]/=(8.0*NxNyNz_LG);
		}




		for(ijk=0;ijk<NxNyNz_LG;ijk++)
		{
    		pot_elec[ijk]=wopt_PB*func_in[ijk]+(1.0-wopt_PB)*pot_elec_old[ijk];
   		}

		err_max=0.0;
		for(ijk=0;ijk<NxNyNz_LG;ijk++)
		{
			err_check=pow((pot_elec[ijk]-pot_elec_old[ijk]),2);
			if(err_check>err_max)err_max=err_check;
		}
		err_max=sqrt(err_max);



				if(SelfEnergy_type==0||SelfEnergy_long==0)
				{
					if(iter_PB%50==0)
					{
						printf("iter_PB=%d,err_max_PB=%10.5e\n",iter_PB,err_max);  // check //
					}
				}
				else
				{
					if(iter_PB%1==0)
					{
						printf("iter_PB=%d,err_max_PB=%10.5e\n",iter_PB,err_max);  // check //
					}
				}


	}while(err_max>Sm_PB&&iter_PB<MaxIT_PB);

	//if(iter%20==0)printf("iter=%d,err_max_PB=%10.5e,iter_PB=%d\n",iter,err_max,iter_PB);  // check //

	err_PB=err_max;


	/*
	///// get electric field /////
	for(i=0;i<Nx_LG;i++)
	{
		if((i>0)&&(i<Nx_LG-1))
		{
			i1=i-1;
			i2=i+1;
			field_elec[i]=0.5*(pot_elec[i1]-pot_elec[i2])/dx;
		}
	}

	i=0;i2=i+1;
	field_elec[i]=field_elec[i2];

	i=Nx_LG-1;i2=i-1;
	field_elec[i]=field_elec[i2];


	for(i=0;i<Nx_LG;i++)
	{
		field_elec_sq[i]=field_elec[i]*field_elec[i];
	}
	*/


	free(pot_elec_old);

	free(func_in);
	free(func_out);


}
//////////////////// solve_PB_linearized_CosineFFT over ///////////////////////////




void solve_eq_tridiag(int n,double *in,double *out,double **aij)   //  Reflection BC at left end; natural BC at right end //
{
    int i, j, k;
    double multip;



    multip=1.0/aij[0][1];
    aij[0][2]*=multip;
    in[0]*=multip;

    //aij[0][1]=1.0;


   	for(i=1;i<n-1;i++)
   	//for(i=1;i<n;i++)
    {
        multip=1.0/aij[i][0];
        for(j=1;j<3;j++)
        {
            aij[i][j]*=multip;
        }
        in[i]*=multip;

        //aij[i][0]=1.0;
    }

    for(i=1;i<n-1;i++)
   	//for(i=1;i<n;i++)
    {
        multip=1.0/(aij[i][1]-aij[i-1][2]);

        aij[i][2]*=multip;
        in[i]=(in[i]-in[i-1])*multip;

        //aij[i][1]=1.0;
    }

    for(i=n-2;i>=0;i--)
    {
        in[i]-=aij[i][2]*in[i+1];
    }


    for(i=0;i<n;i++)
    {
        out[i]=in[i];
    }

    //printf("in[n-1]=%10.4e\n",in[n-1]);exit(0);

}






void solve_eq_tridiag_1st(int n,double *in,double *out,double **aij)   //  Reflection BC at both ends //
{
    int i, j, k;
    double multip;



    multip=1.0/aij[0][1];
    aij[0][2]*=multip;
    in[0]*=multip;

    //aij[0][1]=1.0;


   	//for(i=1;i<n-1;i++)
   	for(i=1;i<n;i++)
    {
        multip=1.0/aij[i][0];
        for(j=1;j<3;j++)
        {
            aij[i][j]*=multip;
        }
        in[i]*=multip;

        //aij[i][0]=1.0;
    }

    //for(i=1;i<n-1;i++)
   	for(i=1;i<n;i++)
    {
        multip=1.0/(aij[i][1]-aij[i-1][2]);

        aij[i][2]*=multip;
        in[i]=(in[i]-in[i-1])*multip;

        //aij[i][1]=1.0;
    }

    for(i=n-2;i>=0;i--)
    {
        in[i]-=aij[i][2]*in[i+1];
    }


    for(i=0;i<n;i++)
    {
        out[i]=in[i];
    }

    //printf("in[n-1]=%10.4e\n",in[n-1]);exit(0);

}



void solve_eq_tridiag_2nd(int n,double *in,double *out,double **aij)   //  Natural BC at both ends //
{
    int i, j, k;
    double multip;



    multip=1.0/aij[0][1];
    aij[0][2]*=multip;
    in[0]*=multip;

    //aij[0][1]=1.0;


   	for(i=1;i<n-1;i++)
   	//for(i=1;i<n;i++)
    {
        multip=1.0/aij[i][0];
        for(j=1;j<3;j++)
        {
            aij[i][j]*=multip;
        }
        in[i]*=multip;

        //aij[i][0]=1.0;
    }

    for(i=1;i<n-1;i++)
   	//for(i=1;i<n;i++)
    {
        multip=1.0/(aij[i][1]-aij[i-1][2]);

        aij[i][2]*=multip;
        in[i]=(in[i]-in[i-1])*multip;

        //aij[i][1]=1.0;
    }

    //for(i=n-2;i>=0;i--)
    for(i=n-2;i>0;i--)
    {
        in[i]-=aij[i][2]*in[i+1];
    }


    for(i=0;i<n;i++)
    {
        out[i]=in[i];
    }

}




void function_Erf()
{
	int i;
	double sum;


	sum=0.0;
	for(i=0;i<N_Erf;i++)
	{
		x_Erf[i]=i*dx_Erf;
		sum+=2.0/Pi_sqrt*exp(-x_Erf[i]*x_Erf[i])*dx_Erf;
		y_Erf[i]=sum;
		y_Erfc[i]=1-sum;
	}

}




void function_Gauss()
{
	int i;
	double prefactor;


	prefactor=3.0/(2.0*Pi*b0_sq);
	prefactor=pow(prefactor,0.5);


	for(i=0;i<N_Gauss;i++)
	{
		x_Gauss[i]=i*dx_Gauss;
		f_Gauss[i]=prefactor*exp(-3.0*x_Gauss[i]*x_Gauss[i]/(2.0*b0_sq));
	}

}




void find_H_brush(double *phA)
{
	int i,j,k;
	long ijk;
	double phA_cutoff;
	double prefactor;


	prefactor=0.0;
	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		prefactor+=phA[ijk];
	}


	H_brush=0.0;
	for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)for(i=0;i<Nx;i++)
	{
		ijk=(long)((k*Ny+j)*Nx+i);
		H_brush+=rx[i]*phA[ijk];
	}
	H_brush=2.0*H_brush/prefactor;


	V_brush=prefactor*dxyz;


}



void solve_Green(int n,double *gA,double *gB,double gC,double gD,int gj)
{
   	int i;
	double *func_in,*func_out,**Mij;

	double wk,delk,g_exact;


	func_in=(double *)malloc(sizeof(double)*n);
	func_out=(double *)malloc(sizeof(double)*n);

	Mij=(double **)malloc(sizeof(double)*n);
  	for(i=0;i<n;i++)
  	{
    	Mij[i]=(double *)malloc(sizeof(double)*3);
  	}


  	G_out=0.0; //clear //

  	for(i=0;i<n;i++)
    {
    	if(i==gj)
    	{
    		func_in[i]=gB[i];
    	}
    	else
    	{
    		func_in[i]=0.0;
    	}
    }

  	for(i=0;i<n;i++)
    {
        if(i==0)
        {
            Mij[i][0]=0.0;
            Mij[i][1]=gC;
            Mij[i][2]=1.0;
       	}
        else if(i==n-1)
       	{

            Mij[i][0]=1.0;
           	Mij[i][1]=gD;
            Mij[i][2]=0.0;
        }
        else
        {
            Mij[i][0]=1.0;
            Mij[i][1]=gA[i];
            Mij[i][2]=1.0;
        }
    }


    //solve_eq_tridiag(n,func_in,func_out,Mij);
    solve_eq_tridiag_1st(n,func_in,func_out,Mij);

  	G_out=func_out[gj];
  	//printf("G_out=%10.4e\n",G_out); //exit(0);  // check //



	free(func_in);
	free(func_out);

	for(i=0;i<n;i++)
	{
		free(Mij[i]);
	}
	free(Mij);

}




void Simpson_integral(int n,double h_simp,double *y_simp)
{
	int i,j;
	int n_half;
	double yA,yB,yC;


	n_half=n/2;

	func_out_Simpson=0.0;

	for(j=0;j<n_half-1;j++)
	{

		i=2*j;

		if(y_simp[i]!=0)
		{
			yA=y_simp[i];
			yB=y_simp[i+1];
			yC=y_simp[i+2];

			func_out_Simpson+=h_simp/3.0*(yA+4.0*yB+yC);
		}

	}

	//printf("func_out_Simpson=%10.3e\n",func_out_Simpson);exit(0);

}





void Simpson_integral_diff_h(int n,double *h_simp,double *y_simp)
{
	int i,j;
	int n_half;
	double A,B,C,D;
	double yA,yB,yC;
	double out;


	n_half=n/2;

	out=0.0;

	for(j=0;j<n_half-1;j++)
	{
		i=2*j;

		A=2.0-h_simp[i+1]/h_simp[i];
		B=pow((h_simp[i]+h_simp[i+1]),2.0)/(h_simp[i]*h_simp[i+1]);
		C=2.0-h_simp[i]/h_simp[i+1];
		D=1.0/6*(h_simp[i]+h_simp[i+1]);

		yA=y_simp[i];
		yB=y_simp[i+1];
		yC=y_simp[i+2];

		out+=D*(A*yA+B*yB+C*yC);

		//printf("j=%d,out=%10.3e\n",j,out);
	}
	//exit(0);

	G_diff_k_sum=out;

}



void getSelfenergy()  // 3D //
{
	int i,j,k;
	long jk,ijk,ijk_LG;

   	double *u_plus_old,*u_minus_old,*u_polym_old,*u_ctr_old;



   	u_plus_old=(double *)malloc(sizeof(double)*NxNyNz);
	u_minus_old=(double *)malloc(sizeof(double)*NxNyNz);
	u_polym_old=(double *)malloc(sizeof(double)*NxNyNz);
	u_ctr_old=(double *)malloc(sizeof(double)*NxNyNz);



	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		u_plus_old[ijk]=u_plus[ijk];
		u_minus_old[ijk]=u_minus[ijk];
		u_polym_old[ijk]=u_polym[ijk];
		u_ctr_old[ijk]=u_ctr[ijk];
	}


	if(SelfEnergy_type==1)
    {

    	for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)
		{

			jk=(long)(k*Ny+j);

			for(i=0;i<Nx;i++)
			{
				ijk=(long)(jk*Nx+i);
				ijk_LG=(long)(jk*Nx_LG+i);

				kappa_sq[ijk]=(Z_plus_sq*rho_elec_plus[ijk_LG]+Z_minus_sq*rho_elec_minus[ijk_LG]
					+Z_polym_sq*rho_elec_polym[ijk_LG]+Z_ctr_sq*rho_elec_ctr[ijk_LG])/eps_prof[ijk_LG];

       			kappa[ijk]=sqrt(kappa_sq[ijk]);

			}

		}


		get_u_Short();  //short term self energy
 
        if(SelfEnergy_long==1)
        {
        	if(iter==1||iter%Step_u_L==0)
        	{
        		get_u_Long();  // long term self energy

        		printf("************* Long range self-energy enters *************\n");
        	}
        }



        for(ijk=0;ijk<NxNyNz;ijk++)
		{
			u_plus[ijk]=u_plus_S[ijk]+u_plus_L[ijk];
			u_minus[ijk]=u_minus_S[ijk]+u_minus_L[ijk];
			u_polym[ijk]=u_polym_S[ijk]+u_polym_L[ijk];
			u_ctr[ijk]=u_ctr_S[ijk]+u_ctr_L[ijk];
		}


	    for(ijk=0;ijk<NxNyNz;ijk++)
		{
			u_plus[ijk]=wopt_u*u_plus[ijk]+(1.0-wopt_u)*u_plus_old[ijk];
			u_minus[ijk]=wopt_u*u_minus[ijk]+(1.0-wopt_u)*u_minus_old[ijk];
			u_polym[ijk]=wopt_u*u_polym[ijk]+(1.0-wopt_u)*u_polym_old[ijk];
			u_ctr[ijk]=wopt_u*u_ctr[ijk]+(1.0-wopt_u)*u_ctr_old[ijk];
		}


    }
    else if(SelfEnergy_type==0)
    {

       	for(ijk=0;ijk<NxNyNz;ijk++)
       	{
       		u_plus[ijk]=0.0;
       		u_minus[ijk]=0.0;
       		u_polym[ijk]=0.0;
       		u_ctr[ijk]=0.0;
       	}

    }



    free(u_plus_old);
    free(u_minus_old);
    free(u_polym_old);
    free(u_ctr_old);


}





void get_u_Short()  // 3D //
{
	int i,j,k;
	long jk,ijk,ijk_LG;


	for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)
	{

		jk=(long)(k*Ny+j);

		for(i=0;i<Nx;i++)
		{
			ijk=(long)(jk*Nx+i);
			ijk_LG=(long)(jk*Nx_LG+i);


			a_kap_Pi=a_plus*kappa[ijk]/Pi_sqrt;
	    	i_Erf=(int)(a_kap_Pi/dx_Erf);

		    u_plus_S[ijk]=1.0/a_plus;   // Born term //
		    u_plus_S[ijk]-=kappa[ijk]*exp(a_kap_Pi*a_kap_Pi)*y_Erfc[i_Erf];  // correlation term //
	   		u_plus_S[ijk]*=Z_plus_sq/eps_r_prof[ijk_LG]*28.47;



		   	a_kap_Pi=a_minus*kappa[ijk]/Pi_sqrt;
		   	i_Erf=(int)(a_kap_Pi/dx_Erf);

		   	u_minus_S[ijk]=1.0/a_minus;   // Born term //
  	  		u_minus_S[ijk]-=kappa[ijk]*exp(a_kap_Pi*a_kap_Pi)*y_Erfc[i_Erf];  // correlation term //
	    	u_minus_S[ijk]*=Z_minus_sq/eps_r_prof[ijk_LG]*28.47;



	    	a_kap_Pi=a_polym*kappa[ijk]/Pi_sqrt;
		   	i_Erf=(int)(a_kap_Pi/dx_Erf);

		   	u_polym_S[ijk]=1.0/a_polym;   // Born term //
    		u_polym_S[ijk]-=kappa[ijk]*exp(a_kap_Pi*a_kap_Pi)*y_Erfc[i_Erf];  // correlation term //
	   		u_polym_S[ijk]*=Z_polym_sq/eps_r_prof[ijk_LG]*28.47;


		    a_kap_Pi=a_ctr*kappa[ijk]/Pi_sqrt;
		   	i_Erf=(int)(a_kap_Pi/dx_Erf);

	   		u_ctr_S[ijk]=1.0/a_ctr;   // Born term //
    		u_ctr_S[ijk]-=kappa[ijk]*exp(a_kap_Pi*a_kap_Pi)*y_Erfc[i_Erf];  // correlation term //
	   		u_ctr_S[ijk]*=Z_ctr_sq/eps_r_prof[ijk_LG]*28.47;

		}

	}


}





void get_u_Long()  // 3D //
{
	int i,j,k;
	long jk,ijk;
	int ijk_center;

	int i1,j1,k1;
	long ijk1;

	int i0,j0,k0;
	long jk0,ijk0;

	int i_shift,j_shift,k_shift;

	double *dx_sq_kappa0;
	double *dx_sq_kappa0_LG;

	double *dx_sq_kappa,*func_in,*func_out;


	double G_diff;



	dx_sq_kappa0=(double *)malloc(sizeof(double)*NxNyNz);
	dx_sq_kappa0_LG=(double *)malloc(sizeof(double)*NyNz);

	dx_sq_kappa=(double *)malloc(sizeof(double)*NxNyNz_Green);
	func_in=(double *)malloc(sizeof(double)*NxNyNz_Green);
	func_out=(double *)malloc(sizeof(double)*NxNyNz_Green);




	ijk_center=(Nz_Green_half*Ny_Green+Ny_Green_half)*Nx_Green+Nx_Green_half;




	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		dx_sq_kappa0[ijk]=dx_sq*kappa_sq[ijk];
	}

	for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)
	{
		ijk=(long)((k*Ny+j)*Nx+Nx-1);
		jk=(long)(k*Ny+j);

		dx_sq_kappa0_LG[jk]=dx_sq_kappa0[ijk];
	}


	//for(k1=7;k1<=7;k1++)for(j1=7;j1<=7;j1++)for(i1=25;i1<=25;i1++)  // check //
	//for(k1=1;k1<Nz-1;k1++)for(j1=1;j1<Ny-1;j1++)for(i1=1;i1<Nx-1;i1++)  // cut off two ends each axis //
	for(k1=0;k1<Nz;k1++)for(j1=0;j1<Ny;j1++)for(i1=0;i1<Nx;i1++)
	{

		ijk1=(long)((k1*Ny+j1)*Nx+i1);

		for(ijk=0;ijk<NxNyNz_Green;ijk++)
		{
			func_in[ijk]=0.0;
		}
		func_in[ijk_center]=-dx_sq/eps_prof[ijk1]/dxyz;  // Delta function point //



		i_shift=Nx_Green_half-i1;
		j_shift=Ny_Green_half-j1;
		k_shift=Nz_Green_half-k1;



		//////////////////// G(r',r) /////////////////
		for(ijk=0;ijk<NxNyNz_Green;ijk++)
		{
			func_out[ijk]=f_Green[ijk1][ijk];
		}


		for(k=0;k<Nz_Green;k++)  // global kappa //
		{
			k0=k-k_shift;
			if(k0<0)
			{
				k0=-k0;

				if(k0>Nz-1)k0=Nz-1;  // to be improved here //

			}
			if(k0>Nz-1)
			{
				k0=Nz2-2-k0;

				if(k0<0)k0=0;  // to be improved here //
			}

			for(j=0;j<Ny_Green;j++)
			{
				j0=j-j_shift;
				if(j0<0)
				{
					j0=-j0;

					if(j0>Ny-1)j0=Ny-1;  // to be improved here //
				}
				if(j0>Ny-1)
				{
					j0=Ny2-2-j0;

					if(j0<0)j0=0;  // to be improved here //
				}

				for(i=0;i<Nx_Green;i++)
				{
					i0=i-i_shift;

					ijk0=(long)((k0*Ny+j0)*Nx+i0);

					ijk=(long)((k*Ny_Green+j)*Nx_Green+i);


					if(i0<0)
					{
						dx_sq_kappa[ijk]=0.0;
					}
					else if(i0>Nx-1)
					{
						jk0=(long)(k0*Ny+j0);
						dx_sq_kappa[ijk]=dx_sq_kappa0_LG[jk0];
					}
					else
					{
						dx_sq_kappa[ijk]=dx_sq_kappa0[ijk0];
					}

				}

			}

		}

		solve_Green_ADI(Nx_Green,Ny_Green,Nz_Green,func_in,func_out,dx_sq_kappa);

		for(ijk=0;ijk<NxNyNz_Green;ijk++)
		{
			f_Green[ijk1][ijk]=func_out[ijk];
		}

		G_diff=f_Green[ijk1][ijk_center];

			//printf("func_out_1st=%10.3e\n",func_out[ijk_center]);
		//////////////////////////////////////////////




		////////////////// G_S(r',r) /////////////////
		for(ijk=0;ijk<NxNyNz_Green;ijk++)
		{
			func_out[ijk]=f_Green0[ijk1][ijk];

			dx_sq_kappa[ijk]=dx_sq_kappa0[ijk1];  // local kappa //
		}


		solve_Green_ADI(Nx_Green,Ny_Green,Nz_Green,func_in,func_out,dx_sq_kappa);

		for(ijk=0;ijk<NxNyNz_Green;ijk++)
		{
			f_Green0[ijk1][ijk]=func_out[ijk];
		}

		G_diff-=f_Green0[ijk1][ijk_center];

			/*
			FILE *fp=fopen("check_Green_ADI_x-axis.dat","w");
			for(i=0;i<Nx_Green;i++)
			{
				ijk=(long)((Nz_Green_half*Ny_Green+Ny_Green_half)*Nx_Green+i);
				fprintf(fp,"%d %10.4e\n",i,func_out[ijk]);
			}
			fclose(fp);

			fp=fopen("check_Green_ADI_y-axis.dat","w");
			for(j=0;j<Ny_Green;j++)
			{
				ijk=(long)((Nz_Green_half*Ny_Green+j)*Nx_Green+Nx_Green_half);
				fprintf(fp,"%d %10.4e\n",j,func_out[ijk]);
			}
			fclose(fp);
			//exit(0);

			printf("func_out_2nd=%10.3e\n",func_out[ijk_center]);
			printf("G_diff=%10.3e\n",G_diff);exit(0); // check //
			*/
		//////////////////////////////////////////////


		u_plus_L[ijk1]=(0.5*Z_plus_sq)*G_diff;
        u_minus_L[ijk1]=(0.5*Z_minus_sq)*G_diff;
        u_polym_L[ijk1]=(0.5*Z_polym_sq)*G_diff;
        u_ctr_L[ijk1]=(0.5*Z_ctr_sq)*G_diff;

	}

				/*
				k=1;j=1;
				for(i=0;i<Nx;i+=10)
				{
					ijk=(long)((k*Ny+j)*Nx+i);

					printf("%10.3e %10.4e %10.4e %10.4e %10.4e\n",rx[i],u_plus_L[ijk],u_minus_L[ijk],u_polym_L[ijk],u_ctr_L[ijk]);  // check //
				}exit(0);
				*/



	free(dx_sq_kappa0);
	free(dx_sq_kappa0_LG);

	free(dx_sq_kappa);
	free(func_in);
	free(func_out);


}





/*
void get_u_Long_trial()  // 3D //
{
	int i,j,k;
	long jk,ijk,ijk_LG;

	int i1,j1,k1;
	long ijk1;

	double *dx_sq_kappa;
	double *func_in,*func_out;

	double G_diff;



	dx_sq_kappa=(double *)malloc(sizeof(double)*NxNyNz);
	func_in=(double *)malloc(sizeof(double)*NxNyNz);
	func_out=(double *)malloc(sizeof(double)*NxNyNz);




	i1=25;j1=7;k1=7;
	ijk1=(long)((k1*Ny+j1)*Nx+i1);




	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		func_in[ijk]=0.0;
	}
	func_in[ijk1]=-dx_sq/eps_prof[ijk1]/dxyz;  // Delta function point //



	//////////////////// G(r',r) /////////////////
	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		dx_sq_kappa[ijk]=dx_sq*kappa_sq[ijk];  // global kappa //

		func_out[ijk]=f_Green[ijk1][ijk];
	}

	solve_Green_ADI(func_in,func_out,dx_sq_kappa);

	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		f_Green[ijk1][ijk]=func_out[ijk];
	}

	G_diff=f_Green[ijk1][ijk1];

		//printf("func_out_1st=%10.3e\n",func_out[ijk1]);
	//////////////////////////////////////////////



	/////////////////// G0(r',r) /////////////////
	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		dx_sq_kappa[ijk]=dx_sq*kappa_sq[ijk1];  // local kappa //
		func_out[ijk]=f_Green0[ijk1][ijk];
	}

	solve_Green_ADI(func_in,func_out,dx_sq_kappa);

	for(ijk=0;ijk<NxNyNz;ijk++)
	{
		f_Green0[ijk1][ijk]=func_out[ijk];
	}

	G_diff-=f_Green0[ijk1][ijk1];


		
		FILE *fp=fopen("check_Green_ADI_x-axis.dat","w");
		for(i=0;i<Nx;i++)
		{
			ijk=(long)((k1*Ny+j1)*Nx+i);
			fprintf(fp,"%d %10.4e\n",i,func_out[ijk]);
		}
		fclose(fp);

		fp=fopen("check_Green_ADI_y-axis.dat","w");
		for(j=0;j<Ny;j++)
		{
			ijk=(long)((k1*Ny+j)*Nx+i1);
			fprintf(fp,"%d %10.4e\n",j,func_out[ijk]);
		}
		fclose(fp);
		exit(0);
		


		//printf("func_out_2nd=%10.3e\n",func_out[ijk1]);
		//printf("G_diff=%10.3e\n",G_diff);exit(0); // check //
	//////////////////////////////////////////////



	free(dx_sq_kappa);
	free(func_in);
	free(func_out);


}
*/




void solve_Green_ADI(int nx,int ny,int nz,double *f_in,double *f_out,double *kappa_term)
{
	int i, j, k;
    long ijk;
    long ijk_i1,ijk_i2;
    long ijk_j1,ijk_j2;
    long ijk_k1,ijk_k2;

    double V_out_x1,V_out_x2;
    double V_out_y1,V_out_y2;
    double V_out_z1,V_out_z2;


    double **Aij,*V_out,*V_in;
    double *V_out_zero,*V_out_onethird,*V_out_twothirds,*V_out_one;

    int it;

    int nxnynz;



    nxnynz=nx*ny*nz;



    V_out_zero = (double *)malloc(sizeof(double)*nxnynz);
    V_out_onethird = (double *)malloc(sizeof(double)*nxnynz);
    V_out_twothirds = (double *)malloc(sizeof(double)*nxnynz);
    V_out_one = (double *)malloc(sizeof(double)*nxnynz);


    for(it=0;it<MaxIT_Green_ADI;it++)
    {

 	   	for(ijk=0;ijk<nxnynz;ijk++)
    	{
			V_out_zero[ijk]=f_out[ijk];
    	}


		//  along y-direction //
		Aij = (double **)malloc(sizeof(double)*ny);
    	for(j=0;j<ny;j++)
    	{
        	Aij[j] = (double *)malloc(sizeof(double)*3);
    	}
    	V_out = (double *)malloc(sizeof(double)*ny);
    	V_in = (double *)malloc(sizeof(double)*ny);


    	for(k=0;k<nz;k++)for(i=0;i<nx;i++)
        {

        	Aij[0][1]=-1.0;Aij[0][2]=1.0;
    		for(j=1;j<ny-1;j++)
    		{
    			ijk=(long)((k*ny+j)*nx+i);

    			Aij[j][0]=dxdy;
    			Aij[j][1]=-(2.0*(1.0+dxdy+dxdz)+kappa_term[ijk]);
    			Aij[j][2]=dxdy;
    		}
    		Aij[ny-1][0]=-1.0;Aij[ny-1][1]=1.0;


    		V_in[0]=0.0;
    		for(j=1;j<ny-1;j++)
    		{
    			ijk=(long)((k*ny+j)*nx+i);

    			ijk_i1=(long)((k*ny+j)*nx+i-1);
    			ijk_i2=(long)((k*ny+j)*nx+i+1);

    			ijk_k1=(long)(((k-1)*ny+j)*nx+i);
    			ijk_k2=(long)(((k+1)*ny+j)*nx+i);

    			if(i==0)
    			{
    				V_out_x1=V_out_zero[ijk_i2];
    			}
    			else
    			{
    				V_out_x1=V_out_zero[ijk_i1];
    			}

    			if(i==nx-1)
    			{
    				V_out_x2=V_out_zero[ijk_i1];
    			}
    			else
    			{
    				V_out_x2=V_out_zero[ijk_i2];
    			}

    			if(k==0)
    			{
    				V_out_z1=V_out_zero[ijk_k2];
    			}
    			else
    			{
    				V_out_z1=V_out_zero[ijk_k1];
    			}

    			if(k==nz-1)
    			{
    				V_out_z2=V_out_zero[ijk_k1];
    			}
    			else
    			{
    				V_out_z2=V_out_zero[ijk_k2];
    			}


    			V_in[j]=f_in[ijk]-(V_out_x1+V_out_x2)-dxdz*(V_out_z1+V_out_z2);

    		}
    		V_in[ny-1]=0.0;

    		solve_eq_tridiag_1st(ny,V_in,V_out,Aij);



    		for(j=0;j<ny;j++)
    		{
    			ijk=(long)((k*ny+j)*nx+i);
    			V_out_onethird[ijk]=V_out[j];
    		}

        }

        free(V_out);
    	free(V_in);
    	for(j=0;j<ny;j++)
		{
			free(Aij[j]);
		}
		free(Aij);
		//  along y-direction over //




    	//  along x-direction //
    	Aij = (double **)malloc(sizeof(double)*nx);
    	for(i=0;i<nx;i++)
    	{
        	Aij[i] = (double *)malloc(sizeof(double)*3);
    	}
    	V_out = (double *)malloc(sizeof(double)*nx);
    	V_in = (double *)malloc(sizeof(double)*nx);


    	for(k=0;k<nz;k++)for(j=0;j<ny;j++)
        {

        	Aij[0][1]=-1.0;Aij[0][2]=1.0;
    		for(i=1;i<nx-1;i++)
    		{
    			ijk=(long)((k*ny+j)*nx+i);

    			Aij[i][0]=1.0;
    			Aij[i][1]=-(2.0*(1.0+dxdy+dxdz)+kappa_term[ijk]);
    			Aij[i][2]=1.0;
    		}
    		Aij[nx-1][0]=-1.0;Aij[nx-1][1]=1.0;


    		V_in[0]=0.0;
    		for(i=1;i<nx-1;i++)
    		{
    			ijk=(long)((k*ny+j)*nx+i);

    			ijk_j1=(long)((k*ny+j-1)*nx+i);
    			ijk_j2=(long)((k*ny+j+1)*nx+i);

    			ijk_k1=(long)(((k-1)*ny+j)*nx+i);
    			ijk_k2=(long)(((k+1)*ny+j)*nx+i);

    			if(j==0)
    			{
    				V_out_y1=V_out_onethird[ijk_j2];
    			}
    			else
    			{
    				V_out_y1=V_out_onethird[ijk_j1];
    			}

    			if(j==ny-1)
    			{
    				V_out_y2=V_out_onethird[ijk_j1];
    			}
    			else
    			{
    				V_out_y2=V_out_onethird[ijk_j2];
    			}

    			if(k==0)
    			{
    				V_out_z1=V_out_onethird[ijk_k2];
    			}
    			else
    			{
    				V_out_z1=V_out_onethird[ijk_k1];
    			}

    			if(k==nz-1)
    			{
    				V_out_z2=V_out_onethird[ijk_k1];
    			}
    			else
    			{
    				V_out_z2=V_out_onethird[ijk_k2];
    			}


    			V_in[i]=f_in[ijk]-dxdy*(V_out_y1+V_out_y2)-dxdz*(V_out_z1+V_out_z2);

    		}
    		V_in[nx-1]=0.0;

    		solve_eq_tridiag_1st(nx,V_in,V_out,Aij);



    		for(i=0;i<nx;i++)
    		{
    			ijk=(long)((k*ny+j)*nx+i);
    			V_out_twothirds[ijk]=V_out[i];
    		}

        }

        free(V_out);
    	free(V_in);
    	for(i=0;i<nx;i++)
		{
			free(Aij[i]);
		}
		free(Aij);
		//  along x-direction over //





		//  along z-direction //
		Aij = (double **)malloc(sizeof(double)*nz);
    	for(k=0;k<nz;k++)
    	{
        	Aij[k] = (double *)malloc(sizeof(double)*3);
    	}
    	V_out = (double *)malloc(sizeof(double)*nz);
    	V_in = (double *)malloc(sizeof(double)*nz);


    	for(j=0;j<ny;j++)for(i=0;i<nx;i++)
        {

        	Aij[0][1]=-1.0;Aij[0][2]=1.0;
    		for(k=1;k<nz-1;k++)
    		{
    			ijk=(long)((k*ny+j)*nx+i);

    			Aij[k][0]=dxdz;
    			Aij[k][1]=-(2.0*(1.0+dxdy+dxdz)+kappa_term[ijk]);
    			Aij[k][2]=dxdz;
    		}
    		Aij[nz-1][0]=-1.0;Aij[nz-1][1]=1.0;


    		V_in[0]=0.0;
    		for(k=1;k<nz-1;k++)
    		{
    			ijk=(long)((k*ny+j)*nx+i);

    			ijk_i1=(long)((k*ny+j)*nx+i-1);
    			ijk_i2=(long)((k*ny+j)*nx+i+1);

    			ijk_j1=(long)((k*ny+j-1)*nx+i);
    			ijk_j2=(long)((k*ny+j+1)*nx+i);

    			if(i==0)
    			{
    				V_out_x1=V_out_twothirds[ijk_i2];
    			}
    			else
    			{
    				V_out_x1=V_out_twothirds[ijk_i1];
    			}

    			if(i==nx-1)
    			{
    				V_out_x2=V_out_twothirds[ijk_i1];
    			}
    			else
    			{
    				V_out_x2=V_out_twothirds[ijk_i2];
    			}

    			if(j==0)
    			{
    				V_out_y1=V_out_twothirds[ijk_j2];
    			}
    			else
    			{
    				V_out_y1=V_out_twothirds[ijk_j1];
    			}

    			if(j==ny-1)
    			{
    				V_out_y2=V_out_twothirds[ijk_j1];
    			}
    			else
    			{
    				V_out_y2=V_out_twothirds[ijk_j2];
    			}


    			V_in[k]=f_in[ijk]-(V_out_x1+V_out_x2)-dxdy*(V_out_y1+V_out_y2);

    		}
    		V_in[nz-1]=0.0;

    		solve_eq_tridiag_1st(nz,V_in,V_out,Aij);


    		for(k=0;k<nz;k++)
    		{
    			ijk=(long)((k*ny+j)*nx+i);
    			V_out_one[ijk]=V_out[k];
    		}

        }

        free(V_out);
    	free(V_in);
    	for(k=0;k<nz;k++)
		{
			free(Aij[k]);
		}
		free(Aij);
		//  along z-direction over //



    	for(ijk=0;ijk<nxnynz;ijk++)
    	{
			f_out[ijk]=V_out_one[ijk];
    	}


    }




    	/*
    	///////// check //////
		FILE *fp=fopen("check_ADI.dat","w");
		for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)for(i=0;i<Nx;i++)
		{
			ijk=(long)((k*Ny+j)*Nx+i);
			fprintf(fp,"%d %d %d %10.4e\n",i,j,k,V_out_one[ijk]);
		}
		fclose(fp);exit(0);
		*/



	free(V_out_zero);
    free(V_out_onethird);
    free(V_out_twothirds);
    free(V_out_one);

}





/*
void getSelfenergy_1D()
{
	int i;
   	int iG,j,k;
   	double *G_A,*G_B,G_C,G_D;
   	//double G_diff_k_sum;
   	double wk,delk;

   	//double G_diff_k_sum_exact;


   	double *u_plus_old,*u_minus_old,*u_polym_old,*u_ctr_old;

   	u_plus_old=(double *)malloc(sizeof(double)*Nx);
	u_minus_old=(double *)malloc(sizeof(double)*Nx);
	u_polym_old=(double *)malloc(sizeof(double)*Nx);
	u_ctr_old=(double *)malloc(sizeof(double)*Nx);



	for(i=0;i<Nx;i++)
	{
		u_plus_old[i]=u_plus[i];
		u_minus_old[i]=u_minus[i];
		u_polym_old[i]=u_polym[i];
		u_ctr_old[i]=u_ctr[i];
	}


	if(SelfEnergy_type==1)
    {

        ////////////// point charge with WKB //////////////
       	////////////// point charge with WKB over //////////////


        	
        for(i=0;i<Nx;i++)
       	{
       		//kappa_sq[i]=(Z_plus_sq*rho_elec_plus[i]+Z_minus_sq*rho_elec_minus[i])/eps_prof[i];  // without polymer //
       		kappa_sq[i]=(Z_plus_sq*rho_elec_plus[i]+Z_minus_sq*rho_elec_minus[i]+Z_polym_sq*rho_elec_polym[i]+Z_ctr_sq*rho_elec_ctr[i])/eps_prof[i];
       		kappa[i]=sqrt(kappa_sq[i]);
       	}


        //////////////////////////// short term self energy ////////////////////////////
       	for(i=1;i<Nx;i++)
       	{
       		//printf("i=%d,c+=%10.3e,c-=%10.3e,eps=%10.3e,kappa=%10.3e\n",i,rho_elec_plus[i],rho_elec_minus[i],eps_prof[i],kappa[i]); exit(0);

	   		a_kap_Pi=a_plus*kappa[i]/Pi_sqrt;
    		i_Erf=(int)(a_kap_Pi/dx_Erf);

	    	u_plus_S[i]=1.0/a_plus;   // Born term //
	    	u_plus_S[i]-=kappa[i]*exp(a_kap_Pi*a_kap_Pi)*y_Erfc[i_Erf];  // correlation term //
	   		u_plus_S[i]*=Z_plus_sq/eps_r_prof[i]*28.47;



	   		a_kap_Pi=a_minus*kappa[i]/Pi_sqrt;
	   		i_Erf=(int)(a_kap_Pi/dx_Erf);

	   		u_minus_S[i]=1.0/a_minus;   // Born term //
    		u_minus_S[i]-=kappa[i]*exp(a_kap_Pi*a_kap_Pi)*y_Erfc[i_Erf];  // correlation term //
	    	u_minus_S[i]*=Z_minus_sq/eps_r_prof[i]*28.47;



	    	a_kap_Pi=a_polym*kappa[i]/Pi_sqrt;
	   		i_Erf=(int)(a_kap_Pi/dx_Erf);

	   		u_polym_S[i]=1.0/a_polym;   // Born term //
    		u_polym_S[i]-=kappa[i]*exp(a_kap_Pi*a_kap_Pi)*y_Erfc[i_Erf];  // correlation term //
	    	u_polym_S[i]*=Z_polym_sq/eps_r_prof[i]*28.47;


	    	a_kap_Pi=a_ctr*kappa[i]/Pi_sqrt;
	   		i_Erf=(int)(a_kap_Pi/dx_Erf);

	   		u_ctr_S[i]=1.0/a_ctr;   // Born term //
    		u_ctr_S[i]-=kappa[i]*exp(a_kap_Pi*a_kap_Pi)*y_Erfc[i_Erf];  // correlation term //
	    	u_ctr_S[i]*=Z_ctr_sq/eps_r_prof[i]*28.47;

        }

       	u_plus_S[0]=u_plus_S[1];
       	u_minus_S[0]=u_minus_S[1];
       	u_polym_S[0]=u_polym_S[1];
       	u_ctr_S[0]=u_ctr_S[1];
       	///////////////////////// short term self energy over //////////////////////////



        if(SelfEnergy_long==1)
        {

        	//////////////////////////// long term selfenergy (Green's function) ////////////////////////////
        	for(i=1;i<Nx-1;i++) // cut off two ends //
        	{
        		
        		G_diff_k_sum=0.0;


        		if(i>0)
        		//if(i==Nx-2)
        		{
        			//////////////////// G(k,z,z') ////////////////
        			G_A=(double *)malloc(sizeof(double)*Nx);
   					G_B=(double *)malloc(sizeof(double)*Nx);

        			for(k=0;k<G_Nk;k++)
        			//for(k=40;k<41;k++)
        			{

        				gk=G_k[k];
        				gk_sq=gk*gk;

        				for(iG=0;iG<Nx;iG++)
        				{
        					G_A[iG]=-2.0-dx_sq*(kappa_sq[iG]+gk_sq);
        					G_B[iG]=-gk*dx/eps_prof[iG];  // -dx_sq/dx/eps_prof[i];
        				}

        				G_C=-(1.0+gk*dx*eps_ratio_WS);

        				wk=sqrt(kappa_sq[Nx-1]+gk_sq);
        				delk=(eps_r_S*wk-eps_r_W*gk)/(eps_r_S*wk+eps_r_W*gk);  //printf("gk=%10.3e,wk=%10.3e,delk=%10.3e\n",gk,wk,delk);
        				//G_D=0.0; //gk*0.5/wk/eps_S*(exp(wk*(rx[i]-rx[Nx-1]))+delk*exp(-wk*(rx[Nx-1]+rx[i])));
        				G_D=-(1.0+wk*dx);

        				//printf("gk=%10.3e,G_D=%10.4e\n",gk,G_D);

        				solve_Green(Nx,G_A,G_B,G_C,G_D,i);

        				G_diff_k[k]=G_out; //*G_k[k];

        				//G_diff_k_exact[k]=gk*0.5/wk/eps_S*(1.0+delk*exp(-2.0*wk*rx[i]));  // check //
        			}
        			free(G_A);
					free(G_B);
        			////////////////////////////////////////////////
        			//exit(0);




        			//////////////////// G0(k,z,z') ////////////////
        			G_A=(double *)malloc(sizeof(double)*Nx);
   					G_B=(double *)malloc(sizeof(double)*Nx);

        			for(k=0;k<G_Nk;k++)
        			{

        				gk=G_k[k];
        				gk_sq=gk*gk;
	
        				for(iG=0;iG<Nx;iG++)
        				{
        					G_A[iG]=-2.0-dx_sq*(kappa_sq[i]+gk_sq);  // with local kappa //
        					G_B[iG]=-gk*dx/eps_prof[iG];
        				}


        				wk=sqrt(kappa_sq[0]+gk_sq);
        				G_C=-1.0-wk*dx;

        				wk=sqrt(kappa_sq[Nx-1]+gk_sq);
        				G_D=-1.0-wk*dx;

        				solve_Green(Nx,G_A,G_B,G_C,G_D,i);

        				G_diff_k[k]-=G_out;


        			}
        			free(G_A);
					free(G_B);
        			////////////////////////////////////////////////



        			Simpson_integral_diff_h(G_Nk,G_dk,G_diff_k);  //printf("G_diff_k_sum=%10.3e\n",G_diff_k_sum); exit(0);

        			u_plus_L[i]=(0.25*Z_plus_sq/Pi)*G_diff_k_sum;
        			u_minus_L[i]=(0.25*Z_minus_sq/Pi)*G_diff_k_sum;
        			u_polym_L[i]=(0.25*Z_polym_sq/Pi)*G_diff_k_sum;
        			u_ctr_L[i]=(0.25*Z_ctr_sq/Pi)*G_diff_k_sum;


        		}

        	}

        	u_plus_L[0]=u_plus_L[1];
        	u_minus_L[0]=u_minus_L[1];
        	u_polym_L[0]=u_polym_L[1];
        	u_ctr_L[0]=u_ctr_L[1];

        	u_plus_L[Nx-1]=u_plus_L[Nx-2];
        	u_minus_L[Nx-1]=u_minus_L[Nx-2];
        	u_polym_L[Nx-1]=u_polym_L[Nx-2];
        	u_ctr_L[Nx-1]=u_ctr_L[Nx-2];
        	///////////////////////// long term selfenergy (Green's function) over //////////////////////////
			
		}
		else
		{
			for(i=0;i<Nx;i++) // cut off two ends //
        	{
        		u_plus_L[i]=0.0;
        		u_minus_L[i]=0.0;
        		u_polym_L[i]=0.0;
        		u_ctr_L[i]=0.0;
        	}
		}



        for(i=0;i<Nx;i++)
       	{
       		u_plus[i]=u_plus_S[i]+u_plus_L[i];
       		u_minus[i]=u_minus_S[i]+u_minus_L[i];
       		u_polym[i]=u_polym_S[i]+u_polym_L[i];
       		u_ctr[i]=u_ctr_S[i]+u_ctr_L[i];
	   	}


    }
    else if(SelfEnergy_type==0)
    {

       	for(i=0;i<Nx;i++)
       	{
       		u_plus[i]=0.0;
       		u_minus[i]=0.0;
       		u_polym[i]=0.0;
       		u_ctr[i]=0.0;
       	}

    }



    for(i=0;i<Nx;i++)
	{
		u_plus[i]=wopt_u*u_plus[i]+(1.0-wopt_u)*u_plus_old[i];
		u_minus[i]=wopt_u*u_minus[i]+(1.0-wopt_u)*u_minus_old[i];
		u_polym[i]=wopt_u*u_polym[i]+(1.0-wopt_u)*u_polym_old[i];
		u_ctr[i]=wopt_u*u_ctr[i]+(1.0-wopt_u)*u_ctr_old[i];
	}


    free(u_plus_old);
    free(u_minus_old);
    free(u_polym_old);
    free(u_ctr_old);


}
*/


void PB_err_check()
{
	int i;
	double Laplace_Pot;


	err_max_Laplace_Pot=0.0;

	for(i=1;i<Nx-1;i++)
	{
		Laplace_Pot=-eps_prof[i]*(pot_elec[i-1]-2.0*pot_elec[i]+pot_elec[i+1])/dx_sq;

		//err_Laplace_Pot[i]=(Laplace_Pot-rho_elec[i])*(Laplace_Pot-rho_elec[i]);

		if(Laplace_Pot>rho_elec[i])
		{
			err_Laplace_Pot[i]=Laplace_Pot-rho_elec[i];
		}
		else
		{
			err_Laplace_Pot[i]=-(Laplace_Pot-rho_elec[i]);
		}

		if(err_Laplace_Pot[i]>err_max_Laplace_Pot)err_max_Laplace_Pot=err_Laplace_Pot[i];
	}

	//err_max_Laplace_Pot=sqrt(err_max_Laplace_Pot);


}
