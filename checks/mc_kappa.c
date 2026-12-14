/*
 * Monte Carlo estimate of kappa = E|det(X1-C, X2-C, X3-C)| (= E vol conv(C,X1,X2,X3) / vol T)
 * and of kappa_a (one point uniform on a facet not containing C), for the check of Proposition 9.
 *
 * Build:  gcc -O3 -march=native -o mc_kappa mc_kappa.c -lm
 * Usage:  ./mc_kappa N          (number of samples, e.g. 300000000)
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
static uint64_t s[2]={0x9E3779B97F4A7C15ULL,0xD1B54A32D192ED03ULL};
static inline uint64_t nx(void){uint64_t s0=s[0],s1=s[1],r=s0+s1;s1^=s0;s[0]=((s0<<55)|(s0>>9))^s1^(s1<<14);s[1]=(s1<<36)|(s1>>28);return r;}
static inline double U(void){return (nx()>>11)*0x1.0p-53;}
/* uniform in standard simplex T */
static inline void inT(double*p){double e[4],S=0;for(int i=0;i<4;i++){e[i]=-log(U());S+=e[i];}p[0]=e[0]/S;p[1]=e[1]/S;p[2]=e[2]/S;}
/* uniform on facet x+y+z=1 */
static inline void onF0(double*p){double e[3],S=0;for(int i=0;i<3;i++){e[i]=-log(U());S+=e[i];}p[0]=e[0]/S;p[1]=e[1]/S;p[2]=e[2]/S;}
/* uniform on facet x=0 */
static inline void onF1(double*p){double e[3],S=0;for(int i=0;i<3;i++){e[i]=-log(U());S+=e[i];}p[0]=0;p[1]=e[0]/S;p[2]=e[1]/S;}
static const double C[3]={1./3,1./3,0};
static inline double D(double*a,double*b,double*c){
 double u[3],v[3],w[3];for(int i=0;i<3;i++){u[i]=a[i]-C[i];v[i]=b[i]-C[i];w[i]=c[i]-C[i];}
 return fabs(u[0]*(v[1]*w[2]-v[2]*w[1])-u[1]*(v[0]*w[2]-v[2]*w[0])+u[2]*(v[0]*w[1]-v[1]*w[0]));}
int main(int argc,char**argv){
 if(argc<2){fprintf(stderr,"usage: %s N\n",argv[0]);return 1;}
 long N=atol(argv[1]); double k=0,k2=0,a0=0,a02=0,a1=0,a12=0; double p[3],q[3],r[3];
 for(long n=0;n<N;n++){
  inT(p);inT(q);inT(r); double d=D(p,q,r); k+=d;k2+=d*d;
  onF0(p); d=D(p,q,r); a0+=d;a02+=d*d;
  onF1(p); d=D(p,q,r); a1+=d;a12+=d*d;}
 #define P(n,m,m2) printf("%s = %.7f +- %.7f\n",n,m/N,sqrt((m2/N-(m/N)*(m/N))/N));
 P("kappa        ",k,k2) P("kappa_a (F0) ",a0,a02) P("kappa_a (x=0)",a1,a12)
 printf("3/4*kappa_a(F0) = %.7f\n",0.75*a0/N);
 return 0;}
