/*
 * Monte Carlo check of Theorem 2: expected numbers of facets of conv(C, X1, ..., X4),
 * all facets (E f_2), facets containing C (F^x) and facets not containing C (F^o).
 *
 * Build:  gcc -O3 -march=native -o mc_facets mc_facets.c -lm
 * Usage:  ./mc_facets N
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
static uint64_t s[2]={0xA5A5A5A5DEADBEEFULL,0x0123456789ABCDEFULL};
static inline uint64_t nx(void){uint64_t s0=s[0],s1=s[1],r=s0+s1;s1^=s0;s[0]=((s0<<55)|(s0>>9))^s1^(s1<<14);s[1]=(s1<<36)|(s1>>28);return r;}
static inline double U(void){return ((nx()>>11)+0.5)*0x1.0p-53;}
static inline void inT(double*p){double e[4],S=0;for(int i=0;i<4;i++){e[i]=-log(U());S+=e[i];}for(int i=0;i<3;i++)p[i]=e[i]/S;}
static inline double det(const double*a,const double*b,const double*c,const double*o){double u[3],v[3],w[3];for(int i=0;i<3;i++){u[i]=a[i]-o[i];v[i]=b[i]-o[i];w[i]=c[i]-o[i];}
 return u[0]*(v[1]*w[2]-v[2]*w[1])-u[1]*(v[0]*w[2]-v[2]*w[0])+u[2]*(v[0]*w[1]-v[1]*w[0]);}
int main(int argc,char**argv){if(argc<2){fprintf(stderr,"usage: %s N\n",argv[0]);return 1;}long N=atol(argv[1]);double P[5][3]={{1./3,1./3,0}};double sf=0,sf2=0,sx=0,sx2=0;
 for(long n=0;n<N;n++){for(int i=1;i<5;i++)inT(P[i]);
  int F=0,Fx=0;
  for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)for(int k=j+1;k<5;k++){int sg=0,ok=1;
    for(int m=0;m<5;m++){if(m==i||m==j||m==k)continue;double d=det(P[i],P[j],P[k],P[m]);int ss=d>0?1:-1;if(!sg)sg=ss;else if(ss!=sg)ok=0;}
    if(ok){F++;if(i==0)Fx++;}}
  sf+=F;sf2+=F*F;sx+=Fx;sx2+=Fx*Fx;}
 printf("E F5 = %.6f +- %.6f\nE Fx = %.6f +- %.6f\nE Fo = %.6f\n",sf/N,sqrt((sf2/N-sf*sf/N/N)/N),sx/N,sqrt((sx2/N-sx*sx/N/N)/N),(sf-sx)/N);}
