/*
 * Monte Carlo checks of Corollary 10 and Theorem 2:
 *   kappa_a   (one point uniform on the facet x+y+z=1, two uniform in T),
 *   kappa_bd  (three points uniform on the union of the three facets not containing C),
 *   E f_0     (number of vertices of conv(C, X1, ..., X4)).
 *
 * Build:  gcc -O3 -march=native -o mc_boundary_and_vertices mc_boundary_and_vertices.c -lm
 * Usage:  ./mc_boundary_and_vertices N
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
static uint64_t s[2]={0x123456789ABCDEFULL,0xFEDCBA9876543210ULL};
static inline uint64_t nx(void){uint64_t s0=s[0],s1=s[1],r=s0+s1;s1^=s0;s[0]=((s0<<55)|(s0>>9))^s1^(s1<<14);s[1]=(s1<<36)|(s1>>28);return r;}
static inline double U(void){return ((nx()>>11)+0.5)*0x1.0p-53;}
static inline void inT(double*p){double e[4],S=0;for(int i=0;i<4;i++){e[i]=-log(U());S+=e[i];}for(int i=0;i<3;i++)p[i]=e[i]/S;}
static inline void onSide(double*p){ /* uniform on union of the 3 side facets (equal area weights h_j|F_j| equal -> choose by h-weight) */
  double e[3],S=0;for(int i=0;i<3;i++){e[i]=-log(U());S+=e[i];} for(int i=0;i<3;i++)e[i]/=S;
  int f=(int)(U()*3); if(f==0){p[0]=e[0];p[1]=e[1];p[2]=e[2];} else if(f==1){p[0]=0;p[1]=e[0];p[2]=e[1];} else {p[0]=e[0];p[1]=0;p[2]=e[1];}}
static const double C[3]={1./3,1./3,0};
static inline double det(const double*a,const double*b,const double*c,const double*o){double u[3],v[3],w[3];for(int i=0;i<3;i++){u[i]=a[i]-o[i];v[i]=b[i]-o[i];w[i]=c[i]-o[i];}
 return u[0]*(v[1]*w[2]-v[2]*w[1])-u[1]*(v[0]*w[2]-v[2]*w[0])+u[2]*(v[0]*w[1]-v[1]*w[0]);}
static int inside(const double*x,const double*a,const double*b,const double*c,const double*d){
  double D=det(b,c,d,a); double l1=det(x,c,d,a)/D,l2=det(b,x,d,a)/D,l3=det(b,c,x,a)/D; return l1>0&&l2>0&&l3>0&&l1+l2+l3<1;}
int main(int argc,char**argv){if(argc<2){fprintf(stderr,"usage: %s N\n",argv[0]);return 1;}long N=atol(argv[1]);double sa=0,sa2=0,sd=0,sd2=0,sv=0,sv2=0;double p[3],q[3],r[3],w[3];
 for(long n=0;n<N;n++){
  /* kappa_a: one point on side facet x+y+z=1 */
  double e[3],S=0;for(int i=0;i<3;i++){e[i]=-log(U());S+=e[i];} for(int i=0;i<3;i++)p[i]=e[i]/S;
  inT(q);inT(r); double d=fabs(det(p,q,r,C)); sa+=d;sa2+=d*d;
  /* kappa_boundary: three points on side facets */
  onSide(p);onSide(q);onSide(r); d=fabs(det(p,q,r,C)); sd+=d;sd2+=d*d;
  /* number of vertices of conv(C,X1..X4) */
  double X[4][3]; for(int i=0;i<4;i++)inT(X[i]);
  int nv=1; for(int i=0;i<4;i++){int o[3],k=0;for(int j=0;j<4;j++)if(j!=i)o[k++]=j; nv+=!inside(X[i],C,X[o[0]],X[o[1]],X[o[2]]);}
  sv+=nv; sv2+=nv*nv;}
 #define P(nm,m,m2) printf("%s = %.7f +- %.7f\n",nm,m/N,sqrt((m2/N-(m/N)*(m/N))/N));
 P("kappa_a",sa,sa2) P("kappa_bd",sd,sd2) P("E #vertices",sv,sv2) return 0;}
