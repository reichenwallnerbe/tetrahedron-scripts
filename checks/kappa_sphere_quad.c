/*
 * Independent check of Theorem 1: quadrature of the integral formula of Section 3 directly on the sphere.
 *
 *   kappa = (2 pi / V^3) E_u[ H(u) M(u) ],  u uniform on S^2,
 *   H(u) = int_T |<u, x - C>| dx,  M(u) = iint_{(T cap L)^2} det_L^2  (L = plane through C normal to u),
 *
 * evaluated in spherical coordinates (pole = normal of the facet containing C) with double-exponential
 * (tanh-sinh) quadrature in quad precision, on the cells of the arrangement of the great circles
 * {u : <u, v_i - C> = 0}. Uses neither the chart nor the cell decomposition of the paper.
 *
 * Build:  gcc -O2 -o kappa_sphere_quad kappa_sphere_quad.c -lquadmath -lm
 * Usage:  ./kappa_sphere_quad h        (step size of the tanh-sinh rule, e.g. 0.05, 0.025, 0.0125)
 * Expected: 0.0157715406631541169360071332672725...
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <quadmath.h>
typedef __float128 R;
#undef M_PI
#define M_PI M_PIq
static R Vt[4][3]={{0,0,0},{1,0,0},{0,1,0},{0,0,1}};
static R Cc[3]={1.0Q/3,1.0Q/3,0};
static R Rm[3][3]; /* rotation: global = Rm * local */
static R det3(const R*a,const R*b,const R*c){return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0]);}
static R tetvol(const R*a,const R*b,const R*c,const R*d){R u[3],v[3],w[3];for(int i=0;i<3;i++){u[i]=b[i]-a[i];v[i]=c[i]-a[i];w[i]=d[i]-a[i];}return fabsq(det3(u,v,w))/6;}
static void cut(const R*a,R sa,const R*b,R sb,R*p){R t=sa/(sa-sb);for(int i=0;i<3;i++)p[i]=a[i]+t*(b[i]-a[i]);}
static void trimom(const R*a,const R*b,const R*c,R J[3][3]){
  R y[3][3],u[3],v[3],cr[3],S[3];
  for(int i=0;i<3;i++){y[0][i]=a[i]-Cc[i];y[1][i]=b[i]-Cc[i];y[2][i]=c[i]-Cc[i];u[i]=b[i]-a[i];v[i]=c[i]-a[i];S[i]=y[0][i]+y[1][i]+y[2][i];}
  cr[0]=u[1]*v[2]-u[2]*v[1];cr[1]=u[2]*v[0]-u[0]*v[2];cr[2]=u[0]*v[1]-u[1]*v[0];
  R A=sqrtq(cr[0]*cr[0]+cr[1]*cr[1]+cr[2]*cr[2])/2;
  for(int i=0;i<3;i++)for(int j=0;j<3;j++){R s=S[i]*S[j];for(int k=0;k<3;k++)s+=y[k][i]*y[k][j];J[i][j]+=A/12*s;}}
static R g(const R*u){
  R s[4];int neg[4],pos[4],nn=0,np=0;
  for(int i=0;i<4;i++){s[i]=0;for(int k=0;k<3;k++)s[i]+=u[k]*(Vt[i][k]-Cc[k]); if(s[i]<0)neg[nn++]=i;else pos[np++]=i;}
  R V=1.0Q/6, mean=(s[0]+s[1]+s[2]+s[3])/4, Is=V*mean;
  /* integral of (-s)_+ over T, and the cut polygon's moment tensor */
  R In=0, J[3][3]={{0}}; int flip=0; int *A=neg,*B=pos; int na=nn;
  if(nn==0||nn==4) return 0;
  if(nn==3){flip=1;A=pos;B=neg;na=1;}
  if(na==1){int a=A[0]; R p[3][3]; for(int j=0;j<3;j++)cut(Vt[a],s[a],Vt[B[j]],s[B[j]],p[j]);
    R vol=tetvol(Vt[a],p[0],p[1],p[2]); R val=vol*s[a]/4; /* integral of s over the small tet */
    if(!flip) In=-val; else In= -Is + val; /* if flipped: int(-s)_+ = int(-s) - int_{small,pos}(-s) */
    trimom(p[0],p[1],p[2],J);}
  else { int a=neg[0],b=neg[1],c=pos[0],d=pos[1]; R pac[3],pad[3],pbc[3],pbd[3];
    cut(Vt[a],s[a],Vt[c],s[c],pac);cut(Vt[a],s[a],Vt[d],s[d],pad);cut(Vt[b],s[b],Vt[c],s[c],pbc);cut(Vt[b],s[b],Vt[d],s[d],pbd);
    R v1=tetvol(Vt[a],pac,pad,Vt[b]), v2=tetvol(pac,pad,Vt[b],pbc), v3=tetvol(pad,Vt[b],pbc,pbd);
    R val=v1*(s[a]+s[b])/4 + v2*(s[b])/4 + v3*(s[b])/4; In=-val;
    trimom(pac,pad,pbd,J);trimom(pac,pbd,pbc,J);}
  R H=Is+2*In;
  R tr=J[0][0]+J[1][1]+J[2][2], tr2=0; for(int i=0;i<3;i++)for(int j=0;j<3;j++)tr2+=J[i][j]*J[j][i];
  R M=(tr*tr-tr2); /* = 2*e2(J) */
  return H*M;}
/* Gauss-Legendre */
static int NG; static R xg[200],wg[200];
static void gl(int n){NG=n;for(int i=0;i<n;i++){R x=cosq(M_PI*(i+0.75Q)/(n+0.5Q));for(int it=0;it<100;it++){R p0=1,p1=x;for(int k=2;k<=n;k++){R p2=((2*k-1)*x*p1-(k-1)*p0)/k;p0=p1;p1=p2;}R dp=n*(x*p1-p0)/(x*x-1);R dx=p1/dp;x-=dx;if(fabsq(dx)<1e-19Q)break;}
  R p0=1,p1=x;for(int k=2;k<=n;k++){R p2=((2*k-1)*x*p1-(k-1)*p0)/k;p0=p1;p1=p2;}R dp=n*(x*p1-p0)/(x*x-1);xg[i]=x;wg[i]=2/((1-x*x)*dp*dp);}}
static int NT; static R xt[20000],wt[20000];
static void tsinit(R h){NT=0; for(int k=-9000;k<=9000;k++){R t=k*h; R u=M_PI/2*sinhq(t); R x=tanhq(u); R w=h*M_PI/2*coshq(t)/(coshq(u)*coshq(u)); if(w<1e-40Q) continue; if(1-fabsq(x)<=0) continue; xt[NT]=x; wt[NT]=w; NT++;}}
static R wl[4][3];
static int cmp(const void*a,const void*b){R x=*(R*)a,y=*(R*)b;return x<y?-1:x>y;}
static R inner(R ph){
  R br[8];int nb=0;br[nb++]=0;br[nb++]=M_PI;
  for(int i=0;i<4;i++){R den=wl[i][0]*cosq(ph)+wl[i][1]*sinq(ph); R th=atan2q(-wl[i][2],den); if(th<0)th+=M_PI; if(fabsq(wl[i][2])>1e-15Q && th>0&&th<M_PI)br[nb++]=th;}
  qsort(br,nb,sizeof(R),cmp); R tot=0;
  for(int k=0;k+1<nb;k++){R a=br[k],b=br[k+1],h=(b-a)/2,m=(a+b)/2; if(h<=0)continue;
    for(int q=0;q<NT;q++){R th=m+h*xt[q]; R ul[3]={sinq(th)*cosq(ph),sinq(th)*sinq(ph),cosq(th)},u[3];
      for(int i=0;i<3;i++)u[i]=Rm[i][0]*ul[0]+Rm[i][1]*ul[1]+Rm[i][2]*ul[2];
      tot+=h*wt[q]*g(u)*sinq(th);}}
  return tot;}
int main(int argc,char**argv){
  if(argc<2){fprintf(stderr,"usage: %s h\n",argv[0]);return 1;}
  R hh=strtoflt128(argv[1],NULL); tsinit(hh); int n=NT;
  /* fixed generic rotation */
  R al=0,be=0,ga=0; R ca=cosq(al),sa=sinq(al),cb=cosq(be),sb=sinq(be),cg=cosq(ga),sg=sinq(ga);
  R Rz1[3][3]={{ca,-sa,0},{sa,ca,0},{0,0,1}},Ry[3][3]={{cb,0,sb},{0,1,0},{-sb,0,cb}},Rz2[3][3]={{cg,-sg,0},{sg,cg,0},{0,0,1}},T1[3][3];
  for(int i=0;i<3;i++)for(int j=0;j<3;j++){T1[i][j]=0;for(int k=0;k<3;k++)T1[i][j]+=Rz1[i][k]*Ry[k][j];}
  for(int i=0;i<3;i++)for(int j=0;j<3;j++){Rm[i][j]=0;for(int k=0;k<3;k++)Rm[i][j]+=T1[i][k]*Rz2[k][j];}
  for(int i=0;i<4;i++)for(int j=0;j<3;j++){wl[i][j]=0;for(int k=0;k<3;k++)wl[i][j]+=Rm[k][j]*(Vt[i][k]-Cc[k]);}
  R br[40];int nb=0;br[nb++]=0;br[nb++]=2*M_PI;
  for(int i=0;i<4;i++)for(int j=i+1;j<4;j++){R c[3]={wl[i][1]*wl[j][2]-wl[i][2]*wl[j][1],wl[i][2]*wl[j][0]-wl[i][0]*wl[j][2],wl[i][0]*wl[j][1]-wl[i][1]*wl[j][0]};
    if(fabsq(c[0])+fabsq(c[1])<1e-15Q) continue;
    for(int sgn=-1;sgn<=1;sgn+=2){R ph=atan2q(sgn*c[1],sgn*c[0]);if(ph<0)ph+=2*M_PI;br[nb++]=ph;}}
  for(int i=0;i<4;i++) if(fabsq(wl[i][2])<1e-15Q){ for(int sgn=-1;sgn<=1;sgn+=2){R ph=atan2q(sgn*wl[i][0],-sgn*wl[i][1]); if(ph<0)ph+=2*M_PI; br[nb++]=ph;} }
  qsort(br,nb,sizeof(R),cmp); R tot=0;
  for(int k=0;k+1<nb;k++){R a=br[k],b=br[k+1],h=(b-a)/2,m=(a+b)/2;if(h<1e-15Q)continue;for(int q=0;q<NT;q++)tot+=h*wt[q]*inner(m+h*xt[q]);}
  R V=1.0Q/6; R kappa=2*M_PI/(V*V*V)*tot/(4*M_PI);
  {char b[80]; quadmath_snprintf(b,80,"%.34Qf",kappa); printf("n=%d kappa=%s\n",n,b);} return 0;}
