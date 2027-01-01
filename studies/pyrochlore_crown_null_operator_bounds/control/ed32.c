// symmetric-sector Lanczos for 32-site S=1/2 Heisenberg, trivial lattice irrep, spin-flip parity arg
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>
typedef uint32_t u32; typedef uint64_t u64;
static int nb,ng,B[200][2]; static u32 (*T)[4][256];
static inline u32 ap(int g,u32 x){return T[g][0][x&255]|T[g][1][(x>>8)&255]|T[g][2][(x>>16)&255]|T[g][3][x>>24];}
static int fl;
static inline int isrep(u32 x,int*st){int s=0;for(int g=0;g<ng;g++){u32 y=ap(g,x);if(y<x||(~y)<x)return 0;if(y==x)s++;if((~y)==x)s+=fl;}*st=s;return s>0;}
static inline u32 rep(u32 x,int*sg){u32 m=x;int s=1;for(int g=0;g<ng;g++){u32 y=ap(g,x);if(y<m){m=y;s=1;}y=~y;if(y<m){m=y;s=fl;}}*sg=s;return m;}
int main(int c,char**v){fl=atoi(v[2]);FILE*f=fopen(v[1],"r");if(fscanf(f,"%d %d",&nb,&ng)!=2)return 1;for(int i=0;i<nb;i++)if(fscanf(f,"%d %d",B[i],B[i]+1)!=2)return 1;
 T=calloc(ng,sizeof*T);for(int g=0;g<ng;g++)for(int i=0;i<32;i++){int p;if(fscanf(f,"%d",&p)!=1)return 1;for(int b=0;b<256;b++)if(b>>(i&7)&1)T[g][i>>3][b]|=1u<<p;}
 // enumerate
 int P=4096;u32**L=calloc(P,sizeof*L);double**W=calloc(P,sizeof*W);size_t*n=calloc(P,8);
 #pragma omp parallel for schedule(dynamic,1)
 for(int p=0;p<P/2;p++){size_t cap=1024;L[p]=malloc(cap*4);W[p]=malloc(cap*8);int hp=__builtin_popcount(p);for(u32 l=0;l<(1u<<20);l++){if(hp+__builtin_popcount(l)!=16)continue;u32 x=((u32)p<<20)|l;int s;if(isrep(x,&s)){if(n[p]==cap){cap*=2;L[p]=realloc(L[p],cap*4);W[p]=realloc(W[p],cap*8);}L[p][n[p]]=x;W[p][n[p]++]=s;}}}
 size_t N=0;for(int p=0;p<P;p++)N+=n[p];u32*R=malloc(N*4);double*S=malloc(N*8);size_t k=0,st[4097];for(int p=0;p<P;p++){st[p]=k;if(n[p]){memcpy(R+k,L[p],n[p]*4);memcpy(S+k,W[p],n[p]*8);}k+=n[p];}st[P]=k;
 printf("sector flip=%d dim %zu\n",fl,N);fflush(stdout);
 // matrix: normalized states; H=sum (P/2-1/4)
 u32*J=malloc((size_t)N*nb*4);float*A=malloc((size_t)N*nb*4);
 #pragma omp parallel for schedule(dynamic,256)
 for(size_t i=0;i<N;i++)for(int b=0;b<nb;b++){u32 x=R[i];u32 d=((x>>B[b][0])^(x>>B[b][1]))&1;u32 y=x^(d<<B[b][0])^(d<<B[b][1]);int s;u32 r=d?rep(y,&s):(s=1,x);size_t lo=st[r>>20],hi=st[(r>>20)+1],q=hi;while(lo<hi){size_t m=(lo+hi)/2;if(R[m]<r)lo=m+1;else hi=m;}q=lo;if(q<N&&R[q]==r){J[i*nb+b]=q;A[i*nb+b]=.5*s*sqrt(S[q]/S[i]);}else{J[i*nb+b]=0;A[i*nb+b]=0;}}
 double*a=malloc(N*8),*b0=calloc(N,8),*w=malloc(N*8);srand(1);double nr=0;for(size_t i=0;i<N;i++){a[i]=rand()/(double)RAND_MAX-.5;nr+=a[i]*a[i];}for(size_t i=0;i<N;i++)a[i]/=sqrt(nr);
 double al[400],be[400],be0=0,last=0;for(int it=0;it<300;it++){double x=0;
  #pragma omp parallel for reduction(+:x)
  for(size_t i=0;i<N;i++){double s=-.25*nb*a[i];for(int b=0;b<nb;b++)s+=A[i*nb+b]*a[J[i*nb+b]];s-=be0*b0[i];w[i]=s;x+=s*a[i];}
  al[it]=x;double y=0;
  #pragma omp parallel for reduction(+:y)
  for(size_t i=0;i<N;i++){w[i]-=x*a[i];y+=w[i]*w[i];}
  be0=sqrt(y);be[it]=be0;for(size_t i=0;i<N;i++)w[i]/=be0;double*t=b0;b0=a;a=w;w=t;
  if(it%10==9){double lo=-100,hi=100;for(int q=0;q<80;q++){double m=(lo+hi)/2,d=1;int neg=0;for(int z=0;z<=it;z++){d=al[z]-m-(z?be[z-1]*be[z-1]/d:0);if(d<0)neg++;}if(neg)hi=m;else lo=m;}if(fabs(lo-last)<1e-10){printf("iter %d E0 %.10f per site %.10f\n",it+1,lo,lo/32);break;}last=lo;}}
 return 0;}
