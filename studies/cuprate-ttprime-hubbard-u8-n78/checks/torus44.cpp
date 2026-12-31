// Lanczos for the 4x4 torus, sector (7,7), t-t'-U Hubbard model: H = -sum_nn - t' sum_diag + U sum n n.  argv: t' U iterations threads
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <omp.h>
using namespace std;typedef vector<float> V;
int main(int c,char**v){double tp=atof(v[1]),U=atof(v[2]);int it=atoi(v[3]);omp_set_num_threads(atoi(v[4]));
 vector<int> st,ix(1<<16,-1);for(int m=0;m<1<<16;m++)if(__builtin_popcount(m)==7){ix[m]=st.size();st.push_back(m);}long n=st.size();
 vector<vector<pair<int,float>>> h(n);for(long a=0;a<n;a++)for(int j=0;j<16;j++)if(st[a]>>j&1)for(int d=0;d<8;d++){static const int D[8][2]={{1,0},{-1,0},{0,1},{0,-1},{1,1},{-1,-1},{1,-1},{-1,1}};
   int i=(j%4+D[d][0]+4)%4+4*((j/4+D[d][1]+4)%4);if(st[a]>>i&1)continue;int m=st[a]^1<<j;int s=__builtin_popcount(m&((1<<j)-1))+__builtin_popcount(m&((1<<i)-1));h[a].push_back({ix[m|1<<i],(float)((d<4?-1.:-tp)*(s&1?-1:1))});}
 V x(n*n),y(n*n);
 #pragma omp parallel for
 for(long a=0;a<n;a++){unsigned long r=a*7919+13;for(long b=0;b<n;b++){r=r*6364136223846793005UL+1442695040888963407UL;x[a*n+b]=(float)((r>>40)/16777216.)-.5f;}}
 auto dot=[&](V&p,V&q){double s=0;
  #pragma omp parallel for reduction(+:s)
  for(long a=0;a<n;a++){double t=0;for(long b=0;b<n;b++)t+=(double)p[a*n+b]*q[a*n+b];s+=t;}return s;};
 double nn=sqrt(dot(x,x));for(auto&z:x)z/=nn;vector<double> al,be;double e=0,o=1e9;
 for(int k=0;k<it;k++){ // y = H x - beta y(old)
  double bt=k?be.back():0;
  #pragma omp parallel for schedule(static)
  for(long a=0;a<n;a++){float*Y=&y[a*n];const float*X=&x[a*n];for(long b=0;b<n;b++){float s=(float)(U*__builtin_popcount(st[a]&st[b]))*X[b]-(float)bt*Y[b];for(auto&z:h[b])s+=z.second*X[z.first];Y[b]=s;}
   for(auto&z:h[a]){const float*Q=&x[z.first*n];float w=z.second;for(long b=0;b<n;b++)Y[b]+=w*Q[b];}}
  double a=dot(x,y);al.push_back(a);
  #pragma omp parallel for
  for(long q=0;q<n*n;q++)y[q]-=(float)a*x[q];
  double b=sqrt(dot(y,y));be.push_back(b);
  // lowest eigenvalue of the tridiagonal matrix by bisection
  double lo=-100,hi=100;for(int r=0;r<60;r++){double m=(lo+hi)/2,d=1;int neg=0;for(size_t i=0;i<al.size();i++){d=al[i]-m-(i?be[i-1]*be[i-1]/d:0);if(d==0)d=1e-300;neg+=d<0;}(neg?hi:lo)=m;}
  e=lo;if(k>10&&fabs(e-o)<2e-5){printf("t'=%+.2f U=%g  4x4 torus N=14: E=%.4f E/16=%.5f  (%d iterations)\n",tp,U,e,e/16,k+1);return 0;}o=e;
  #pragma omp parallel for
  for(long q=0;q<n*n;q++){float t=x[q];x[q]=y[q]/(float)b;y[q]=t;}}
 printf("t'=%+.2f U=%g not converged E=%.4f E/16=%.5f\n",tp,U,e,e/16);}
