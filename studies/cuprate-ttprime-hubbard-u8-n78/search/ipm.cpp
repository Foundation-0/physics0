// HKM predictor-corrector interior point: min c.z  s.t. G_b + sum_a z_a F_{b,a} >= 0.  Floating point, not trusted.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <vector>
#include <algorithm>
#include <numeric>
#include <chrono>
#include <omp.h>
using namespace std; typedef long long I; typedef vector<double> D;
extern "C"{
void scipy_dpotrf_64_(const char*,const I*,double*,const I*,I*);
void scipy_dpotri_64_(const char*,const I*,double*,const I*,I*);
void scipy_dpotrs_64_(const char*,const I*,const I*,const double*,const I*,double*,const I*,I*);
void scipy_dsyevd_64_(const char*,const char*,const I*,double*,const I*,double*,double*,const I*,I*,const I*,I*);
void scipy_cblas_dgemm64_(int,int,int,I,I,I,double,const double*,I,const double*,I,double,double*,I);
void scipy_cblas_dtrsm64_(int,int,int,int,int,I,I,double,const double*,I,double*,I);
void scipy_openblas_set_num_threads64_(int);
}
static void gemm(I k,const double*A,const double*B,double*C){scipy_cblas_dgemm64_(101,111,111,k,k,k,1.,A,k,B,k,0.,C,k);}
static double now(){return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count();}
struct Blk{I k;I na;vector<int> var;vector<I> st;vector<int> p,q;vector<double> v;D G,X,Z,Zi,Rd,dX,dZ,C;};
static double maxstep(I k,const D&A,const D&dA){ // largest a with A+a dA >=0
  D L=A,Q=dA;I inf;scipy_dpotrf_64_("L",&k,L.data(),&k,&inf);if(inf)return 0;
  scipy_cblas_dtrsm64_(102,141,122,111,131,k,k,1.,L.data(),k,Q.data(),k);scipy_cblas_dtrsm64_(102,142,122,112,131,k,k,1.,L.data(),k,Q.data(),k);
  for(I i=0;i<k;i++)for(I j=0;j<i;j++)Q[i*k+j]=Q[j*k+i]=(Q[i*k+j]+Q[j*k+i])/2;
  D w(k);I lw=-1,li=-1,iq;double wq;scipy_dsyevd_64_("N","L",&k,Q.data(),&k,w.data(),&wq,&lw,&iq,&li,&inf);lw=(I)wq;li=iq;D wk(lw);vector<I> iw(li);
  scipy_dsyevd_64_("N","L",&k,Q.data(),&k,w.data(),wk.data(),&lw,iw.data(),&li,&inf);return w[0]<0?-1/w[0]:1e9;}
extern "C" int ipm(int nb,const I*K,const I*nnz,const int*rows_p,const int*rows_q,const int*cols,const double*vals,const double*Gs,I m,const double*c,double c0,double tol,int iters,double tlim,int nth,double x0,double z0,double*zout,double*Xout,double*info){
  omp_set_num_threads(nth);scipy_openblas_set_num_threads64_(1);double t0=now();
  vector<Blk> B(nb);I o=0,g=0,N=0;
  for(int b=0;b<nb;b++){Blk&E=B[b];I k=E.k=K[b],n=nnz[b];N+=k;vector<I> cnt(m,0);for(I i=0;i<n;i++)cnt[cols[o+i]]++;
    for(I a=0;a<m;a++)if(cnt[a])E.var.push_back(a);E.na=E.var.size();sort(E.var.begin(),E.var.end(),[&](int x,int y){return cnt[x]!=cnt[y]?cnt[x]>cnt[y]:x<y;});
    vector<int> pos(m,-1);E.st.assign(E.na+1,0);for(I i=0;i<E.na;i++){pos[E.var[i]]=i;E.st[i+1]=E.st[i]+cnt[E.var[i]];}vector<I> cur(E.st.begin(),E.st.end()-1);E.p.resize(n);E.q.resize(n);E.v.resize(n);
    for(I i=0;i<n;i++){I s=cur[pos[cols[o+i]]]++;E.p[s]=rows_p[o+i];E.q[s]=rows_q[o+i];E.v[s]=vals[o+i];}
    E.G.assign(Gs+g,Gs+g+k*k);E.X.assign(k*k,0);E.Z.assign(k*k,0);for(I i=0;i<k;i++){E.X[i*k+i]=x0;E.Z[i*k+i]=z0;}E.Zi=E.Rd=E.dX=E.dZ=E.C=E.X;o+=n;g+=k*k;}
  vector<int> bo(nb);iota(bo.begin(),bo.end(),0);sort(bo.begin(),bo.end(),[&](int a,int b){return B[a].k>B[b].k;});
  D y(m,0.),rp(m),gg(m),dy(m);double*S=(double*)malloc(sizeof(double)*m*m);if(!S)return 9;int rc=1;double P=0,DD=0,tA=0,tC=0;
  auto applyF=[&](const D&z,Blk&E,D&out){fill(out.begin(),out.end(),0.);for(I a=0;a<E.na;a++){double w=z[E.var[a]];if(w)for(I i=E.st[a];i<E.st[a+1];i++)out[E.p[i]*E.k+E.q[i]]+=w*E.v[i];}};
  auto adj=[&](vector<D*> M,D&out){fill(out.begin(),out.end(),0.);for(int b=0;b<nb;b++){Blk&E=B[b];const D&Q=*M[b];
      #pragma omp parallel for schedule(static)
      for(I a=0;a<E.na;a++){double s=0;for(I i=E.st[a];i<E.st[a+1];i++)s+=E.v[i]*Q[E.p[i]*E.k+E.q[i]];out[E.var[a]]+=s;}}};
  for(int it=0;it<iters;it++){
    int bad=0;double mu=0;
    #pragma omp parallel for schedule(dynamic,1) reduction(+:mu,bad)
    for(int bb=0;bb<nb;bb++){Blk&E=B[bo[bb]];I k=E.k,inf;E.Zi=E.Z;scipy_dpotrf_64_("L",&k,E.Zi.data(),&k,&inf);if(inf){bad++;continue;}scipy_dpotri_64_("L",&k,E.Zi.data(),&k,&inf);for(I i=0;i<k;i++)for(I j=0;j<i;j++)E.Zi[i*k+j]=E.Zi[j*k+i];
      for(I i=0;i<k*k;i++)mu+=E.X[i]*E.Z[i];applyF(y,E,E.Rd);for(I i=0;i<k*k;i++)E.Rd[i]+=E.G[i]-E.Z[i];}
    if(bad){printf("Z chol fail\n");break;} mu/=N;
    vector<D*> Xp;for(auto&E:B)Xp.push_back(&E.X);adj(Xp,rp);double ep=0,ed=0;for(I a=0;a<m;a++){rp[a]=c[a]-rp[a];ep=max(ep,fabs(rp[a]));}
    P=c0;for(I a=0;a<m;a++)P+=c[a]*y[a];DD=c0;for(auto&E:B)for(I i=0;i<E.k*E.k;i++){DD-=E.G[i]*E.X[i];ed=max(ed,fabs(E.Rd[i]));}
    printf("%3d P %.8f D %.8f mu %.1e rp %.1e rd %.1e t %.1f (asm %.1f chol %.1f)\n",it,P,DD,mu,ep,ed,now()-t0,tA,tC);fflush(stdout);
    if(ed<1e-7&&ep<1e-6&&fabs(P-DD)<tol){rc=0;break;} if(now()-t0>tlim){rc=2;break;}
    double t1=now();
    #pragma omp parallel for schedule(static)
    for(I i=0;i<m;i++)memset(S+i*m,0,sizeof(double)*m);
    for(int bb=0;bb<nb;bb++){Blk&E=B[bo[bb]];I k=E.k;vector<I> tail(E.na+1,0);for(I a=E.na-1;a>=0;a--)tail[a]=tail[a+1]+E.st[a+1]-E.st[a];
      #pragma omp parallel
      {D U(k*k),W(k*k),Xc(k*k),Ut(k*k);vector<int> loc(k,-1),pl;
      #pragma omp for schedule(dynamic,4)
      for(I b=0;b<E.na;b++){I s0=E.st[b],s1=E.st[b+1],nz=s1-s0;pl.clear();for(I j=s0;j<s1;j++)if(loc[E.p[j]]<0){loc[E.p[j]]=pl.size();pl.push_back(E.p[j]);}I np=pl.size();
        double cu=nz*k*.3+np*k*1.5,c1=0.12*k*k*np+cu+1.5*tail[b],c3=1.5*nz*tail[b],c2=cu+(.2*np+2)*tail[b];int vb=E.var[b];
        if(c3<=c1&&c3<=c2){for(I a=b;a<E.na;a++){double s=0;for(I i=E.st[a];i<E.st[a+1];i++){const double*xr=&E.X[E.p[i]*k],*zr=&E.Zi[E.q[i]*k];double t=0;for(I j=s0;j<s1;j++)t+=E.v[j]*xr[E.p[j]]*zr[E.q[j]];s+=t*E.v[i];}
            int va=E.var[a];if(va>vb)S[(I)va*m+vb]+=s;else S[(I)vb*m+va]+=s;}}
        else{ // U = compressed rows of F_b Zi (np x k), Xc = X[:,pl]
          fill(U.begin(),U.begin()+np*k,0.);for(I j=s0;j<s1;j++){double w=E.v[j];double*u=&U[loc[E.p[j]]*k];const double*z=&E.Zi[E.q[j]*k];for(I r=0;r<k;r++)u[r]+=w*z[r];}
          for(I i=0;i<k;i++)for(I r=0;r<np;r++)Xc[i*np+r]=E.X[i*k+pl[r]];
          if(c1<=c2){scipy_cblas_dgemm64_(101,111,111,k,k,np,1.,Xc.data(),np,U.data(),k,0.,W.data(),k);
            for(I a=b;a<E.na;a++){double s=0;for(I i=E.st[a];i<E.st[a+1];i++)s+=E.v[i]*W[E.p[i]*k+E.q[i]];int va=E.var[a];if(va>vb)S[(I)va*m+vb]+=s;else S[(I)vb*m+va]+=s;}}
          else{for(I r=0;r<np;r++)for(I j=0;j<k;j++)Ut[j*np+r]=U[r*k+j];
            for(I a=b;a<E.na;a++){double s=0;for(I i=E.st[a];i<E.st[a+1];i++){const double*xr=&Xc[E.p[i]*np],*u=&Ut[E.q[i]*np];double t=0;for(I r=0;r<np;r++)t+=xr[r]*u[r];s+=E.v[i]*t;}int va=E.var[a];if(va>vb)S[(I)va*m+vb]+=s;else S[(I)vb*m+va]+=s;}}
          }
        for(int r:pl)loc[r]=-1;
        }}
    }
    tA+=now()-t1;t1=now();
    double md=0;for(I i=0;i<m;i++)md=max(md,S[i*m+i]);for(I i=0;i<m;i++)S[i*m+i]=S[i*m+i]*(1+1e-13)+1e-14*md;
    I inf;scipy_openblas_set_num_threads64_(nth);scipy_dpotrf_64_("U",&m,S,&m,&inf);scipy_openblas_set_num_threads64_(1);tC+=now()-t1;if(inf){printf("schur chol fail\n");rc=3;break;}
    auto step=[&](double sm,bool corr){
      #pragma omp parallel for schedule(dynamic,1)
      for(int bb=0;bb<nb;bb++){Blk&E=B[bo[bb]];I k=E.k;D T(k*k),Q(k*k);if(corr){gemm(k,E.dX.data(),E.dZ.data(),E.C.data());}
        gemm(k,E.X.data(),E.Rd.data(),T.data());if(corr)for(I i=0;i<k*k;i++)T[i]+=E.C[i];gemm(k,T.data(),E.Zi.data(),Q.data());
        for(I i=0;i<k*k;i++)Q[i]=sm*E.Zi[i]-E.X[i]-Q[i];for(I i=0;i<k;i++)for(I j=0;j<=i;j++)E.dX[i*k+j]=E.dX[j*k+i]=(Q[i*k+j]+Q[j*k+i])/2;}
      vector<D*> q;for(auto&E:B)q.push_back(&E.dX);adj(q,gg);for(I a=0;a<m;a++)dy[a]=gg[a]-rp[a];I one=1,inf2;scipy_dpotrs_64_("U",&m,&one,S,&m,dy.data(),&m,&inf2);
      #pragma omp parallel for schedule(dynamic,1)
      for(int bb=0;bb<nb;bb++){Blk&E=B[bo[bb]];I k=E.k;D T(k*k),Q(k*k);applyF(dy,E,E.dZ);for(I i=0;i<k*k;i++)E.dZ[i]+=E.Rd[i];
        gemm(k,E.X.data(),E.dZ.data(),T.data());if(corr)for(I i=0;i<k*k;i++)T[i]+=E.C[i];gemm(k,T.data(),E.Zi.data(),Q.data());
        for(I i=0;i<k*k;i++)Q[i]=sm*E.Zi[i]-E.X[i]-Q[i];for(I i=0;i<k;i++)for(I j=0;j<=i;j++)E.dX[i*k+j]=E.dX[j*k+i]=(Q[i*k+j]+Q[j*k+i])/2;}};
    auto steps=[&](double&ap,double&ad){ap=ad=1e9;
      #pragma omp parallel for schedule(dynamic,1) reduction(min:ap,ad)
      for(int bb=0;bb<nb;bb++){Blk&E=B[bo[bb]];ap=min(ap,maxstep(E.k,E.X,E.dX));ad=min(ad,maxstep(E.k,E.Z,E.dZ));}};
    double ap,ad;step(0.,false);steps(ap,ad);ap=min(1.,ap);ad=min(1.,ad);double ma=0;for(auto&E:B)for(I i=0;i<E.k*E.k;i++)ma+=(E.X[i]+ap*E.dX[i])*(E.Z[i]+ad*E.dZ[i]);ma/=N;
    double sg=min(ap,ad)>.1?min(1.,max(1e-3,pow(ma/mu,2))):.5;step(sg*mu,true);steps(ap,ad);double fr=min(ap,ad)>.9?.98:.95;ap=min(1.,fr*ap);ad=min(1.,fr*ad);
    for(auto&E:B)for(I i=0;i<E.k*E.k;i++){E.X[i]+=ap*E.dX[i];E.Z[i]+=ad*E.dZ[i];}for(I a=0;a<m;a++)y[a]+=ad*dy[a];
  }
  free(S);memcpy(zout,y.data(),m*sizeof(double));o=0;for(auto&E:B){memcpy(Xout+o,E.X.data(),E.k*E.k*sizeof(double));o+=E.k*E.k;}info[0]=P;info[1]=DD;return rc;}
