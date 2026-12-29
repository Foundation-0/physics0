/*
 * Fixed-end FPUT-beta (unit masses, beta = 1). Deterministic, binary64.
 * gcc -std=c11 -O3 -march=native -Wall -Wextra entropy.c -lm -o entropy
 * CUDA_VISIBLE_DEVICES="" taskset -c 4 ./entropy > entropy.csv
 * CUDA_VISIBLE_DEVICES="" taskset -c 4 ./entropy --ensemble > ensemble.csv
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { N=8, D=2*N, SAMPLES=256 };
enum { RK4, LF, FG4 };
typedef struct { double x[D]; } State;   /* q followed by p */
typedef struct { double a[D][D]; } Matrix;
static double sine[N][N], omega[N];

static void require(int ok, const char *reason) {
    if (!ok) { fprintf(stderr, "FPUT failure: %s\n",reason); exit(EXIT_FAILURE); }
}

static State init(void) {
    const double pi=acos(-1.0);
    State u={{0}};
    for (int k=0;k<N;k++) {
        omega[k]=2*sin((k+1)*pi/(2*(N+1)));
        for (int i=0;i<N;i++)
            sine[k][i]=sqrt(2.0/(N+1))*sin((k+1)*(i+1)*pi/(N+1));
    }
    for (int i=0;i<N;i++) u.x[i]=1.4*sine[0][i]+0.45*sine[1][i];
    return u;
}

/* Bond j runs from site j to j+1 in 1-based physical coordinates. */
static inline double bond(const double *q,int j) {
    return (j<N ? q[j] : 0) - (j>0 ? q[j-1] : 0);
}

static double energy(State u) {
    double H=0;
    for (int i=0;i<N;i++) H+=0.5*u.x[N+i]*u.x[N+i];
    for (int j=0;j<=N;j++) {
        double r=bond(u.x,j);
        H+=r*r*(0.5+0.25*r*r);
    }
    return H;
}

/* Compute g = grad V and optionally w such that Hess V = D^T diag(w) D. */
static void grad(const double *q,double *g,double *w) {
    double t[N+1];
    for (int j=0;j<=N;j++) {
        double r=bond(q,j);
        t[j]=r*(1+r*r);
        if (w) w[j]=1+3*r*r;
    }
    for (int i=0;i<N;i++) g[i]=t[i]-t[i+1];
}
static void drift(State *u,double h) {
    for (int i=0;i<N;i++) u->x[i]+=h*u->x[N+i];
}
static void kick(State *u,double h,int modified) {
    double g[N],w[N+1];
    grad(u->x,g,modified?w:NULL);
    for (int i=0;i<N;i++) {
        double corr=0;
        if (modified)
            corr=h*h*(w[i]*bond(g,i)-w[i+1]*bond(g,i+1))/12;
        u->x[N+i]+=h*(corr-g[i]);
    }
}

static void comm(State *u,double t,int inverse) {
    if (!inverse) {
        drift(u,-t); kick(u,t,0); drift(u,t); kick(u,-t,0);
    } else {
        kick(u,t,0); drift(u,-t); kick(u,-t,0); drift(u,t);
    }
}
static State process(State u,int method,double h,int inverse) {
    if (method==FG4) {
        double t=fabs(h)/sqrt(48.0);
        if (inverse) t=-t;
        comm(&u,t,inverse); comm(&u,-t,inverse);
    }
    return u;
}

/* DKD kernel shadow truncated through h^2, evaluated on internal variables. */
static double shadow(State u,int method,double h) {
    double g[N],w[N+1],pq=0,g2=0;
    grad(u.x,g,w);
    for (int i=0;i<N;i++) g2+=g[i]*g[i];
    for (int j=0;j<=N;j++) {
        double r=bond(u.x+N,j);
        pq+=w[j]*r*r;
    }
    return energy(u) + h*h*((method==FG4 ? 1 : 2)*g2-pq)/24;
}

/* RK4 and its exact stage derivatives. Reset the tangent to I at every step. */
static State rk4(State u,double h,Matrix *local) {
    State y=u,v=u;
    const double a[4]={0.5,0.5,1,0},b[4]={1./6,1./3,1./3,1./6};
    Matrix d;
    if (local) for (int i=0;i<D;i++) for (int j=0;j<D;j++)
        local->a[i][j]=d.a[i][j]=(i==j);
    for (int l=0;l<4;l++) {
        double g[N],w[N+1];
        grad(y.x,g,w);
        if (local) {
            Matrix e;
            for (int i=0;i<N;i++) for (int j=0;j<D;j++) {
                double left=i ? d.a[i-1][j] : 0, right=i+1<N ? d.a[i+1][j] : 0;
                e.a[i][j]=d.a[N+i][j];
                e.a[N+i][j]=w[i]*(left-d.a[i][j])+w[i+1]*(right-d.a[i][j]);
            }
            for (int i=0;i<D;i++) for (int j=0;j<D;j++) {
                local->a[i][j]+=h*b[l]*e.a[i][j];
                d.a[i][j]=(i==j)+h*a[l]*e.a[i][j];
            }
        }
        for (int i=0;i<N;i++) {
            double p=y.x[N+i];
            v.x[i]+=h*b[l]*p;
            v.x[N+i]-=h*b[l]*g[i];
            y.x[i]=u.x[i]+h*a[l]*p;
            y.x[N+i]=u.x[N+i]-h*a[l]*g[i];
        }
    }
    return v;
}

static double log_volume(Matrix *m) {
    double (*s)[D]=m->a,det=1;
    for (int i=0;i<D;i++) {
        int r=i;
        for (int k=i+1;k<D;k++) if (fabs(s[k][i])>fabs(s[r][i])) r=k;
        if (r!=i) {
            for (int j=i;j<D;j++) {
                double t=s[i][j]; s[i][j]=s[r][j]; s[r][j]=t;
            }
            det=-det;
        }
        require(fabs(s[i][i])>1e-14,"singular local Jacobian");
        det*=s[i][i];
        for (int k=i+1;k<D;k++) {
            double c=s[k][i]/s[i][i];
            for (int j=i+1;j<D;j++) s[k][j]-=c*s[i][j];
        }
    }
    require(det>0 && isfinite(det),"local map failed orientation test");
    return log(det);
}

/* Each phase-space shear has triangular Jacobian with unit diagonal. */
static State step(State u,int method,double h,long double *ld) {
    if (method==RK4) {
        Matrix m;
        u=rk4(u,h,ld?&m:NULL);
        if (ld) *ld+=log_volume(&m);
    } else {
        drift(&u,h/2); kick(&u,h,method==FG4); drift(&u,h/2);
    }
    return u;
}

static double spectral(State u,int groups) {
    double bins[N]={0},total=0,s=0;
    for (int k=0;k<N;k++) {
        double p=0,q=0;
        for (int i=0;i<N;i++) {
            q+=sine[k][i]*u.x[i]; p+=sine[k][i]*u.x[N+i];
        }
        double e=0.5*(p*p+omega[k]*omega[k]*q*q);
        bins[(k*groups)/N]+=e; total+=e;
    }
    for (int j=0;j<groups;j++) if (bins[j]>0) {
        double w=bins[j]/total;
        s-=w*log(w);
    }
    return s;
}
static double distance(State a,State b) {
    double d=0;
    for (int j=0;j<D;j++) {
        require(isfinite(a.x[j]) && isfinite(b.x[j]),"nonfinite state");
        d=fmax(d,fabs(a.x[j]-b.x[j]));
    }
    return d;
}

static void check_jacobian(State x) {
    const double h=0.32;
    Matrix m;
    (void)rk4(x,h,&m);
    for (int j=0;j<D;j++) {
        State a=x,b=x;
        a.x[j]+=1e-6; b.x[j]-=1e-6;
        a=rk4(a,h,NULL); b=rk4(b,h,NULL);
        for (int i=0;i<D;i++)
            require(fabs((a.x[i]-b.x[i])/2e-6-m.a[i][j])<1e-8,"RK4 Jacobian mismatch");
    }
    (void)rk4((State){{0}},h,&m);
    double expected=0;
    for (int j=0;j<N;j++) {
        double z=h*omega[j];
        expected+=log1p(-pow(z,6)/72+pow(z,8)/576);
    }
    require(fabs(expected-log_volume(&m))<1e-13,"linear RK4 determinant mismatch");
    for (int method=LF;method<=FG4;method++) {
        State y=process(x,method,h,0);
        y=step(y,method,h,NULL);
        y=process(y,method,h,1);
        y=process(y,method,-h,0);
        y=step(y,method,-h,NULL);
        y=process(y,method,-h,1);
        require(distance(x,y)<1e-15,"single-step split reversal");
    }
}

static void emit(const char *name,double h,int n,const char *leg,State x,State u,
                 double peak,double internal_peak,double shadow_peak,long double ld) {
    printf("%s,%.3f,%d,%.2f,%s,%.15g,%.15g,",name,h,n,n*h,leg,energy(u)/energy(x)-1,peak);
    if (shadow_peak>=0) printf("%.15g,%.15g,",internal_peak,shadow_peak);
    else printf(",,");
    printf("%.15Lg,%.15g,%.15g,%.15g,%.15g\n",ld,spectral(u,2),spectral(u,4),
           spectral(u,8),distance(x,u));
}

static double run(State x,int method,int refine,double *peak_shadow) {
    const char *name=method==LF?"LF":(method==FG4?"FG4":"RK4");
    double h=.32/refine;
    const int n=100000*refine;
    State y=process(x,method,h,0),u=x;
    double e0=energy(x),k0=energy(y),s0=shadow(y,method,h),peak=0,sk=0;
    double ss=method==RK4?-1:0;
    long double ld=0;
    emit(name,h,0,"fwd",x,u,peak,sk,ss,ld);
    for (int i=1;i<=n;i++) {
        y=step(y,method,h,&ld);
        u=process(y,method,h,1);
        double err=energy(u)/e0-1;
        require(isfinite(err),"energy diverged");
        peak=fmax(peak,fabs(err));
        if (method!=RK4) {
            sk=fmax(sk,fabs(energy(y)-k0)/e0);
            ss=fmax(ss,fabs(shadow(y,method,h)-s0)/e0);
        }
        if (i==1 || (i%(10*refine)==0 && i<=1000*refine) || i%(1000*refine)==0)
            emit(name,h,i,"fwd",x,u,peak,sk,ss,ld);
    }
    /* Re-encode the physical endpoint and traverse the same horizon at -h. */
    y=process(u,method,-h,0);
    for (int i=n;i>0;i--) y=step(y,method,-h,&ld);
    u=process(y,method,-h,1);
    emit(name,h,0,"echo",x,u,peak,sk,ss,ld);
    *peak_shadow=ss;
    if (method!=RK4) require(distance(x,u)<1e-8,"full-horizon split reversal");
    else require(ld<0,"RK4 echo did not contract volume");
    return peak;
}
/* Project a deterministic cloud onto the local (q4,p4) plane. Nested
 * axis-aligned squares of width d are centered on the unperturbed IC. */
static double histogram(State *cloud,State center,double width) {
    int x[SAMPLES],y[SAMPLES],count[SAMPLES]={0},used=0;
    for (int i=0;i<SAMPLES;i++) {
        int a=(int)floor((cloud[i].x[3]-center.x[3])/width+0.5);
        int b=(int)floor((cloud[i].x[N+3]-center.x[N+3])/width+0.5);
        int k=0;
        while (k<used && (x[k]!=a || y[k]!=b)) k++;
        if (k==used) { x[k]=a; y[k]=b; used++; }
        count[k]++;
    }
    double S=0;
    for (int k=0;k<used;k++) {
        double p=(double)count[k]/SAMPLES;
        S-=p*log(p);
    }
    return S;
}
static double radical_inverse(int n,int b) {
    double y=0,place=1.0/b;
    for (;n;n/=b) { y+=place*(n%b); place/=b; }
    return y;
}
static void ensemble(State center,int method,int r) {
    const int prime[D]={2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53};
    State start[SAMPLES],cloud[SAMPLES];
    for (int i=0;i<SAMPLES;i++) {
        for (int j=0;j<D;j++)
            start[i].x[j]=center.x[j]+.001*(2*radical_inverse(i+1,prime[j])-1);
        cloud[i]=start[i];
    }
    double h=0.32/r;
    const int n=10000*r;
    long double ld=0;
    const char *name=method==FG4?"FG4":"RK4";
    const char *leg[3]={"start","fwd","echo"};
    for (int l=0;l<3;l++) {
        double d=0;
        int in_cell=0;
        for (int i=0;i<SAMPLES;i++) {
            if (l) {
                double dt=l==1?h:-h;
                State u=process(cloud[i],method,dt,0);
                for (int k=0;k<n;k++) u=step(u,method,dt,&ld);
                cloud[i]=process(u,method,dt,1);
            }
            d=fmax(d,distance(start[i],cloud[i]));
            double q=cloud[i].x[3]-center.x[3],p=cloud[i].x[N+3]-center.x[N+3];
            if (floor(q/.005+.5)==0 && floor(p/.005+.5)==0) in_cell++;
        }
        double a=histogram(cloud,center,.125),b=histogram(cloud,center,.025),
               c=histogram(cloud,center,.005);
        require(a<=b+1e-12 && b<=c+1e-12,"non-monotone nested histograms");
        if (l==2 && method==FG4) require(d<1e-8 && c==0,"cloud recovery failed");
        printf("%s,%.3f,%s,%d,%.15Lg,%.15g,%.15g,%.15g,%.15g,%d\n",
               name,h,leg[l],l==1?3200:0,ld/SAMPLES,a,b,c,d,in_cell);
        fflush(stdout);
    }
}
int main(int argc, char **argv) {
    State x=init();
    check_jacobian(x);
    if (argc==2 && strcmp(argv[1],"--ensemble")==0) {
        puts("method,h,leg,t,mean_log_volume,H_0.125,H_0.025,H_0.005,max_Linf_from_IC,in_initial_cell_0.005");
        for (int r=1;r<=2;r*=2) {
            ensemble(x,FG4,r);
            ensemble(x,RK4,r);
        }
        ensemble(x,FG4,4);
        return EXIT_SUCCESS;
    }
    require(argc==1,"optional argument is --ensemble");
    puts("method,h,step,t,leg,dH_rel,peak_abs_dH_rel,peak_kernel_dH_rel,peak_kernel_dHmod_rel,log_volume,S2,S4,S8,Linf_from_IC");
    for (int m=RK4;m<=FG4;m++) {
        double prev=0,prev_shadow=0;
        for (int r=1;r<=4;r*=2) {
            double ss=0,peak=run(x,m,r,&ss);
            if (r>1 && m!=RK4) {
                require(fabs(log2(prev_shadow/ss)-4)<0.2,"shadow drift slope mismatch");
                double slope=log2(prev/peak);
                require(fabs(slope-(m==FG4?4:2))<0.3,"energy slope outside expected band");
            }
            prev=peak; prev_shadow=ss;
        }
    }
    return EXIT_SUCCESS;
}
