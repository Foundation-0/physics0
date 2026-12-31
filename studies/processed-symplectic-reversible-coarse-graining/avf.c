/* Constant Poisson matrices, periodic mesh spacing 1. AVF and symmetric compositions. */
#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#define N 24
typedef struct {double u[N],v[N];} State;
static double now(void){
    struct timespec ts;
    if(clock_gettime(CLOCK_MONOTONIC,&ts)) abort();
    return ts.tv_sec*1000.+ts.tv_nsec*1e-6;
}
static double distance(const State *a,const State *b){
    double e=0;
    for(int i=0;i<N;++i){
        e=fmax(e,fabs(a->u[i]-b->u[i]));
        e=fmax(e,fabs(a->v[i]-b->v[i]));
    }
    return e;
}
static double energy(const State *a,int wave){
    double total=0;
    for(int i=0;i<N;++i){
        double x=a->u[i],dx=x-a->u[(i+1)%N],v=a->v[i];
        total+=.5*dx*dx+(wave?.5*v*v+2*sin(.5*x)*sin(.5*x):-x*x*x);
    }
    return total;
}
static int iters;
static State avf(State a,int wave,double h){
    State b=a,c=a;
    for(int round=1;round<=80;++round){
        ++iters;
        double q[N],g[N];
        for(int i=0;i<N;++i) q[i]=.5*(a.u[i]+b.u[i]);
        for(int i=0;i<N;++i){
            double x=a.u[i],y=b.u[i],t=(y-x)*.5;
            double grad=wave?sin(q[i])*(t?sin(t)/t:1.):-(x*x+x*y+y*y);
            g[i]=grad+2*q[i]-q[(i+1)%N]-q[(i+N-1)%N];
        }
        for(int i=0;i<N;++i){
            if(wave){
                c.u[i]=a.u[i]+h*.5*(a.v[i]+b.v[i]);
                c.v[i]=a.v[i]-h*g[i];
            }else c.u[i]=a.u[i]+h*.5*(g[(i+1)%N]-g[(i+N-1)%N]);
        }
        if(distance(&b,&c)<3e-16) return b; /* residual tested at b */
        b=c;
    }
    fprintf(stderr,"AVF residual too large\n"); exit(1);
}
static State compose(State a,int wave,int p,double h){
    if(p==2) return avf(a,wave,h);
    double x=h/(2-pow(2,1./(p-1)));
    a=compose(a,wave,p-2,x); a=compose(a,wave,p-2,h-2*x);
    return compose(a,wave,p-2,x);
}
int main(void){
    puts("model,order,steps,T,ms,iterations,max_rel_H,one_step_echo,final_Linf_vs_ref");
    for(int wave=0;wave<=1;++wave){
        State init={0},ref;
        for(int j=0;j<N;++j){
            double x=2*acos(-1.)*j/N;
            init.u[j]=.15*cos(2*x)+.09*sin(7*x);
            if(wave) init.v[j]=.25*cos(5*x);
        }
        double h0=energy(&init,wave);
        ref=init;
        for(int i=0;i<1024;i++) ref=compose(ref,wave,8,8./1024);
        for(int p=2;p<=8;p+=2) for(int n=128;n<=512;n*=2){
            State b=init;
            double e=0,h=8./n;
            State test=compose(compose(init,wave,p,h),wave,p,-h);
            double rev=distance(&init,&test);
            iters=0;
            double t=now();
            for(int i=0;i<n;i++){
                b=compose(b,wave,p,h); e=fmax(e,fabs(energy(&b,wave)/h0-1));
            }
            printf("%s,%d,%d,8,%.9g,%d,%.9g,%.9g,%.9g\n",wave?"sine-Gordon":"KdV",p,n,
                   now()-t,iters,e,rev,distance(&b,&ref));
            if(!isfinite(energy(&b,wave))||e>1e-11) abort();
        }
    }
}
