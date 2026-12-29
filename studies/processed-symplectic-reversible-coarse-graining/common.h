#ifndef PROCESSED_SYMPLECTIC_COMMON_H
#define PROCESSED_SYMPLECTIC_COMMON_H
#include <math.h>
#include <time.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#define PI 3.141592653589793238462643383279502884
typedef struct {int op; double c,g;} Stage;
typedef struct {int n; Stage s[256];} List;
typedef struct {const char *name; int rk; List pre,k,post;} Method;
static double now(void){
    struct timespec t;
    if(clock_gettime(CLOCK_MONOTONIC,&t)) abort();
    return t.tv_sec + 1.e-9*t.tv_nsec;
}
static void append(List *l,int op,double c,double g){
    if(l->n && l->s[l->n-1].op==op){
        l->s[l->n-1].c+=c; l->s[l->n-1].g+=g;
    }else {
        if(l->n>=256) abort();
        l->s[l->n++]=(Stage){op,c,g};
    }
}
static void inverse_list(List *out,const List *src){
    for(int i=src->n-1;i>=0;--i){
        Stage s=src->s[i]; append(out,s.op,-s.c,-s.g);
    }
}
static void raise_order(List *l,int chin,int p,double t){
    if(p>(chin?4:2)){
        double x=t/(2.-pow(2.,1./(p-1)));
        raise_order(l,chin,p-2,x); raise_order(l,chin,p-2,t-2*x); raise_order(l,chin,p-2,x);
    }else if(chin){
        append(l,1,t/6,0); append(l,0,t/2,0); append(l,1,2*t/3,t*t*t/72);
        append(l,0,t/2,0); append(l,1,t/6,0);
    }else{
        append(l,0,t/2,0); append(l,1,t,0); append(l,0,t/2,0);
    }
}
static void process_order(Method *m,int p){
    const double t[]={.25,.5,-.25,-.5};
    for(int i=0;i<4;++i) raise_order(&m->pre,0,p-2,t[i]);
    inverse_list(&m->post,&m->pre);
}
static void reflect(List *l,int first,int n,const double *x){
    for(int i=0;i<=2*n;i++) append(l,(i+first)%2,x[i<=n?i:2*n-i],0);
}
static int methods(Method *m,int fg){
    int n=0;
#define ADD(label) (m[n]=(Method){.name=(label)}, &m[n++])
    ADD("RK4")->rk=1;
    raise_order(&ADD("LF")->k,0,2,1);
    raise_order(&ADD("Y4")->k,0,4,1);
    const double w[]={.78451361047755726382,.23557321335935813368,-1.17767998417887100695,
        1-2*(.78451361047755726382+.23557321335935813368-1.17767998417887100695)};
    List *y=&ADD("Y6")->k;
    for(int i=0;i<7;i++) raise_order(y,0,2,w[i<=3?i:6-i]);
    const double xi=.1786178958448091,lam=-.2123418310626054,chi=-.06626458266981849;
    reflect(&ADD("PEFRL")->k,0,4,(double[]){xi,.5-lam,chi,lam,1-2*(xi+chi)});
    double b[]={.0829844064174052,.396309801498368,-.0390563049223486};
    double a[]={.245298957184271,.604872665711080};
    reflect(&ADD("BM6")->k,1,6,(double[]){b[0],a[0],b[1],a[1],b[2],.5-a[0]-a[1],1-2*(b[0]+b[1]+b[2])});
    double d[]={.0414649985182624,.198128671918067,-.0400061921041533,.0752539843015807,-.0115113874206879};
    double e[]={.123229775946271,.290553797799558,-.127049212625417,-.246331761062075,.357208872795928};
    reflect(&ADD("BM11")->k,1,11,(double[]){d[0],e[0],d[1],e[1],d[2],e[2],d[3],e[3],d[4],e[4],
        .5-d[0]-d[1]-d[2]-d[3]-d[4],1-2*(e[0]+e[1]+e[2]+e[3]+e[4])});
    if(!fg){
        double u[]={.0792036964311957,.353172906049774,-.0420650803577195};
        double v[]={.209515106613362,-.143851773179818};
        reflect(&ADD("PRK6")->k,0,6,(double[]){u[0],v[0],u[1],v[1],u[2],.5-v[0]-v[1],1-2*(u[0]+u[1]+u[2])});
        double r[]={.0502627644003922,.413514300428344,.0450798897943977,-.188054853819569,.541960678450780};
        double s[]={.148816447901042,-.132385865767784,.067307604692185,.432666402578175};
        reflect(&ADD("PRK10")->k,0,10,(double[]){r[0],s[0],r[1],s[1],r[2],s[2],r[3],s[3],r[4],
            .5-s[0]-s[1]-s[2]-s[3],1-2*(r[0]+r[1]+r[2]+r[3]+r[4])});
        for(int p=4;p<=8;p+=2){
            Method *z=ADD(p==4?"P4":p==6?"P6":"P8");
            raise_order(&z->k,0,p,1);
            process_order(z,p);
        }
    }else{
        raise_order(&ADD("Chin4")->k,1,4,1);
        Method *z=ADD("FG4");
        raise_order(&z->k,0,2,1); z->k.s[1].g=1./24;
        for(int k=1;k>=-1;k-=2){
            double t=k/sqrt(48.);
            append(&z->pre,0,-t,0); append(&z->pre,1,t,0);
            append(&z->pre,0,t,0); append(&z->pre,1,-t,0);
        }
        inverse_list(&z->post,&z->pre);
        for(int p=6;p<=8;p+=2){
            Method *q=ADD(p==6?"FG6":"FG8");
            raise_order(&q->k,1,p,1); process_order(q,p);
        }
    }
#undef ADD
    return n;
}
#endif
