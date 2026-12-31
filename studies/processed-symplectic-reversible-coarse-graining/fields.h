/* Spin and pseudospectral NLS work/accuracy tests. Include after common.h. */
#ifndef PROCESSED_SYMPLECTIC_FIELDS_H
#define PROCESSED_SYMPLECTIC_FIELDS_H
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef FIELD_GRID_SIZE
#define FIELD_GRID_SIZE 256
#endif
#if (FIELD_GRID_SIZE < 2) || ((FIELD_GRID_SIZE & (FIELD_GRID_SIZE-1)) != 0)
#error Require a power of two for the radix-2 FFT
#endif
enum { FS=8, FN=FIELD_GRID_SIZE, FMAX=256 };
typedef struct { double x,y,z; } FVec;
typedef struct { double x,y; } FCpx;
typedef union { FVec s[FS]; FCpx u[FN]; } FState;
static inline FVec fvecsum(FVec a,FVec b){return (FVec){a.x+b.x,a.y+b.y,a.z+b.z};}
static inline FVec fscale(FVec a,double c){return (FVec){c*a.x,c*a.y,c*a.z};}
static inline double fdot(FVec a,FVec b){return a.x*b.x+a.y*b.y+a.z*b.z;}
static inline FVec fcross(FVec a,FVec b){
    return (FVec){a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};
}
static void fspin(FVec *s,int odd,double t){
    for(int j=odd;j<FS;j+=2){
        int k=(j+1)%FS;
        FVec m=fvecsum(s[j],s[k]);
        double d=fdot(m,m);
        if(d==0) continue;
        double r=sqrt(d), a=sin(t*r)/r, c=cos(t*r);
        double b=c>=0 ? a*a/(1+c) : (1-c)/d;
        FVec u=fcross(m,s[j]);
        FVec delta=fvecsum(fscale(u,a), fscale(fcross(m,u),b));
        s[j]=fvecsum(s[j],delta);
        s[k]=fvecsum(s[k],fscale(delta,-1));
    }
}
static inline double fsq(FCpx z){return z.x*z.x+z.y*z.y;}
static inline FCpx fprod(FCpx a,FCpx b){
    return (FCpx){a.x*b.x-a.y*b.y,a.y*b.x+a.x*b.y};
}
static FCpx froot[FN/2];
static double fk2[FN];
static int frev[FN];
static void fsetup(void){
    for(int j=0;j<FN;++j){
        int k=j>FN/2 ? j-FN : j;
        double omega=2*PI*k/64.0;
        fk2[j]=omega*omega;
        if(j<FN/2) froot[j]=(FCpx){cos(2*PI*j/FN),-sin(2*PI*j/FN)};
        int r=0;
        for(int m=1;m<FN;m*=2) r=2*r+((j&m)!=0);
        frev[j]=r;
    }
}
static void ffft(FCpx *u,int inverse){
    for(int j=0;j<FN;++j) if(j<frev[j]){
        FCpx tmp=u[j]; u[j]=u[frev[j]]; u[frev[j]]=tmp;
    }
    for(int m=1;m<FN;m*=2){
        for(int j=0;j<FN;j+=2*m) for(int k=0;k<m;++k){
            FCpx w=froot[k*(FN/(2*m))];
            if(inverse) w.y=-w.y;
            FCpx a=u[j+k], b=fprod(w,u[j+k+m]);
            u[j+k]=(FCpx){a.x+b.x,a.y+b.y};
            u[j+k+m]=(FCpx){a.x-b.x,a.y-b.y};
        }
    }
    if(inverse) for(int j=0;j<FN;++j){u[j].x/=FN; u[j].y/=FN;}
}
/* RK4 uses exactly the same collocation Hamiltonian and differentiation. */
static void frhs(int nls,const FState *x,FState *v){
    if(!nls){
        for(int j=0;j<FS;++j)
            v->s[j]=fcross(fvecsum(x->s[(j+FS-1)%FS],x->s[(j+1)%FS]),x->s[j]);
        return;
    }
    memcpy(v->u,x->u,sizeof v->u); ffft(v->u,0);
    for(int j=0;j<FN;++j) v->u[j]=fprod(v->u[j],(FCpx){0,-0.5*fk2[j]});
    ffft(v->u,1);
    for(int j=0;j<FN;++j){
        double d=fsq(x->u[j]);
        v->u[j].x-=d*x->u[j].y;
        v->u[j].y+=d*x->u[j].x;
    }
}
static void faxpy(int nls,FState *y,const FState *x,double a,const FState *d){
    if(nls){
        for(int j=0;j<FN;++j) y->u[j]=(FCpx){x->u[j].x+a*d->u[j].x,
                                             x->u[j].y+a*d->u[j].y};
    }else{
        for(int j=0;j<FS;++j) y->s[j]=fvecsum(x->s[j],fscale(d->s[j],a));
    }
}
static void frk(int nls,FState *x,double h){
    FState q,v[4];
    frhs(nls,x,&v[0]);
    for(int i=1;i<4;++i){
        faxpy(nls,&q,x,i==3?h:h/2,&v[i-1]);
        frhs(nls,&q,&v[i]);
    }
    for(int i=0;i<4;++i) faxpy(nls,x,x,(i==1||i==2)?h/3:h/6,&v[i]);
}
static FState finit_field(int nls){
    FState out={0};
    if(nls){
        for(int j=0;j<FN;++j) out.u[j].x=1/cosh((j-FN/2)*64.0/FN);
    }else{
        for(int j=0;j<FS;++j){
            double a=0.35*j+0.14*j*j,z=0.6*sin(2.3*j)-0.2,r=sqrt(1-z*z);
            out.s[j]=(FVec){r*cos(a),r*sin(a),z};
        }
    }
    return out;
}

typedef struct {int op; double dt; const FCpx *phase;} FStage;
typedef struct {int n; FStage t[FMAX];} FList;
typedef struct {FList pre,k,post; int merged; FStage joint;} FPlan;
static FCpx fphase[3*FMAX+1][FN];
static FStage fstage(int nls,int op,double dt,int *used){
    FStage t={op,dt,NULL};
    if(nls&&op==0){
        FCpx *rot=fphase[(*used)++];
        for(int j=0;j<FN;++j){
            double w=-dt*fk2[j]*0.5;
            rot[j]=(FCpx){cos(w),sin(w)};
        }
        t.phase=rot;
    }
    return t;
}
static void fplan(int nls,FPlan *p,const Method *m,double h){
    int used=0;
    const List *src[]={&m->pre,&m->k,&m->post};
    FList *dst[]={&p->pre,&p->k,&p->post};
    for(int l=0;l<3;++l){
        int n=src[l]->n;
        if(n<0||n>FMAX) abort();
        dst[l]->n=n;
        for(int i=0;i<n;++i){
            Stage a=src[l]->s[i];
            if(a.g!=0) abort();
            dst[l]->t[i]=fstage(nls,a.op,a.c*(l==1?h:fabs(h)),&used);
        }
    }
    int last=p->k.n-1;
    p->merged=last>0 && p->k.t[0].op==p->k.t[last].op;
    if(p->merged) p->joint=fstage(nls,p->k.t[0].op,p->k.t[0].dt+p->k.t[last].dt,&used);
}
static inline void fflow(int nls,FState *x,FStage a){
    if(!nls) fspin(x->s,a.op,a.dt);
    else if(!a.op){
        ffft(x->u,0);
        for(int j=0;j<FN;++j) x->u[j]=fprod(a.phase[j],x->u[j]);
        ffft(x->u,1);
    }else{
        for(int j=0;j<FN;++j){
            double w=a.dt*fsq(x->u[j]);
            x->u[j]=fprod((FCpx){cos(w),sin(w)},x->u[j]);
        }
    }
}
static void flist(int nls,FState *x,const FList *v){
    for(int j=0;j<v->n;++j) fflow(nls,x,v->t[j]);
}
static void fblock(int nls,FState *x,const Method *m,const FPlan *p,double h,int n){
    if(m->rk){
        for(int j=0;j<n;++j) frk(nls,x,h);
        return;
    }
    for(int j=0;j<n;++j){
        int join=p->merged && j>0;
        if(join) fflow(nls,x,p->joint);
        int stop=p->k.n-(p->merged && j+1<n);
        for(int k=join;k<stop;++k) fflow(nls,x,p->k.t[k]);
    }
}
static int fcost(int nls,const List *l){
    if(!nls) return l->n;
    int count=0;
    for(int i=0;i<l->n;++i) if(l->s[i].op==0) count+=2;
    return count;
}
static int fwork(int nls,const Method *m,int n,int outputs){
    int total=nls?outputs:0; /* one forward transform per energy sample */
    if(m->rk) return total+8*n;
    int last=m->k.n-1, boundaries=0;
    if(last>0 && m->k.s[0].op==m->k.s[last].op)
        boundaries=nls ? 2*(m->k.s[0].op==0) : 1;
    return total+fcost(nls,&m->pre)+n*fcost(nls,&m->k)
           -(n-outputs)*boundaries+outputs*fcost(nls,&m->post);
}
static double fenergy(int nls,const FState *x){
    double H=0;
    if(nls){
        FCpx k[FN]; memcpy(k,x->u,sizeof k); ffft(k,0);
        for(int j=0;j<FN;++j){
            double d=fsq(x->u[j]);
            H+=fk2[j]*fsq(k[j])/FN-d*d;
        }
        H*=0.5*64/FN;
    }else for(int j=0;j<FS;++j) H+=fdot(x->s[j],x->s[(j+1)%FS]);
    return H;
}
static double finvariant(int nls,const FState *x,const FState *x0){
    double a=0,b=0;
    if(nls){
        for(int j=0;j<FN;++j){a+=fsq(x->u[j]); b+=fsq(x0->u[j]);}
        return fabs(a-b)/b;
    }
    for(int j=0;j<FS;++j) a=fmax(a,fabs(fdot(x->s[j],x->s[j])-1));
    return a;
}
static double fphase_error(int nls,const FState *x,const FState *x0,double t){
    if(nls){
        double a=0,b=0;
        for(int j=0;j<FN;++j){
            a+=x->u[j].x*x0->u[j].x; b+=x->u[j].y*x0->u[j].x;
        }
        return fabs(remainder(atan2(b,a)-t/2,2*PI));
    }
    FVec d={0,0,0};
    for(int j=0;j<FS;++j) d=fvecsum(d,fvecsum(x->s[j],fscale(x0->s[j],-1)));
    return sqrt(fdot(d,d));
}
static double freversal(int nls,const Method *m,double h){
    FState init=finit_field(nls), x=init;
    for(int i=0;i<2;++i){
        FPlan p;
        fplan(nls,&p,m,h);
        flist(nls,&x,&p.pre); fblock(nls,&x,m,&p,h,1); flist(nls,&x,&p.post);
        h=-h;
    }
    double e=0;
    if(nls){
        for(int j=0;j<FN;++j) e=fmax(e,hypot(x.u[j].x-init.u[j].x,x.u[j].y-init.u[j].y));
    }else for(int j=0;j<FS;++j){
        FVec d=fvecsum(x.s[j],fscale(init.s[j],-1));
        e=fmax(e,sqrt(fdot(d,d)));
    }
    return e;
}

typedef struct {double ms,maxH,finalH,invar,phase;} FRun;
static const int foutputs[]={100,8};
static const double fhorizon[]={3000,8};
static FRun ftrial(int nls,const Method *m,int n){
    int outputs=foutputs[nls];
    double h=fhorizon[nls]/n;
    FState init=finit_field(nls), x=init;
    double H0=fenergy(nls,&init);
    FRun r={0};
    FPlan p;
    double t0=now();
    fplan(nls,&p,m,h);
    flist(nls,&x,&p.pre);
    for(int k=1;k<=outputs;++k){
        int stop=(int)((long long)n*k/outputs);
        fblock(nls,&x,m,&p,h,stop-(int)((long long)n*(k-1)/outputs));
        FState y=x;
        flist(nls,&y,&p.post);
        r.finalH=(fenergy(nls,&y)-H0)/fabs(H0);
        if(!isfinite(r.finalH)) r.maxH=r.invar=r.phase=INFINITY;
        else{
            r.maxH=fmax(r.maxH,fabs(r.finalH));
            r.invar=fmax(r.invar,finvariant(nls,&y,&init));
            double err=fphase_error(nls,&y,&init,h*stop);
            r.phase=nls ? err : fmax(r.phase,err);
        }
    }
    r.ms=1000*(now()-t0);
    return r;
}
static double fmeasure(FILE *fp,int nls,const Method *m,const char *label,int budget,int n){
    double t[3];
    FRun r;
    for(int k=0;k<3;++k){ r=ftrial(nls,m,n); t[k]=r.ms; }
    double med=fmax(fmin(t[0],t[1]),fmin(t[2],fmax(t[0],t[1])));
    double h=fhorizon[nls]/n;
    fprintf(fp,"%s,%s,%d,%d,%.17g,%d,%.9g,%.17g,%.17g,%.17g,%.17g,%.17g,%.9g,%.9g,%.9g\n",
        m->name,label,budget,n,h,fwork(nls,m,n,foutputs[nls]),med,r.maxH,r.finalH,
        r.invar,r.phase,freversal(nls,m,h),t[0],t[1],t[2]);
    fflush(fp);
    return med;
}
/* Separate precision witness, without projection or any timing claims. */
typedef struct {long double x,y,z;} FX;
static FX fxcross(FX a,FX b){
    return (FX){a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};
}
static FX fxsum(FX a,FX b,long double w){
    return (FX){a.x+w*b.x,a.y+w*b.y,a.z+w*b.z};
}
static long double fxnorm2(FX a){return a.x*a.x+a.y*a.y+a.z*a.z;}
static void fxapply(FX *s,const List *l,long double h){
    for(int i=0;i<l->n;++i) for(int j=l->s[i].op;j<FS;j+=2){
        int k=(j+1)%FS;
        FX m=fxsum(s[j],s[k],1);
        long double r=sqrtl(fxnorm2(m));
        if(r==0) continue;
        long double u=r*h*l->s[i].c, a=sinl(u)/r, b=sinl(u/2)/r;
        FX v=fxcross(m,s[j]);
        FX delta=fxsum(fxsum((FX){0,0,0},v,a),fxcross(m,v),2*b*b);
        s[j]=fxsum(s[j],delta,1);
        s[k]=fxsum(s[k],delta,-1);
    }
}
static void fextended(FILE *fp,const Method *m){
    FX s[FS],q[FS];
    for(int j=0;j<FS;++j){
        long double a=0.35L*j+0.14L*j*j,z=0.6L*sinl(2.3L*j)-0.2L,r=sqrtl(1-z*z);
        s[j]=(FX){r*cosl(a),r*sinl(a),z};
    }
    long double worst=0,h=0.03L;
    fxapply(s,&m->pre,h);
    for(int k=1;k<=100000;++k){
        fxapply(s,&m->k,h);
        if(k%1000==0){
            memcpy(q,s,sizeof q); fxapply(q,&m->post,h);
            for(int j=0;j<FS;++j) worst=fmaxl(worst,fabsl(fxnorm2(q[j])-1));
        }
    }
    fprintf(fp,"%s,%d,100000,%.19Lg,%.9Lg\n",m->name,LDBL_MANT_DIG,worst,worst/DBL_EPSILON);
}
static int fsteps(int nls,const Method *m,int budget){
    int obs=foutputs[nls],base=fwork(nls,m,obs,obs);
    int n=obs+(budget-base)/(fwork(nls,m,obs+1,obs)-base);
    if(n<obs) abort();
    return n;
}
static int fcalibrate(int nls,int n,int ms,double measured){
    return (int)fmin(5000000,fmax(foutputs[nls],round(n*ms/measured)));
}
static void fields(void){
    fsetup();
    Method m[20];
    int count=methods(m,0);
    const Method *lf=NULL;
    FILE *ex=fopen("spin_extended.csv","w");
    if(!ex){perror("spin_extended.csv"); exit(EXIT_FAILURE);}
    fprintf(ex,"method,mantissa_bits,steps,max_invariant,binary64_eps\n");
    for(int nls=0;nls<2;++nls){
        FILE *fp=fopen(nls?"nls.csv":"spin.csv","w");
        if(!fp){perror("field benchmark"); exit(EXIT_FAILURE);}
        fprintf(fp,"method,series,budget,steps,h,work,ms,max_rel_H,final_rel_H,max_invariant,phase,reverse,t1_ms,t2_ms,t3_ms\n");
        int target=nls?25:40;
        for(int i=0;i<count;++i){
            const Method *a=&m[i];
            if(!strcmp(a->name,"LF")) lf=a;
            if(!nls) fmeasure(fp,nls,a,"long",100000,100000);
            int estimate=0;
            for(int level=0;level<3;++level){
                int budget=(nls?3072:240000)<<level;
                int n=fsteps(nls,a,budget);
                double ms=fmeasure(fp,nls,a,"work",budget,n);
                if(level==1) estimate=fcalibrate(nls,n,target,ms);
                if(nls&&a->pre.n){
                    char label[64]; snprintf(label,sizeof label,"pair_%s",a->name);
                    int work=fwork(nls,a,n,foutputs[nls]);
                    if(!lf) abort();
                    int ref=fsteps(nls,lf,work);
                    if(fwork(nls,lf,ref,foutputs[nls])!=work) abort();
                    fmeasure(fp,nls,lf,label,budget,ref);
                }
            }
            double pilot=ftrial(nls,a,estimate).ms;
            fmeasure(fp,nls,a,"wall",target,fcalibrate(nls,estimate,target,pilot));
            if(!nls&&a->pre.n) fextended(ex,a);
        }
        if(fclose(fp)) abort();
    }
    if(fclose(ex)) abort();
}
#endif
