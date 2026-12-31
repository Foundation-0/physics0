/* Direct fixed physical time, G M = a = 1, start at apocenter. */
typedef struct {double x,y,u,v;} Orbit;
static Orbit oplus(Orbit z,double t,Orbit k){
    return (Orbit){z.x+t*k.x,z.y+t*k.y,z.u+t*k.u,z.v+t*k.v};
}
static Orbit ode(Orbit z){
    double r=z.x*z.x+z.y*z.y, a=-1/(r*sqrt(r));
    return (Orbit){z.u,z.v,z.x*a,z.y*a};
}
static Orbit ork(Orbit z,double h){
    Orbit k=ode(z),l=ode(oplus(z,h/2,k)),m=ode(oplus(z,h/2,l)),n=ode(oplus(z,h,m));
    return oplus(z,h/6,oplus(oplus(oplus(k,2,l),2,m),1,n));
}
static Orbit omap(Orbit z,const List *l,double h){
    for(int j=0;j<l->n;j++){
        Stage s=l->s[j];
        if(!s.op){z.x+=h*s.c*z.u; z.y+=h*s.c*z.v;}
        else {
            double r=z.x*z.x+z.y*z.y,f=1/(r*sqrt(r));
            double b=-h*f*(s.g==0?s.c:s.c+4*s.g*h*h*f);
            z.u+=b*z.x; z.v+=b*z.y;
        }
    }
    return z;
}
static int count_op(const List *k,int grad){
    int n=0;
    for(int i=0;i<k->n;++i) n+=grad?k->s[i].g!=0:k->s[i].op;
    return n;
}
static double oround(Orbit z,const Method *m,double h){
    Orbit w=z;
    for(int i=1;i>=-1;i-=2){
        w=omap(w,&m->pre,h);
        w=m->rk?ork(w,i*h):omap(w,&m->k,i*h);
        w=omap(w,&m->post,h);
    }
    return fmax(fmax(fabs(z.x-w.x),fabs(z.y-w.y)),fmax(fabs(z.u-w.u),fabs(z.v-w.v)));
}
static double orbit_run(FILE *out,const Method *m,double e,int n,int norb,int budget,const char *series){
    if(n<=0||norb<=0) abort();
    double h=2*PI/n, L=sqrt((1-e)*(1+e)), err=0,el=0,aps=0,pa=0,ma=0,pm=0,final=0;
    Orbit initial={-1-e,0,0,-L/(1+e)},z=initial;
    int done=0;
    long long obs=0;
    double t0=now();
    z=omap(z,&m->pre,h);
    for(int o=0;o<norb;o++){
        Orbit w=z;
        for(int j=0;j<n;j++){
            z=m->rk?ork(z,h):omap(z,&m->k,h);
            if(e>.95 && (j&63)!=0 && j+1<n && z.x*z.x+z.y*z.y>.0025) continue;
            w=omap(z,&m->post,h); ++obs;
            double r=sqrt(w.x*w.x+w.y*w.y),v2=w.u*w.u+w.v*w.v;
            final=1+v2-2/r;
            err=fmax(err,fabs(final));
            el=fmax(el,fabs((w.x*w.v-w.y*w.u)/L-1));
            if(!isfinite(final)||fabs(final)>2.) goto failure;
        }
        double r=sqrt(w.x*w.x+w.y*w.y), J=w.x*w.v-w.y*w.u;
        double p=atan2(-J*w.u-w.y/r,J*w.v-w.x/r);
        double es=(w.x*w.u+w.y*w.v)*sqrt(fmax(0.,1-final));
        double a=atan2(es,1-r*(1-final))-es-PI;
        aps+=remainder(p-pa,2*PI); pa=p;
        ma+=remainder(a-pm,2*PI); pm=a;
        ++done;
    }
failure:;
    double ms=(now()-t0)*1e3;
    int nf=m->rk?4:count_op(&m->k,0),ng=count_op(&m->k,1);
    fprintf(out,"%.2f,%s,%s,%d,%d,%d,%d,%d,%d,%lld,%lld,%.9f,%.9f,%.12g,%.12g,%.12g,%.12g,%.12g,%.8g\n",
       e,m->name,series,budget,n,norb,done,nf,ng,obs,(obs+1)*count_op(&m->post,0),ms,done==norb?ms*1000/norb:NAN,
       err,final,el,aps,ma,oround(initial,m,h));
    fflush(out);
    return done==norb?ms:0;
}
static void kepler(int trials){
    Method m[20]; int nm=methods(m,1);
    FILE *out=fopen(trials?"pilot.csv":"kepler.csv","w");
    if(!out) abort();
    fprintf(out,"e,method,series,budget,steps_per_orbit,nominal,done,force,grad,observations,extra_force,ms,us_per_orbit,max_rel_H,final_rel_H,max_rel_L,apsis,mean_anomaly,reverse\n");
    for(int i=0;i<3;i++){
        double e=(double[]){.5,.9,.99}[i];
        int base=(int[]){256,3072,98304}[i];
        for(int k=0;k<nm;k++){
            int f=m[k].rk?4:count_op(&m[k].k,0);
            int n=(base+f/2)/f;
            int no=trials?20:10000;
            double elapsed=orbit_run(out,m+k,e,n,no,base,"work");
            if(i==2) continue;
            orbit_run(out,m+k,e,2*n,no,2*base,"work");
            orbit_run(out,m+k,e,(n+1)/2,no,base/2,"work");
            double target=(i==0?140.:1500.)*no/10000.;
            if(elapsed==0) elapsed=(i==0?27.:350.)*no/10000.;
            if(elapsed>0){
                int wall=(int)round(n*target/elapsed);
                orbit_run(out,m+k,e,wall<8?8:wall,no,(int)round(target),"wall");
            }
        }
    }
    fclose(out);
}
/* A separate common-time target at e=.99, with a short calibration per method. */
static void eccentric(void){
    Method m[20]; int nm=methods(m,1);
    FILE *out=fopen("eccentric.csv","w"); if(!out) abort();
    fprintf(out,"e,method,series,budget,steps_per_orbit,nominal,done,force,grad,observations,extra_force,ms,us_per_orbit,max_rel_H,final_rel_H,max_rel_L,apsis,mean_anomaly,reverse\n");
    for(int i=0;i<nm;i++){
        int f=m[i].rk?4:count_op(&m[i].k,0);
        int n=120000/f;
        double best=1e9;
        for(int j=0;j<3;j++){
            double t=orbit_run(out,m+i,.99,n,32,120000,"calibrate");
            if(t>0) best=fmin(best,t);
        }
        int target=28000;
        int steps=(best<1e9)?(int)round((double)n*target*.0032/best):n;
        orbit_run(out,m+i,.99,steps,10000,target,"wall");
    }
    fclose(out);
}
/* Extra refinement for two methods which failed on the high-e work grid. */
static void refine(void){
    Method m[20]; int nm=methods(m,1);
    FILE *fp=fopen("refine.csv","w"); if(!fp) abort();
    fprintf(fp,"e,method,series,budget,steps_per_orbit,nominal,done,force,grad,observations,extra_force,ms,us_per_orbit,max_rel_H,final_rel_H,max_rel_L,apsis,mean_anomaly,reverse\n");
    orbit_run(fp,m,.99,120000,10000,480000,"refine");
    orbit_run(fp,m+nm-1,.99,14000,10000,266000,"refine");
    fclose(fp);
}
