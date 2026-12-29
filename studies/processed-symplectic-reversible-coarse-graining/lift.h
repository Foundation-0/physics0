/* N1 Kepler implementation of a radial cotangent lift. The physical readout
   Q=(1+d/r^3)q has radial Jacobian 1-2d/r^3, transverse 1+d/r^3. */
static Orbit radial(Orbit s,double d,int encode){
    double R=hypot(s.x,s.y),r=R;
    if(encode)for(int i=0;i<6;i++)
        r-=(r+d/(r*r)-R)/(1-2*d/(r*r*r));
    double a=d/(r*r*r),t=1+a,b=1-2*a;
    if(!(b>0)|| (encode&&fabs(r*t-R)>1e-14*R)) abort();
    double pr=(s.x*s.u+s.y*s.v)/(R*R),tr=encode?t:1/t;
    double mul=pr*((encode?b:1/b)-tr),k=encode?1/t:t;
    return (Orbit){s.x*k,s.y*k,tr*s.u+mul*s.x,tr*s.v+mul*s.y};
}
static double liftrun(FILE *fp,double e,int n,int target){
    double h=2*PI/n,d=h*h/24,L=sqrt((1-e)*(1+e));
    Orbit init={-1-e,0,0,-L/(1+e)};
    double er=0,ej=0,pa=0,pm=0,aps=0,ma=0,fin=0;
    double t0=now();
    Orbit z=radial(init,d,1);
    for(int i=0;i<10000;i++){
        for(int k=0;k<n;k++){
            z.x+=h*.5*z.u; z.y+=h*.5*z.v;
            double r2=z.x*z.x+z.y*z.y,F=1/(r2*sqrt(r2)),f=-h*F*(1+4*d*F);
            z.u+=f*z.x; z.v+=f*z.y;
            z.x+=h*.5*z.u; z.y+=h*.5*z.v;
            /* Components of the decoded velocity in the radial frame. */
            r2=z.x*z.x+z.y*z.y;
            double r=sqrt(r2),a=d/(r2*r),J=z.x*z.v-z.y*z.u;
            double v=(z.x*z.u+z.y*z.v)/(r*(1-2*a)),w=J/(r*(1+a));
            fin=1+v*v+w*w-2/(r*(1+a));
            if(!(a<.5) || !isfinite(fin)) abort();
            er=fmax(er,fabs(fin)); ej=fmax(ej,fabs(J/L-1));
        }
        Orbit w=radial(z,d,0);
        double r=hypot(w.x,w.y), J=w.x*w.v-w.y*w.u;
        double p=atan2(-J*w.u-w.y/r,J*w.v-w.x/r);
        double es=(w.x*w.u+w.y*w.v)*sqrt(1-fin);
        double a=atan2(es,1-r*(1-fin))-es-PI;
        aps+=remainder(p-pa,2*PI); pa=p; ma+=remainder(a-pm,2*PI); pm=a;
    }
    double ms=1e3*(now()-t0);
    Method methods_all[20]; methods(methods_all,1);
    Orbit x=init;
    for(int sign=1;sign>=-1;sign-=2){
        x=radial(x,d,1); x=omap(x,&methods_all[8].k,sign*h); x=radial(x,d,0);
    }
    double rev=fmax(hypot(x.x-init.x,x.y-init.y),hypot(x.u-init.u,x.v-init.v));
    fprintf(fp,"%.2f,Lift4,%s,%d,%d,10000,10000,1,1,%lld,0,%.9f,%.9f,%.12g,%.12g,%.12g,%.12g,%.12g,%.8g\n",
        e,target?"wall":"work",target?target:n,n,10000LL*n,ms,ms/10,er,fin,ej,aps,ma,rev);
    fflush(fp); return ms;
}
static void lift(void){
    FILE *fp=fopen("lift.csv","w");if(!fp)abort();
    fprintf(fp,"e,method,series,budget,steps_per_orbit,nominal,done,force,grad,observations,extra_force,ms,us_per_orbit,max_rel_H,final_rel_H,max_rel_L,apsis,mean_anomaly,reverse\n");
    for(int i=0;i<3;i++){
        double e=(double[]){.5,.9,.99}[i];
        int n=(int[]){256,3072,98304}[i],target=(int[]){140,1500,28000}[i];
        double ms=liftrun(fp,e,n,0);
        liftrun(fp,e,(int)fmax(32,round(n*(double)target/ms)),target);
    }
    fclose(fp);
}
/* Fixed counts used for the observed 0.5 / 0.9 wall samples, in reverse
   order on the second pass. No re-tuning or substitution in the main set. */
static void repeat_gravity(void){
    Method m[20]; methods(m,1);
    FILE *f=fopen("repeats.csv","w"); if(!f) abort();
    fprintf(f,"e,method,series,budget,steps_per_orbit,nominal,done,force,grad,observations,extra_force,ms,us_per_orbit,max_rel_H,final_rel_H,max_rel_L,apsis,mean_anomaly,reverse\n");
    int counts[2][5]={{239,118,70,237,553},{2429,1167,690,2559,6185}};
    int idx[4]={2,5,6,8};
    for(int q=0;q<2;++q) for(int pass=0;pass<3;pass++) for(int j=0;j<5;j++){
        int k=pass==1?4-j:j,n=counts[q][k],target=q?1500:140;
        double e=q?.9:.5;
        if(k==4) liftrun(f,e,n,target);
        else orbit_run(f,&m[idx[k]],e,n,10000,target,"wall");
    }
    fclose(f);
}
