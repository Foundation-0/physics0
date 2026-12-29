/* Spatial convergence control for fields.h, built at three grid sizes. */
#define _POSIX_C_SOURCE 200809L
#include "common.h"
#include "fields.h"
int main(void){
    (void)fields;
    fsetup();
    FState u=finit_field(1),du;
    frhs(1,&u,&du);
    double norm=0,res=0;
    for(int j=0;j<FN;++j){
        norm+=fsq(u.u[j]);
        res+=fsq((FCpx){du.u[j].x,du.u[j].y-u.u[j].x/2});
    }
    double defect=sqrt(res/norm);
    Method m[20];
    int count=methods(m,0);
    for(int i=0;i<count;++i){
        if(strcmp(m[i].name,"Y6")&&strcmp(m[i].name,"PRK10")&&strcmp(m[i].name,"P6")) continue;
        for(int n=256;n<=2048;n*=2){
            double h=fhorizon[1]/n;
            FPlan p;
            fplan(1,&p,&m[i],h);
            FState x=u;
            flist(1,&x,&p.pre);
            for(int k=0;k<foutputs[1];++k) fblock(1,&x,&m[i],&p,h,n/foutputs[1]);
            flist(1,&x,&p.post);
            double a=0,b=0,q=0;
            for(int j=0;j<FN;++j){
                a+=x.u[j].x*u.u[j].x; b+=x.u[j].y*u.u[j].x;
                q+=fsq(x.u[j]);
            }
            double phase=remainder(atan2(b,a)-fhorizon[1]/2,2*PI);
            if(!isfinite(phase)||!isfinite(q)||!isfinite(defect)) return EXIT_FAILURE;
            printf("%d,%s,%d,%.17g,%.17g,%.17g\n",
                FN,m[i].name,n,defect,phase,(q-norm)/norm/(sqrt(q/norm)+1));
        }
    }
    return 0;
}
