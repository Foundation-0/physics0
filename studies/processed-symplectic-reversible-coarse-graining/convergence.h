/* Binary64 short-time C checks using the actual benchmark stages and right hand sides. */
static int csolution(int model, const Method *m, int n, double *out){
    int i=0;
    if(!model){
        double h=.35/n;
        Orbit z={.75,0,0,sqrt(5./3)};
        z=omap(z,&m->pre,h);
        for(int j=0;j<n;j++) z=omap(z,&m->k,h);
        z=omap(z,&m->post,h);
        out[i++]=z.x; out[i++]=z.y; out[i++]=z.u; out[i++]=z.v;
    }else if(model==1){
        Solar a=ss_initial();
        double h=800./n;
        ssplit(&a,&m->pre,h);
        for(int j=0;j<n;j++) ssstep(&a,m,h);
        ssplit(&a,&m->post,h);
        for(int j=0;j<NB;j++) for(int d=0;d<3;d++){
            out[i++]=a.q.x[j][d]; out[i++]=a.v.x[j][d];
        }
    }else {
        int nl=model==3;
        FState x=finit_field(nl);
        FPlan p;
        double h=(nl?.5:1.)/n;
        fplan(nl,&p,m,h);
        flist(nl,&x,&p.pre); fblock(nl,&x,m,&p,h,n); flist(nl,&x,&p.post);
        if(nl)for(int j=0;j<FN;j++){
            out[i++]=x.u[j].x; out[i++]=x.u[j].y;
        }else for(int j=0;j<FS;j++){
            out[i++]=x.s[j].x; out[i++]=x.s[j].y; out[i++]=x.s[j].z;
        }
    }
    return i;
}
static void convergence(void){
    fsetup();
    FILE *fp=fopen("convergence.csv","w"); if(!fp) abort();
    fprintf(fp,"model,method,steps,max_difference,log2_ratio\n");
    for(int q=0;q<4;q++){
        const char *label[]={"Kepler","Solar","Spin","NLS"};
        Method m[20]; int nm=methods(m,q<2);
        for(int i=nm-3;i<nm;++i){
            double old[2*FN+64],cur[2*FN+64],last=0;
            csolution(q,m+i,4,old);
            for(int n=8;n<=128;n*=2){
                int size=csolution(q,m+i,n,cur);
                double r=0;
                for(int j=0;j<size;j++){
                    r=fmax(r,fabs(old[j]-cur[j])); old[j]=cur[j];
                }
                fprintf(fp,"%s,%s,%d,%.12g,",label[q],m[i].name,n,r);
                if(n>8) fprintf(fp,"%.8g",log2(last/r));
                fputc('\n',fp);
                last=r;
            }
        }
    }
    fclose(fp);
}
