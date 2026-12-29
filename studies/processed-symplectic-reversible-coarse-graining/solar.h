/* Sun plus five outer planets, in AU, days, solar masses. */
enum { NB=6 };
typedef struct { double x[NB][3]; } Block;
typedef struct { Block q,v; } Solar;
static const double G=.000295912208286;
static const double mass[NB]={1.00000597682,.000954786104043,.000285583733151,
    .0000437273164546,.0000517759138449,1./130000000};
static Solar ss_initial(void){
    Solar z={.q.x={{0},{-3.5023653,-3.8169847,-1.5507963},{9.0755314,-3.0458353,-1.6483708},
            {8.3101420,-16.2901086,-7.2521278},{11.4707666,-25.7294829,-10.8169456},
            {-15.5387357,-25.2225594,-3.1902382}},
         .v.x={{0},{.00565429,-.00412490,-.00190589},{.00168318,.00483525,.00192462},
            {.00354178,.00137102,.00055029},{.00288930,.00114527,.00039677},
            {.00276725,-.00170702,-.00136504}}};
    double m=0,q[3]={0},v[3]={0};
    for(int i=0;i<NB;i++){
        m+=mass[i];
        for(int d=0;d<3;d++){
            q[d]+=z.q.x[i][d]*mass[i]; v[d]+=z.v.x[i][d]*mass[i];
        }
    }
    for(int i=0;i<NB;i++) for(int d=0;d<3;d++){
        z.q.x[i][d]-=q[d]/m; z.v.x[i][d]-=v[d]/m;
    }
    return z;
}
static void update(Block *z, double a, const Block *w){
    for(int i=0;i<NB;i++) for(int d=0;d<3;d++) z->x[i][d]+=a*w->x[i][d];
}
static Block accel(const Block *q,const Block *a){
    Block z={0};
    for(int i=1;i<NB;i++) for(int j=0;j<i;j++){
        double x[3],r=0;
        for(int d=0;d<3;d++){ x[d]=q->x[j][d]-q->x[i][d]; r+=x[d]*x[d]; }
        if(a){
            double dot=0;
            for(int d=0;d<3;d++) dot+=x[d]*(a->x[j][d]-a->x[i][d]);
            for(int d=0;d<3;d++) x[d]=a->x[j][d]-a->x[i][d]-3*dot/r*x[d];
        }
        double scale=G/(r*sqrt(r));
        for(int d=0;d<3;d++){
            z.x[i][d]+=mass[j]*(scale*x[d]); z.x[j][d]-=mass[i]*(scale*x[d]);
        }
    }
    return z;
}
static void ssplit(Solar *z,const List *l,double h){
    for(int i=0;i<l->n;i++){
        Stage a=l->s[i];
        if(a.op){
            Block f=accel(&z->q,NULL);
            update(&z->v,h*a.c,&f);
            if(a.g){
                Block b=accel(&z->q,&f);
                update(&z->v,2*a.g*h*h*h,&b);
            }
        }else update(&z->q,h*a.c,&z->v);
    }
}
static Solar ssadd(Solar z, double a,const Solar *w){
    update(&z.q,a,&w->q); update(&z.v,a,&w->v);
    return z;
}
static Solar ssrhs(Solar z){return (Solar){z.v,accel(&z.q,NULL)};}
static void ssstep(Solar *z,const Method *m,double h){
    if(!m->rk){ssplit(z,&m->k,h);return;}
    Solar k=ssrhs(*z),l=ssrhs(ssadd(*z,h/2,&k)),u=ssrhs(ssadd(*z,h/2,&l)),v=ssrhs(ssadd(*z,h,&u));
    k=ssadd(ssadd(ssadd(k,2,&l),2,&u),1,&v);
    *z=ssadd(*z,h/6,&k);
}
static double ssread(const Solar *z,double *j0){
    double en=0;
    for(int i=0;i<NB;++i){
        const double *q=z->q.x[i],*v=z->v.x[i];
        for(int k=0;k<3;k++){
            int a=(k+1)%3,b=(k+2)%3;
            en+=.5*mass[i]*v[k]*v[k];
            j0[k]+=mass[i]*(q[a]*v[b]-q[b]*v[a]);
        }
        for(int j=0;j<i;j++){
            double r=0;
            for(int k=0;k<3;k++){double d=q[k]-z->q.x[j][k];r+=d*d;}
            en-=G*mass[i]*mass[j]/sqrt(r);
        }
    }
    return en;
}
static double ssangle(const Solar *z){
    return atan2(z->q.x[1][1]-z->q.x[0][1],z->q.x[1][0]-z->q.x[0][0]);
}
static double ssrun(FILE *f,const Method *m,int n,const char *series,int budget,double reference,double *angle){
    double h=36525000./n;
    Solar z=ss_initial(),t=z;
    double j0[3]={0},en=ssread(&z,j0),maxE=0,maxJ=0,err=0;
    int outputs=10000;
    double start=now();
    ssplit(&z,&m->pre,h);
    for(int k=1,step=0;k<=outputs;k++){
        int bound=(int)(((long long)n*k)/outputs);
        for(;step<bound;step++) ssstep(&z,m,h);
        t=z; ssplit(&t,&m->post,h);
        double j[3]={0},r=0,s=0;
        err=(ssread(&t,j)-en)/fabs(en);
        for(int d=0;d<3;d++){r+=(j[d]-j0[d])*(j[d]-j0[d]);s+=j0[d]*j0[d];}
        if(!isfinite(err)||!isfinite(r)) abort();
        maxE=fmax(maxE,fabs(err)); maxJ=fmax(maxJ,sqrt(r/s));
    }
    double ms=(now()-start)*1e3;
    *angle=ssangle(&t);
    int nf=m->rk?4:count_op(&m->k,0),ng=count_op(&m->k,1);
    Solar a=ss_initial(),b=a;
    for(int k=1;k>=-1;k-=2){
        ssplit(&b,&m->pre,h); ssstep(&b,m,k*h); ssplit(&b,&m->post,h);
    }
    double rev=0;
    for(int i=0;i<NB;++i)for(int d=0;d<3;d++){
        rev=fmax(rev,fabs(b.q.x[i][d]-a.q.x[i][d]));
        rev=fmax(rev,fabs(b.v.x[i][d]-a.v.x[i][d]));
    }
    if(f){
        fprintf(f,"%s,%s,%d,%d,%.12g,%d,%d,%d,%.9f,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g\n",
            m->name,series,budget,n,h,nf,ng,(outputs+1)*count_op(&m->post,0),ms,maxE,err,maxJ,*angle,
            fabs(remainder(*angle-reference,2*PI)),rev);
        fflush(f);
    }
    return ms;
}
static void solar(void){
    Method m[20];int n=methods(m,1);
    FILE *fp=fopen("solar.csv","w"); if(!fp) abort();
    fprintf(fp,"method,series,budget,steps,h,force,grad,extra_force,ms,max_rel_H,final_rel_H,max_rel_L,angle,phase,reverse\n");
    double ref,ang;
    if(strcmp(m[6].name,"BM11")) abort();
    ssrun(NULL,m+6,3000000,"ref",0,0,&ref);
    ssrun(fp,m+6,1500000,"ref",0,ref,&ang);
    ssrun(fp,m+3,3000000,"ref",0,ref,&ang);
    for(int i=0;i<n;i++){
        int nf=m[i].rk?4:count_op(&m[i].k,0);
        int pre=(10000+1)*count_op(&m[i].pre,0);
        int steps=0;
        for(int budget=1200000;budget<=4800000;budget*=2){
            int count=(budget-pre)/nf;
            double ms=ssrun(fp,m+i,count,"work",budget,ref,&ang);
            if(budget==2400000) steps=(int)fmax(15000,round(count*350./ms));
        }
        ssrun(fp,m+i,steps,"wall",350,ref,&ang);
    }
    fclose(fp);
    printf("Solar BM11 3000000 steps Jupiter xy longitude (rad) %.17g\n",ref);
}
