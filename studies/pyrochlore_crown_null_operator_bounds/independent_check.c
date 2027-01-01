/* Independent exact check, sharing no code or basis choice with verify_crown.py.
   - operator cover: explicit expansion on a 12x12x12 coordinate torus (432 spins), every image, every displacement
   - blocks: SAME theorem, different vectors (E uses the refl=-1 partner row, built orbit by orbit)
   - positivity: integer Schur complements in __int128 with a diagonal shift dominating all rounding
   No floating point anywhere.  cc -O3 -march=native -fopenmp; usage: indep cert.txt */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef int64_t i64; typedef __int128 i128;
#define DIE(m) do{printf("REJECT %s\n",m);exit(1);}while(0)
static int n,st[20][3],nt; static i64 D,L; static int have; static struct{int k,a,b,c,d;i64 w;} t[20000];
static int md(int a,int m){a%=m;return a<0?a+m:a;}
static int lat(const int*p){ /* pyrochlore: p mod 4 = 2u+v with u,v in the even-weight set */
  int v[3],u[3];for(int i=0;i<3;i++){v[i]=md(p[i],2);u[i]=(md(p[i],4)-v[i])/2;}
  return (v[0]^v[1]^v[2])==0&&(u[0]^u[1]^u[2])==0;}
static void rd(const char*f){FILE*h=fopen(f,"r");if(!h)DIE("open");char s[400];while(fgets(s,400,h)){if(s[0]=='#'||s[0]=='\n')continue;long long a[6];char x;
  if(sscanf(s,"D %lld %c",a,&x)==1){if(have&1)DIE("parse");have|=1;D=a[0];}else if(sscanf(s,"L %lld %c",a,&x)==1){if(have&2)DIE("parse");have|=2;L=a[0];}
  else if(sscanf(s,"site %lld %lld %lld %lld %c",a,a+1,a+2,a+3,&x)==4){if(a[0]!=n||n>=20)DIE("parse");for(int i=0;i<3;i++)st[n][i]=a[i+1];n++;}
  else if(sscanf(s,"b %lld %lld %lld %c",a,a+1,a+2,&x)==3){if(nt>=20000||a[0]<0||a[0]>=a[1]||a[1]>=n)DIE("parse");t[nt].k=2;t[nt].a=a[0];t[nt].b=a[1];t[nt++].w=a[2];}
  else if(sscanf(s,"q %lld %lld %lld %lld %lld %c",a,a+1,a+2,a+3,a+4,&x)==5){if(nt>=20000||a[0]<0||a[2]<0||a[0]>=a[1]||a[2]>=a[3]||a[1]>=n||a[3]>=n||a[0]==a[2]||a[0]==a[3]||a[1]==a[2]||a[1]==a[3])DIE("parse");
    t[nt].k=4;t[nt].a=a[0];t[nt].b=a[1];t[nt].c=a[2];t[nt].d=a[3];t[nt++].w=a[4];}
  else DIE("parse");} fclose(h); if(have!=3||D<=0||D>(1LL<<33)||n!=18)DIE("parse"); for(int i=0;i<nt;i++)if(llabs(t[i].w)>(1LL<<36))DIE("parse range");if(llabs(L)>(1LL<<36))DIE("parse range");i64 tt=4*llabs(L);for(int i=0;i<nt;i++)tt+=4*llabs(t[i].w);if(tt>(1LL<<44))DIE("parse range");}
#define S 12
static int sid[S][S][S],co[432][3];
static int P6[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
static int ops[48][7],nop;
static void geo(int o,const int*p,int*q){for(int i=0;i<3;i++)q[i]=ops[o][3+i]*p[ops[o][i]];for(int i=0;i<3;i++)q[i]+=0;}
static int sh[48][3];
#define HB 24
static uint64_t *HK; static i64*HV; static void add(uint64_t k,i64 w){uint64_t h=(k*0x9E3779B97F4A7C15ULL)>>(64-HB);while(HK[h]&&HK[h]!=k+1)h=(h+1)&((1<<HB)-1);HK[h]=k+1;HV[h]+=w;}
static int nG,GR[64][18];
static void cover(void){int N=0;memset(sid,-1,sizeof sid);for(int x=0;x<S;x++)for(int y=0;y<S;y++)for(int z=0;z<S;z++){int p[3]={x,y,z};if(lat(p)){sid[x][y][z]=N;memcpy(co[N++],p,12);}}if(N!=432)DIE("torus");
  for(int i=0;i<n;i++){if(!lat(st[i]))DIE("site off lattice");for(int j=0;j<n;j++){if(j!=i&&!memcmp(st[i],st[j],12))DIE("repeated site");for(int k=0;k<3;k++)if(abs(st[i][k]-st[j][k])>=S/2)DIE("aliasing");}}
  for(int p=0;p<6;p++)for(int s=0;s<8;s++){for(int i=0;i<3;i++){ops[nop][i]=P6[p][i];ops[nop][3+i]=s>>i&1?-1:1;}int ok=0;for(int a=0;a<64&&!ok;a++){int w[3]={a&3,a>>2&3,a>>4};ok=1;for(int q=0;q<432&&ok;q++){int r[3];geo(nop,co[q],r);for(int i=0;i<3;i++)r[i]+=w[i];ok=lat(r);}if(ok)memcpy(sh[nop],w,12);}if(!ok)DIE("op");nop++;}
  HK=calloc(1<<HB,8);HV=calloc(1<<HB,8);long img=0;
  /* fcc translations of the torus; keep only images containing site 0 of the torus in some position to limit storage:
     by translation invariance of the sum it is enough to collect terms whose smallest-index spin lies in the 4 spins of one primitive cell */
  int prim[4]={sid[0][0][0],sid[0][1][1],sid[1][0][1],sid[1][1][0]};char isp[432]={0};for(int i=0;i<4;i++)isp[prim[i]]=1;
  for(int o=0;o<48;o++)for(int x=0;x<S;x+=2)for(int y=0;y<S;y+=2)for(int z=0;z<S;z+=2){if(((x+y+z)/2)&1)continue;img++;int m[18];for(int i=0;i<n;i++){int r[3];geo(o,st[i],r);m[i]=sid[md(r[0]+sh[o][0]+x,S)][md(r[1]+sh[o][1]+y,S)][md(r[2]+sh[o][2]+z,S)];if(m[i]<0)DIE("image");}
    for(int e=0;e<nt;e++){uint64_t k;int a=m[t[e].a],b=m[t[e].b];if(a>b){int q=a;a=b;b=q;}if(t[e].k==2){if(!isp[a]&&!isp[b])continue;k=a*432ull+b;}else{int c=m[t[e].c],d=m[t[e].d];if(!isp[a]&&!isp[b]&&!isp[c]&&!isp[d])continue;if(c>d){int q=c;c=d;d=q;}uint64_t u=a*432ull+b,v=c*432ull+d;if(u>v){uint64_t q=u;u=v;v=q;}k=(1ull<<40)+u*(432ull*432)+v;}add(k,t[e].w);}}
  if(img!=48*108)DIE("images");long nn=0,z=0;for(long h=0;h<1<<HB;h++)if(HK[h]){uint64_t k=HK[h]-1;if(k<(1ull<<40)){int a=k/432,b=k%432,q=0;for(int i=0;i<3;i++){int d=md(co[a][i]-co[b][i],S);if(d>S/2)d=S-d;q+=d*d;}if(q==2){if(HV[h]*4!=48*D)DIE("cover: bond coefficient");nn++;continue;}}if(HV[h])DIE("cover: residual");z++;}
  /* bonds touching the 4 primitive spins: each has 6 neighbours, 6 bonds are internal to the cell */
  if(nn!=18)DIE("cover: bond count");free(HK);free(HV);printf("cover torus 432 spins: %ld bonds =1, %ld other terms =0\n",nn,z);
  /* site group */
  for(int o=0;o<48;o++)for(int j=0;j<n;j++){int r0[3],tr[3];geo(o,st[0],r0);for(int i=0;i<3;i++)tr[i]=st[j][i]-r0[i];int ok=1,g[18];for(int i=0;i<n&&ok;i++){int r[3];geo(o,st[i],r);int f=-1;for(int q=0;q<n;q++)if(r[0]+tr[0]==st[q][0]&&r[1]+tr[1]==st[q][1]&&r[2]+tr[2]==st[q][2])f=q;g[i]=f;ok=f>=0;}if(ok){memcpy(GR[nG++],g,sizeof g);}}
  if(nG!=12)DIE("group order");}
/* term invariance: K must have equal weights along group images */
static i64 tw(int k,int a,int b,int c,int d){static i64*T2=0;static i64*T4=0;if(!T2){T2=calloc(324,8);T4=calloc(324*324,8);for(int e=0;e<nt;e++){if(t[e].k==2){if(T2[t[e].a*18+t[e].b])DIE("duplicate term");T2[t[e].a*18+t[e].b]=t[e].w;}else{int u=t[e].a*18+t[e].b,v=t[e].c*18+t[e].d;if(T4[u*324+v]||T4[v*324+u])DIE("duplicate term");T4[u*324+v]=T4[v*324+u]=t[e].w;}}}
  if(a>b){int q=a;a=b;b=q;}if(k==2)return T2[a*18+b];if(c>d){int q=c;c=d;d=q;}return T4[(a*18+b)*324+c*18+d];}
static int B[48620],nB,*IX;
static int img(const int*g,int m){int r=0;for(int i=0;i<n;i++)if(m>>i&1)r|=1<<g[i];return r;}
static void mul(const int*a,const int*b,int*c){for(int i=0;i<n;i++)c[i]=a[b[i]];}
static int ord(const int*g){int h[18],k=1;memcpy(h,g,sizeof h);for(;;){int id=1;for(int i=0;i<n;i++)id&=h[i]==i;if(id)return k;int q[18];mul(h,g,q);memcpy(h,q,sizeof h);k++;}}
typedef struct{int s;i64 v;}ent; typedef struct{int m;ent e[24];}vec;
static int addent(vec*v,int s,i64 w){for(int i=0;i<v->m;i++)if(v->e[i].s==s){v->e[i].v+=w;return 0;}v->e[v->m].s=s;v->e[v->m++].v=w;return 0;}
static void clean(vec*v){int k=0;for(int i=0;i<v->m;i++)if(v->e[i].v)v->e[k++]=v->e[i];v->m=k;}
static i64 dot(vec*a,vec*b){i64 r=0;for(int i=0;i<a->m;i++)for(int j=0;j<b->m;j++)if(a->e[i].s==b->e[j].s)r+=a->e[i].v*b->e[j].v;return r;}
static int posdef(i64*M,int d){ /* rounded Schur complements; lower triangle; M scaled by 2^F */
  i64 mx=0;for(long i=0;i<(long)d*d;i++)if(llabs(M[i])>mx)mx=llabs(M[i]);int F=0;while((mx<<(F+1))<(1LL<<60))F++;for(long i=0;i<(long)d*d;i++)M[i]<<=F;
  i64*q=malloc(d*8ul),*c=malloc(d*8ul);
  for(int k=0;k<d;k++){i64 p=M[(long)k*d+k];if(p<=0)return 0;int r=d-k-1;if(!r)break;for(int i=k+1;i<d;i++)c[i]=M[(long)i*d+k];
    /* q_i = floor(2^61 c_i / p); need |c_i| < 2^61 and |q_i| < 2^63 */
    i64 cm=0;for(int i=k+1;i<d;i++)if(llabs(c[i])>cm)cm=llabs(c[i]);int E=61;while(E>0&&((i128)cm<<E)/p>=(i128)1<<62)E--; if(((i128)cm>>E)>1)return 0; /* then |c_j| <= 2^(E+1): floor error * |c_j|/2^E <= 2 */
    for(int i=k+1;i<d;i++){i128 a=(i128)c[i]<<E;i128 z=a/p;if(a%p<0)z--;q[i]=(i64)z;}
    /* exact c_i c_j/p lies within 2+1 units of the rounded product, so shift the diagonal by 3(r+1) */
    /* a positive definite Schur complement keeps every entry below its largest diagonal < 2^60; anything larger is refused */
    int bad=0;
    #pragma omp parallel for schedule(dynamic,16) reduction(|:bad)
    for(int i=k+1;i<d;i++){i64*m=M+(long)i*d,qi=q[i];i64 o=0;for(int j=k+1;j<=i;j++){i128 z=((i128)qi*c[j])>>E;o|=(z>=((i128)1<<61)||z<=-((i128)1<<61));m[j]-=(i64)z;o|=(m[j]>=(1LL<<61)||m[j]<=-(1LL<<61));}m[i]-=3*(r+1);bad|=o!=0;}
    if(bad){free(q);free(c);return 0;}
  }free(q);free(c);return 1;}
int main(int ac,char**av){if(ac<2)return 2;rd(av[1]);cover();for(int e=0;e<nt;e++)for(int g=0;g<12;g++){int*G=GR[g];if(tw(t[e].k,G[t[e].a],G[t[e].b],t[e].k==4?G[t[e].c]:0,t[e].k==4?G[t[e].d]:0)!=t[e].w)DIE("K not invariant");}
  IX=malloc(4<<n);for(int m=0;m<1<<n;m++)if(__builtin_popcount(m)==n/2){IX[m]=nB;B[nB++]=m;}else IX[m]=-1;
  /* group elements: centre z, rotation c, involution s */
  int z=-1,c=-1,s=-1;for(int g=0;g<12;g++){int o=ord(GR[g]),ce=1;for(int h=0;h<12;h++){int a[18],b[18];mul(GR[g],GR[h],a);mul(GR[h],GR[g],b);if(memcmp(a,b,sizeof a))ce=0;}if(o==2&&ce)z=g;if(o==3)c=g;if(o==2&&!ce)s=g;}if(z<0||c<0||s<0)DIE("group");
  int cc[3][18];for(int i=0;i<n;i++)cc[0][i]=i;memcpy(cc[1],GR[c],72);mul(cc[1],cc[1],cc[2]);{int a[18],b[18];mul(GR[s],cc[1],a);mul(a,GR[s],b);if(memcmp(b,cc[2],72))DIE("group relation");}
  int full=(1<<n)-1;long tot=0;int worst=1;
  for(int kind=0;kind<2;kind++)for(int ch=0;ch<8;ch++){int ps=ch&1?-1:1,pz=ch&2?-1:1,pf=ch&4?-1:1;if(kind&&ps==1)continue; /* other partner row */
    vec*V=malloc(sizeof(vec)*5000);int d=0;char*seen=calloc(1<<n,1);
    for(int q=0;q<nB;q++){int m0=B[q];if(seen[m0])continue;vec cand[3];for(int a=0;a<3;a++)cand[a].m=0;
      for(int r=0;r<3;r++)for(int a=0;a<2;a++)for(int b=0;b<2;b++)for(int f=0;f<2;f++){ /* c^r s^a z^b flip^f */
        int m=m0;if(b)m=img(GR[z],m);if(a)m=img(GR[s],m);m=img(cc[r],m);if(f)m^=full;seen[m]=1;i64 w=(a?ps:1)*(b?pz:1)*(f?pf:1);
        if(!kind)addent(&cand[0],m,w);}
      if(kind)for(int k=0;k<3;k++)for(int a=0;a<2;a++)for(int r=0;r<3;r++)for(int b=0;b<2;b++)for(int f=0;f<2;f++){ /* (1-s) (3 delta - sum c^r) c^k */
        int m=img(cc[(k+r)%3],m0);if(b)m=img(GR[z],m);if(a)m=img(GR[s],m);if(f)m^=full;addent(&cand[k],m,(r==0?2:-1)*(i64)(a?ps:1)*(b?pz:1)*(f?pf:1));}
      for(int k=0;k<3;k++)clean(&cand[k]);
      int got=0,first=-1;for(int k=0;k<(kind?3:1)&&got<2;k++){if(!cand[k].m)continue;if(!got){V[d++]=cand[k];first=d-1;got=1;}else{i64 aa=dot(&V[first],&V[first]),bb=dot(&cand[k],&cand[k]),ab=dot(&V[first],&cand[k]);if(aa*bb-ab*ab>0){V[d++]=cand[k];got=2;}}}
      if(kind)for(int k=0;k<3;k++){ /* vector must vanish under 1+c+c^2 and be odd under s */ vec x;x.m=0;if(cand[k].m>8*3)DIE("vec");for(int i=0;i<cand[k].m;i++){int m=img(GR[s],cand[k].e[i].s);i64 w=0;for(int j=0;j<cand[k].m;j++)if(cand[k].e[j].s==m)w=cand[k].e[j].v;if(w!=-cand[k].e[i].v)DIE("row parity");i64 u=0;for(int r=0;r<3;r++){int y=img(cc[r],cand[k].e[i].s);for(int j=0;j<cand[k].m;j++)if(cand[k].e[j].s==y)u+=cand[k].e[j].v;}if(u)DIE("row type");}}
    }free(seen);tot+=(kind?2:1)*(long)d;
    /* inverted index: state -> (vector, coefficient), at most 2 per state */
    int*pv=malloc(nB*8ul);i64*pc=calloc(nB*2ul,8);memset(pv,-1,nB*8ul);for(int i=0;i<d;i++)for(int j=0;j<V[i].m;j++){int x=IX[V[i].e[j].s];int o=pv[2*x]<0?0:1;if(pv[2*x+o]>=0)DIE("overlap");pv[2*x+o]=i;pc[2*x+o]=V[i].e[j].v;}
    i64*M=calloc((long)d*d,8);
    #pragma omp parallel for schedule(dynamic,8)
    for(int i=0;i<d;i++){i64*R=M+(long)i*d;i64 con=-4*L;for(int e=0;e<nt;e++)if(t[e].k==2)con-=t[e].w;
      for(int j=0;j<V[i].m;j++){int m=V[i].e[j].s;i64 v=V[i].e[j].v;
        #define HIT(y,w) {int x=IX[y];for(int o=0;o<2;o++)if(pv[2*x+o]>=0)R[pv[2*x+o]]+=(w)*v*pc[2*x+o];}
        HIT(m,con) for(int e=0;e<nt;e++){int y=m;if(t[e].k==4){int u=(y>>t[e].c^y>>t[e].d)&1;y^=u<<t[e].c|u<<t[e].d;}int u=(y>>t[e].a^y>>t[e].b)&1;y^=u<<t[e].a|u<<t[e].b;HIT(y,(t[e].k==2?2:4)*t[e].w)}}}
    for(int i=0;i<d;i++)for(int j=0;j<i;j++)if(M[(long)i*d+j]!=M[(long)j*d+i])DIE("asymmetric block");
    int ok=posdef(M,d);printf("%s dim %d kind %c s=%d z=%d f=%d\n",ok?"PD":"NOT PROVED",d,kind?'E':'A',ps,pz,pf);fflush(stdout);if(!ok)DIE("psd");free(M);free(V);free(pv);free(pc);}
  if(tot!=nB)DIE("dimension count");printf("PASS independent: e0 >= %lld/%lld (S^z=0 dimension %ld)\n",(long long)L,(long long)D,tot);return 0;}
