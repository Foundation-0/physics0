// Spin-free moment builder (search side, not trusted).
// E_D = sum_{spins} c+_{i1 s1}..c+_{ip sp} c_{jp sp}..c_{j1 s1} for a multiset D of pairs (i->j).
// stdin: nseeds; per seed: p, p pairs (sx sy tx ty), rx ry ; nblocks; per block: sector(0=m,1=p) phi[8] k seed-ids[k]
// out: prefix.cls prefix.ent prefix.row
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <map>
#include <unordered_map>
#include <array>
#include <algorithm>
#include <thread>
#include <atomic>
#include <string>
#include <cmath>
using namespace std;
typedef uint32_t P; // pair code: ix + 64 iy + 4096 jx + 262144 jy, each offset 24
typedef vector<P> Dg; // sorted
static inline P enc(int a,int b,int c,int d){return (P)(a+24)+64u*(b+24)+4096u*(c+24)+262144u*(d+24);}
static inline void dec(P p,int*v){v[0]=(int)(p&63)-24;v[1]=(int)(p>>6&63)-24;v[2]=(int)(p>>12&63)-24;v[3]=(int)(p>>18&63)-24;}
static const int G4[8][4]={{1,0,0,1},{0,-1,1,0},{-1,0,0,-1},{0,1,-1,0},{-1,0,0,1},{1,0,0,-1},{0,1,1,0},{0,-1,-1,0}};
static P actp(int g,P p){int v[4];dec(p,v);const int*R=G4[g];return enc(R[0]*v[0]+R[1]*v[1],R[2]*v[0]+R[3]*v[1],R[0]*v[2]+R[1]*v[3],R[2]*v[2]+R[3]*v[3]);}
static P rev(P p){return (p>>12&4095)|(p&4095)<<12;}
static Dg canon(const Dg&d){Dg best;if(d.empty())return d;for(int h=0;h<2;h++)for(int g=0;g<8;g++){int n=d.size();int v[8][4];int mx=99,my=99;for(int i=0;i<n;i++){dec(actp(g,h?rev(d[i]):d[i]),v[i]);mx=min(mx,min(v[i][0],v[i][2]));my=min(my,min(v[i][1],v[i][3]));}
   Dg r(n);for(int i=0;i<n;i++)r[i]=enc(v[i][0]-mx,v[i][1]-my,v[i][2]-mx,v[i][3]-my);sort(r.begin(),r.end());if(best.empty()||r<best)best=r;}return best;}
static inline P I(P p){return p&4095;} static inline P J(P p){return p>>12;}
// E_a E_b = sum of diagrams, a processed as a list
static void mulE(const Dg&a,size_t k,const Dg&b,Dg&acc,vector<Dg>&out){ if(k==a.size()){Dg r=acc;r.insert(r.end(),b.begin(),b.end());out.push_back(r);return;}
  acc.push_back(a[k]);mulE(a,k+1,b,acc,out);acc.pop_back();
  for(size_t q=0;q<b.size();q++)if(I(b[q])==J(a[k])){Dg c=b;c.erase(c.begin()+q);acc.push_back(I(a[k])|J(b[q])<<12);mulE(a,k+1,c,acc,out);acc.pop_back();}}
static vector<Dg> mul(const Dg&a,const Dg&b){vector<Dg> o;Dg acc;mulE(a,0,b,acc,o);return o;}
struct Seed{Dg d;P r;};
struct HH{size_t operator()(const Dg&d)const{uint64_t h=88172645463325252ULL;for(P p:d){h^=p;h*=0x9E3779B97F4A7C15ULL;h^=h>>31;}return h;}};
typedef unordered_map<Dg,double,HH> Acc;
static void Ym(const Seed&a,const Seed&b,double w,Acc&A){Dg s;for(P p:a.d)s.push_back(rev(p));for(auto&d:mul(s,b.d)){d.push_back(a.r|b.r<<12);A[canon(d)]+=w;}}
static void Yp(const Seed&a,const Seed&b,double w,Acc&A){Dg bs;for(P p:b.d)bs.push_back(rev(p));if(a.r==b.r)for(auto&d:mul(a.d,bs))A[canon(d)]+=2*w;
  Dg m{(P)(b.r|a.r<<12)};for(auto&x:mul(a.d,m))for(auto&d:mul(x,bs))A[canon(d)]-=w;}
template<class F> static void par(int n,int T,F f){atomic<int> nx(0);vector<thread> th;for(int t=0;t<T;t++)th.emplace_back([&]{for(int i;(i=nx++)<n;)f(i);});for(auto&t:th)t.join();}
int main(int ac,char**av){string pre=av[1];int T=ac>2?atoi(av[2]):6;int ns;if(scanf("%d",&ns)!=1)return 1;vector<Seed> sd(ns);
  for(auto&s:sd){int p;if(scanf("%d",&p)!=1)return 1;for(int i=0;i<p;i++){int a,b,c,d;if(scanf("%d%d%d%d",&a,&b,&c,&d)!=4)return 1;s.d.push_back(enc(a,b,c,d));}int x,y;if(scanf("%d%d",&x,&y)!=2)return 1;s.r=(P)(x+24)+64u*(y+24);}
  struct B{int sec;int ph[8];vector<int> c;};int nb;if(scanf("%d",&nb)!=1)return 1;vector<B> bl(nb);for(auto&b:bl){int k;if(scanf("%d",&b.sec)!=1)return 1;for(int&x:b.ph)if(scanf("%d",&x)!=1)return 1;if(scanf("%d",&k)!=1)return 1;b.c.resize(k);for(int&x:b.c)if(scanf("%d",&x)!=1)return 1;}
  vector<array<Seed,8>> gs(ns);for(int i=0;i<ns;i++)for(int g=0;g<8;g++){for(P p:sd[i].d)gs[i][g].d.push_back(actp(g,p));gs[i][g].r=actp(g,sd[i].r|sd[i].r<<12)&4095;}
  struct E_{int b,i,j;vector<pair<Dg,double>> e;};vector<array<int,2>> jb;for(int b=0;b<nb;b++)for(size_t j=0;j<bl[b].c.size();j++)jb.push_back({b,(int)j});vector<vector<E_>> res(jb.size());
  atomic<long> nprod(0);
  par(jb.size(),T,[&](int q){int b=jb[q][0],j=jb[q][1];auto&Bk=bl[b];for(int i=0;i<=j;i++){Acc A;for(int g=0;g<8;g++)if(Bk.ph[g]){nprod++;if(Bk.sec)Yp(sd[Bk.c[i]],gs[Bk.c[j]][g],Bk.ph[g],A);else Ym(sd[Bk.c[i]],gs[Bk.c[j]][g],Bk.ph[g],A);}
      E_ e{b,i,j,{}};for(auto&k:A)if(k.second)e.e.push_back(k);if(e.e.size())res[q].push_back(e);}});
  map<Dg,int> ix;auto cmpadd=[&](const Dg&d){return ix.emplace(d,0).second;};cmpadd(Dg());for(auto&R:res)for(auto&e:R)for(auto&k:e.e)cmpadd(k.first);
  cmpadd(canon({enc(0,0,1,0)}));cmpadd(canon({enc(0,0,1,1)}));cmpadd(canon({enc(0,0,0,0)}));cmpadd(canon({enc(0,0,0,0),enc(0,0,0,0)}));size_t base=ix.size();
  map<vector<pair<Dg,double>>,int> rows;vector<pair<Dg,array<int,3>>> src;vector<Dg> fr;for(auto&k:ix)fr.push_back(k.first);
  while(fr.size()){vector<Dg> nf;for(auto&d:fr){int p=d.size();for(int a=0;a<p;a++)for(int b=a+1;b<p;b++)for(int c=b+1;c<p;c++){int t[3]={a,b,c},pi[3]={0,1,2};Acc A;do{Dg e=d;for(int u=0;u<3;u++)e[t[u]]=I(d[t[u]])|J(d[t[pi[u]]])<<12;A[canon(e)]+=1;}while(next_permutation(pi,pi+3));
       vector<pair<Dg,double>> r(A.begin(),A.end());sort(r.begin(),r.end());if(rows.emplace(r,(int)src.size()).second){src.push_back({d,{a,b,c}});for(auto&k:r)if(cmpadd(k.first))nf.push_back(k.first);}}}fr.swap(nf);}
  int n=0;for(auto&k:ix)k.second=n++;
  FILE*f=fopen((pre+".cls").c_str(),"w");for(auto&k:ix){fprintf(f,"%zu",k.first.size());for(P p:k.first){int v[4];dec(p,v);fprintf(f," %d %d %d %d",v[0],v[1],v[2],v[3]);}fprintf(f,"\n");}fclose(f);
  size_t ne=0;f=fopen((pre+".ent").c_str(),"wb");for(auto&R:res)for(auto&e:R)for(auto&k:e.e){int32_t h[4]={e.b,e.i,e.j,ix[k.first]};double v[2]={k.second,0};fwrite(h,4,4,f);fwrite(v,8,2,f);ne++;}fclose(f);
  f=fopen((pre+".row").c_str(),"w");vector<const vector<pair<Dg,double>>*> rv(src.size());for(auto&r:rows)rv[r.second]=&r.first;
  for(size_t i=0;i<rv.size();i++){fprintf(f,"S %zu",rv[i]->size());for(auto&k:*rv[i])fprintf(f," %d %g",ix[k.first],k.second);fprintf(f," %d %d %d %d\n",ix[src[i].first],src[i].second[0],src[i].second[1],src[i].second[2]);}fclose(f);
  fprintf(stderr,"classes %zu closed %zu rows %zu products %ld entries %zu",base,ix.size(),rv.size(),nprod.load(),ne);}
