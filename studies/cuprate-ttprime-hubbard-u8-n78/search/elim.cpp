// sparse elimination of linear identities: y_pivot = sum coef * y_free.  argv: prefix nclasses
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <map>
#include <unordered_map>
#include <algorithm>
#include <cmath>
#include <string>
using namespace std; typedef vector<pair<int,double>> V;
int main(int ac,char**av){string p=av[1];int n=atoi(av[2]);FILE*f=fopen((p+".row").c_str(),"r");vector<V> R;char buf[1<<16];char t;int k;vector<char> ty;
 while(fscanf(f," %c %d",&t,&k)==2){V v(k);for(auto&q:v)if(fscanf(f,"%d%lf",&q.first,&q.second)!=2)return 1;R.push_back(v);ty.push_back(t);if(!fgets(buf,sizeof buf,f))break;}
 fclose(f);vector<int> cnt(n,0);for(auto&v:R)for(auto&q:v)cnt[q.first]++;
 vector<int> ord(R.size());for(size_t i=0;i<ord.size();i++)ord[i]=i;stable_sort(ord.begin(),ord.end(),[&](int a,int b){if(ty[a]!=ty[b])return ty[a]>ty[b];return R[a].size()<R[b].size();});
 vector<int> piv(n,-1);vector<V> P;vector<int> pc;vector<double> acc(n,0);vector<char> in(n,0);vector<int> keep;double worst=0;
 for(int r:ord){vector<int> idx;auto add=[&](int c,double v){if(!in[c]){in[c]=1;idx.push_back(c);}acc[c]+=v;};double mx=0;for(auto&q:R[r]){add(q.first,q.second);mx=max(mx,fabs(q.second));}
  // reduce by pivots, oldest first is not needed: loop until none
  for(size_t i=0;i<idx.size();i++){int c=idx[i];if(piv[c]>=0&&acc[c]!=0){double x=acc[c];acc[c]=0;if(fabs(x)<1e-11*mx)continue;for(auto&q:P[piv[c]])add(q.first,x*q.second);
      if(i+1==idx.size()||true){} }}
  // new pivot entries may have been re-added to earlier positions
  bool again=true;while(again){again=false;for(size_t i=0;i<idx.size();i++){int c=idx[i];if(piv[c]>=0&&acc[c]!=0){double x=acc[c];acc[c]=0;if(fabs(x)<1e-11*mx)continue;again=true;for(auto&q:P[piv[c]])add(q.first,x*q.second);}}}
  double m2=0;for(int c:idx)if(c)m2=max(m2,fabs(acc[c]));
  if(m2>1e-9*mx){int b=-1;for(int c:idx)if(c&&fabs(acc[c])>.3*m2&&(b<0||cnt[c]<cnt[b]||(cnt[c]==cnt[b]&&c>b)))b=c;double s=acc[b];V v;for(int c:idx)if(c!=b&&fabs(acc[c])>1e-11*m2)v.push_back({c,-acc[c]/s});piv[b]=P.size();P.push_back(v);pc.push_back(b);keep.push_back(r);}
  else if(fabs(acc[0])>1e-9*mx){fprintf(stderr,"inconsistent\n");return 3;} else worst=max(worst,m2/mx);
  for(int c:idx){acc[c]=0;in[c]=0;}}
 // back substitution, newest pivots are free of older ones only; process from last to first
 for(int i=(int)P.size()-1;i>=0;i--){vector<int> idx;auto add=[&](int c,double v){if(!in[c]){in[c]=1;idx.push_back(c);}acc[c]+=v;};
  for(auto&q:P[i])if(piv[q.first]>=0){for(auto&z:P[piv[q.first]])add(z.first,q.second*z.second);}else add(q.first,q.second);
  V v;for(int c:idx){if(fabs(acc[c])>1e-12)v.push_back({c,acc[c]});acc[c]=0;in[c]=0;}P[i]=v;}
 f=fopen((p+".red").c_str(),"wb");size_t nz=0;for(size_t i=0;i<P.size();i++)for(auto&q:P[i]){int32_t h[2]={pc[i],q.first};fwrite(h,4,2,f);fwrite(&q.second,8,1,f);nz++;}
 fclose(f);f=fopen((p+".piv").c_str(),"w");for(size_t i=0;i<P.size();i++)fprintf(f,"%d %d\n",pc[i],keep[i]);fclose(f);
 fprintf(stderr,"rank %zu of %zu rows, free %d, nnz %zu, worst dropped %.1e\n",P.size(),R.size(),n-(int)P.size(),nz,worst);}
