/* Two F16 modules, f=1. Enumerate outside orbit sets (byte vectors are
   pairs of F16 elements), quotient by GL(2,16), and invert the complete
   integer lattice of inside weights on the 51 dual character orbits. */
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <set>
#include <unordered_set>
#include <vector>
using namespace std;
using M=uint64_t;
constexpr int n=51;
using Vec=array<int,n>;
int mul[16][16],ix[256], ci[256], vrep[n],crep[n],om[n][5],W[n][n];
long long calls[8]{},totals[8]{},passes[8]{},nodes[8]{};
vector<array<int,n>> group0[n];
M canonical(M m){M best=m;for(M s=m;s;s&=s-1)for(auto &g:group0[countr_zero(s)]){M t=0;for(M b=m;b;b&=b-1)t|=M(1)<<g[countr_zero(b)];best=min(best,t);}return best;}
M bits(const Vec&v){M b=0;for(int y=0;y<n;y++)b|=M(v[y]&1)<<y;return b;}
struct Level{vector<Vec> v;vector<M> masks;};Level lev[7];
void init(){
 for(int a=0;a<16;a++)for(int b=0;b<16;b++){int x=a,c=b,v=0;while(c){if(c&1)v^=x;c>>=1;x<<=1;if(x&16)x^=31;}mul[a][b]=v;}
 auto advance=[](int x){return mul[x&15][2]+16*mul[x>>4][2];};
 for(int dual=0;dual<2;dual++){int *idx=dual?ci:ix,*rep=dual?crep:vrep;fill(idx,idx+256,-1);int j=0;
 for(int x=1;x<256;x++)if(idx[x]<0){rep[j]=x;int u=x;for(int t=0;t<5;t++){idx[u]=j;if(!dual){om[j][t]=u;u=advance(u);}else{int nv=0;for(int i=0;i<8;i++)nv|=(popcount(unsigned(advance(1<<i)&u))%2)<<i;u=nv;}}assert(u==x);j++;}assert(j==n);}
 for(int y=0;y<n;y++)for(int j=0;j<n;j++){int z=0;for(int v:om[j])z+=popcount(unsigned(crep[y]&v))%2;assert(z%2==0);W[y][j]=z/2;}
 for(int a=0;a<n;a++)for(int b=1;b<256;b++){int v=vrep[a];auto g=[&](int x){int s=x&15,t=x>>4;return (mul[s][v&15]^mul[t][b&15]) + 16*(mul[s][v>>4]^mul[t][b>>4]);};
 if((mul[v&15][b>>4]^mul[v>>4][b&15])==0)continue;array<int,n> p;int pre=-1;for(int j=0;j<n;j++){p[j]=ix[g(vrep[j])];if(p[j]==0)pre=j;}assert(pre>=0);group0[pre].push_back(p);}
 vector<Vec> vs(n);for(int j=0;j<n;j++)for(int y=0;y<n;y++)vs[j][y]=W[y][j];
 for(int k=0;k<6;k++){array<Vec,n>piv{};array<M,n>masks{};vector<Vec> next;
 for(auto q:vs){M b=bits(q);while(b){int i=countr_zero(b);if(!masks[i]){masks[i]=b;piv[i]=q;lev[k].v.push_back(q);lev[k].masks.push_back(b);next.push_back(q);break;}for(int y=0;y<n;y++)q[y]=(q[y]-piv[i][y])&63;b^=masks[i];}
 if(b==0){for(auto &t:q)t/=2;next.push_back(q);}}
 vs=next;cerr<<" rank"<<k<<"="<<lev[k].v.size();}cerr<<endl;
}
int L,n1,low[n],high[n],ex[n]; M outside;
void finish(const Vec &a){int z[256]{};z[0]=L;for(int y=1;y<256;y++)z[y]=L-4*a[ci[y]];for(int k=1;k<256;k*=2)for(int i=0;i<256;i++)if(!(i&k)){int A=z[i],B=z[i+k];z[i]=A+B;z[i+k]=A-B;}
 if(z[0])return;for(int v:z)if(v!=0&&v!=256)return;cout<<"SAT";for(int j=0;j<n;j++)for(int v:om[j]){if(outside>>j&1)cout<<" "<<(2*v);if(z[v])cout<<" "<<(2*v+1);}cout<<endl;exit(0);}
void dfs(int k,const Vec &current){calls[k]++;int step=1<<k;int minsum=0,maxsum=0,emin=0,emax=0;M forced=0,ones=0;Vec aa{};bool unique=true;
 for(int y=0;y<n;y++){int l=low[y]+((current[y]-low[y])&(step-1)),h=high[y]-((high[y]-current[y])&(step-1));if(h<l)return;minsum+=l;maxsum+=h;int w0=L-4*l, w1=L-4*h;emax+=max(w0*w0,w1*w1);int q=clamp((w0+2*step)/(4*step),0,(h-l)/step);emin+=(w0-4*step*q)*(w0-4*step*q);if(l==h){forced|=M(1)<<y;ones|=M(((l^current[y])>>k)&1)<<y;}else unique=false;aa[y]=l;}
 int energy=(256*L-L*L)/5,m=64*n1;if(emin>energy||emax<energy||minsum>m||maxsum<m)return;
 if(unique){finish(aa);return;}assert(k<6);
 auto &lv=lev[k];int d=lv.v.size();M target=ones;M mp[n]{},ap[n]{};vector<M> free;
 for(int j=0;j<d;j++){M b=forced&lv.masks[j],c=M(1)<<j;while(b){int i=countr_zero(b);if(!mp[i]){mp[i]=b;ap[i]=c;break;}b^=mp[i];c^=ap[i];}if(!b)free.push_back(c);}
 M init=0;while(target){int i=countr_zero(target);if(!mp[i])return;target^=mp[i];init^=ap[i];}
 auto rec=[&](auto &&self,int i,M c)->void{if(i<(int)free.size()){self(self,i+1,c);self(self,i+1,c^free[i]);return;}Vec next=current;for(;c;c&=c-1){auto &v=lv.v[countr_zero(c)];for(int y=0;y<n;y++)next[y]=(next[y]+step*v[y])&63;}dfs(k+1,next);};
 rec(rec,0,init);
}
bool pass(M u,int s){n1=15-s;L=n1*5;for(int y=0;y<n;y++){int d=0;for(M z=u;z;z&=z-1)d+=2*W[y][countr_zero(z)];int lo=max(34-d,L+d-70),hi=min(70-d,L+d-34);low[y]=max(0,(lo+1)/2);high[y]=min(L,hi)/2;if(hi<0||high[y]<low[y])return false;}return true;}
int main(){init();set<M> layer={0};for(int s=1;s<=7;s++){set<M> next;unordered_set<M> tested;for(M p:layer)for(int j=0;j<n;j++){if(p>>j&1)continue;M u=p|(M(1)<<j); if(!tested.insert(u).second)continue;bool ok=pass(u,s);if(s==7&&!ok)continue;M canon=canonical(u);if(!next.insert(canon).second)continue;if(s%2&&ok){assert(pass(canon,s));outside=canon;passes[s]++;dfs(0,Vec{});}}totals[s]=next.size();layer.swap(next);cerr<<"s "<<s<<" classes "<<totals[s]<<" pass "<<passes[s]<<endl;}
 cout<<"UNSAT";for(int i=1;i<=7;i++)cout<<" "<<totals[i]<<":"<<passes[i];cout<<" nodes";for(auto v:calls)cout<<" "<<v;cout<<endl;
}
