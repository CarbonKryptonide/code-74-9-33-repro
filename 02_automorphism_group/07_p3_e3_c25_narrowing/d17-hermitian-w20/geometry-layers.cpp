#include <bits/stdc++.h>
using namespace std;
using u=uint32_t;
int pc(u m){return __builtin_popcount(m);}
int main(int ac,char**av){
 int lp[21][5],lens[21]{};u lin[21]{},pen[21]{};
 for(int l=0;l<21;l++)for(int i=0;i<5;i++){int p;cin>>p;lp[l][i]=p;lin[l]|=1u<<p;pen[p]|=1u<<l;}
 vector<u> eps{pen[0]}; set<u> h(eps.begin(),eps.end());
 for(int p=1;p<21;p++){auto t=eps;for(u x:t)if(h.insert(x^pen[0]^pen[p]).second)eps.push_back(x^pen[0]^pen[p]);}
 assert(eps.size()==512);
 unordered_map<u,vector<u>> cosets;
 vector<u> syndrome(1<<21);
 for(u b=0;b<(1u<<21);b++){if(b)syndrome[b]=syndrome[b&(b-1)]^lin[__builtin_ctz(b)];cosets[syndrome[b]].push_back(b);}
 assert(cosets.size()==1024);
 vector<array<int,21>> perms[5];ifstream si("sym.in");for(auto &orbp:perms){int n;si>>n;assert(si.good());orbp.resize(n);for(auto &a:orbp)for(auto &v:a)si>>v;}
 int n,orb;cin>>n;set<int> seen;
 for(int i=0;i<n;i++){cin>>orb;int ns[8],tag[21],o[21];for(int&j:ns)cin>>j;for(int p=0;p<21;p++){cin>>tag[p];o[p]=pc(tag[p]);}
  if(!seen.insert(orb).second)continue;
  int cap[21];for(int l=0;l<21;l++){int t=0;for(int p:lp[l])t+=o[p];cap[l]=6-2*t;assert(cap[l]>=0);}
  vector<long long> nr(4); long long maps=0,cos=0,leaves=0,can=0,weighted=0;long long em[4]{};
  ofstream out;if(ac>1)out.open(string(av[1])+to_string(orb)+".bin",ios::binary);
  for(u a:eps){
   int r=pc(a)==21?0:pc(a)==5?1:pc(a)==13?2:pc(a)==9?3:-1;assert(r>=0);
   if(pc(a)==21)continue; // d4=17 means some z=8, i.e. not all odd.
   int na[21];u sy=0;bool bad=false;
   for(int p=0;p<21;p++){na[p]=pc(pen[p]&a);assert(na[p]%2==1);if(((15-na[p])/2)&1)sy|=1u<<p;}
   u allowB=0;for(int l=0;l<21;l++){int lo=(a>>l)&1;if(lo>cap[l])bad=true;if(lo+2<=cap[l])allowB|=1u<<l;}
   if(bad)continue;
   int ae=0;
   for(u b:cosets.at(sy)){
    if(b&~allowB)continue;
    int rem=43-pc(a)-2*pc(b);if(rem<0||rem%4)continue;
    int num=rem/4;u opt=0;for(int l=0;l<21;l++)if(int((a>>l)&1)+2*int((b>>l)&1)+4<=cap[l])opt|=1u<<l;
    int k=pc(opt);if(num>k)continue;cos++;
    int m0[21];for(int p=0;p<21;p++){int v=15-na[p]-2*pc(b&pen[p]);assert(v%4==0);m0[p]=v/4;}
    auto rec=[&](auto&&rec,int left,u available,u c)->void{
     if(left){while(pc(available)>=left){u q=available&-available;available-=q;rec(rec,left-1,available,c|q);}return;}
     leaves++;if((a|b|c)==(1u<<21)-1)return;
     uint8_t m[21];for(int p=0;p<21;p++){int v=m0[p]-pc(c&pen[p]);if(v<o[p]||v>3)return;m[p]=v;}
     assert(accumulate(m,m+21,0)==25);
     // Independent forward check of the inverse and pivot inequalities.
     bool got8=false;for(int l=0;l<21;l++){int actual=0;for(int p:lp[l])actual+=m[p];int def=((a>>l)&1)+2*((b>>l)&1)+4*((c>>l)&1);assert(actual==8-def && def<=cap[l]);got8|=actual==8;}assert(got8);
     maps++;ae++;nr[r]++;
     int st=0; for(auto&g:perms[orb]){int cmp=0;for(int p=0;p<21;p++){cmp=m[p]-m[g[p]];if(cmp)break;}if(cmp>0)return;st+=!cmp;}
     ++can;assert(perms[orb].size()%st==0);weighted+=perms[orb].size()/st;
     if(out.is_open())out.write((const char*)m,21);
    };rec(rec,num,opt,0);
   }
   em[r]+=!!ae;
  }
  assert(weighted==maps);cout<<"canonical "<<can<<" orbit "<<orb<<" geometry "<<maps<<" by-rank "<<nr[1]<<','<<nr[2]<<','<<nr[3]<<" distinct-forms "<<em[1]<<','<<em[2]<<','<<em[3]<<" ab "<<cos<<" c "<<leaves<<endl;
 }
}
