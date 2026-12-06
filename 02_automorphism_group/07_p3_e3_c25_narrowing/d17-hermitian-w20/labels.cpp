#include <bits/stdc++.h>
using namespace std;
using uint=unsigned;
constexpr int F=8,N=21;
int pl[N][5],lp[N][5]; 
int pc(int x) {return __builtin_popcount((uint)x);}
struct Tup {array<int,F>x;}; 
Tup pf[16]; 
int lower[N],upper[N],zout[N],nt[F],gout[N],cnt[8],wt[8]; 
vector<Tup> ltuple[N]; 
uint lowm[F][26],highm[F][26]; 
uint maskFor(int i,int lo,int hi){
 if(lo>hi||lo>25||hi<0)return 0;
 return lowm[i][max(0,lo)]&highm[i][min(25,hi)];
}
int feature(int a,int b,int c,int d,int j){
 switch(j){case 0:return a;case 1:return b;case 2:return c;case 3:return d;case 4:return b+d;case 5:return c+d;case 6:return b+c;default:return a+b+c+d;}
}
int tlow(const vector<Tup>&v,int k){
 int t=100; for(const auto&u:v)t=min(t,u.x[k]);return t;
}
void range(uint d, int k,int& lo,int& hi) {
 lo=25;hi=-1;
 for(;d;d&=d-1){int q=__builtin_ctz(d);lo=min(lo,pf[q].x[k]);hi=max(hi,pf[q].x[k]);}
}
enum Status{UNSAT,SAT,LIMIT};
long long visits=0, maxvis=7500;
array<uint,N> answer;
using Dom=array<uint,N>;
using LD=array<vector<Tup>,N>;

Status dfs(Dom D,LD L){
 if(++visits>maxvis)return LIMIT;
 int ll[N][F],lh[N][F],pmin[N][F],pmax[N][F];
 bool changed=true;
 while(changed){
  changed=false;
  for(int p=0;p<N;p++)for(int k=0;k<F;k++)range(D[p],k,pmin[p][k],pmax[p][k]);
  for(int k=0;k<4;k++){
   int lo=0,hi=0;
   for(int p=0;p<N;p++){lo+=pmin[p][k];hi+=pmax[p][k];}
   if(lo>nt[k]||hi<nt[k])return UNSAT;
   for(int p=0;p<N;p++){
    uint d=D[p]&maskFor(k,nt[k]-(hi-pmax[p][k]),nt[k]-(lo-pmin[p][k]));
    if(!d)return UNSAT;
    changed|=d!=D[p];D[p]=d;
   }
  }
  for(int l=0;l<N;l++){
   int lo[F]{},hi[F]{};
   for(int p:lp[l])for(int k=0;k<F;k++){lo[k]+=pmin[p][k];hi[k]+=pmax[p][k];}
   auto&v=L[l];const size_t before=v.size();
   v.erase(remove_if(v.begin(),v.end(),[&](const Tup&t){
    for(int k=0;k<F;k++)if(t.x[k]<lo[k]||t.x[k]>hi[k])return true;
    return false;
   }),v.end());
   if(v.empty())return UNSAT;
   changed|=before!=v.size();
   for(int k=0;k<F;k++){
    int a=100,b=-1;
    for(const Tup&t:v){a=min(a,t.x[k]);b=max(b,t.x[k]);}
    ll[l][k]=a;lh[l][k]=b;
    for(int p:lp[l]){
     uint d=D[p]&maskFor(k,a-(hi[k]-pmax[p][k]),b-(lo[k]-pmin[p][k]));
     if(!d)return UNSAT;
     changed|=d!=D[p];D[p]=d;
    }
   }
  }
  int cl[N][F],ch[N][F];
  memcpy(cl,ll,sizeof cl);
  memcpy(ch,lh,sizeof ch);
  for(int p=0;p<N;p++)for(int k=0;k<F;k++){
   int lo=0,hi=0;
   for(int l:pl[p]){lo+=ll[l][k];hi+=lh[l][k];}
   int a=0,b=0;
   while(nt[k]+4*a<lo)a++;
   while(nt[k]+4*b<=hi)b++;
   --b;
   uint d=D[p]&maskFor(k,a,b);
   if(!d)return UNSAT;
   changed|=d!=D[p];D[p]=d;
   range(d,k,a,b);
   for(int l:pl[p]){
     cl[l][k]=max(cl[l][k],nt[k]+4*a-(hi-lh[l][k]));
     ch[l][k]=min(ch[l][k],nt[k]+4*b-(lo-ll[l][k]));
   }
  }
  for(int l=0;l<N;l++){
   auto&v=L[l];const size_t before=v.size();
   v.erase(remove_if(v.begin(),v.end(),[&](const Tup&t){
    for(int k=0;k<F;k++)if(t.x[k]<cl[l][k]||t.x[k]>ch[l][k])return true;
    return false;
   }),v.end());
   if(v.empty())return UNSAT;
   changed|=before!=v.size();
  }

 }
 int pos=-1,size=100,lin=-1;
 for(int p=0;p<N;p++)if(pc(D[p])>1 && pc(D[p])<size){pos=p;size=pc(D[p]);}
 if(pos<0){answer=D;return SAT;}
 for(int l=0;l<N;l++)if(L[l].size()>1 && (int)L[l].size()<=size){lin=l;size=L[l].size();}
 if(lin>=0){
  LD L2=L;
  for(const Tup&t:L[lin]){
   L2[lin]={t};auto r=dfs(D,L2);if(r!=UNSAT)return r;
  }
 }else{
  uint ds=D[pos];
  for(;ds;ds&=ds-1){D[pos]=ds&-ds;auto r=dfs(D,L);if(r!=UNSAT)return r;}
 }
 return UNSAT;
}
int main(int argc,char**argv){
 if(argc>1)maxvis=atoll(argv[1]);
 int last=-1;if(argc>2)last=atoi(argv[2]);
 int only=-1;if(argc>3)only=atoi(argv[3]);
 for(int j=0;j<N;j++)for(int&i:lp[j])cin>>i;
 int clen[N]{};
 for(int j=0;j<N;j++)for(int i:lp[j])pl[i][clen[i]++]=j;
 for(int m=0;m<16;m++)for(int k=0;k<F;k++)pf[m].x[k]=feature(m&1,m>>1&1,m>>2&1,m>>3&1,k);
 for(int k=0;k<F;k++)for(int n=0;n<=25;n++)for(int m=0;m<16;m++){
  if(pf[m].x[k]>=n)lowm[k][n]|=1<<m;
  if(pf[m].x[k]<=n)highm[k][n]|=1<<m;
 }
 // No parity colour propagation required.
 array<vector<array<unsigned char,N>>,5> geom;
 for(int o=0;o<5;o++){ifstream f("geom"+to_string(o)+".bin",ios::binary);assert(f.good());array<unsigned char,N> a;while(f.read((char*)a.data(),21))geom[o].push_back(a);const int sizes[]={1971,8655,22323,43516,6873};assert(geom[o].size()==sizes[o]);}
 int t,completed=0,capped=0;long long total=0;
 cin>>t;
 for(int j=0;j<t;j++){
  int orb;cin>>orb;for(int&i:cnt)cin>>i;for(int&i:gout)cin>>i;
  if(last>=0&&orb!=last)continue;
  if(only>=0&&only!=j)continue;
  for(int b=0;b<8;b++){wt[b]=0;for(int a=0;a<8;a++)if(pc(a&b)&1)wt[b]+=cnt[a];}
  for(int k=0;k<F;k++)nt[k]=feature(cnt[4],cnt[5],cnt[6],cnt[7],k);
  Dom D{};
  for(int p=0;p<N;p++)for(int m=0;m<16;m++){
   if(pc(gout[p])+pc(m)>3)continue;
   if(pc(gout[p])+pc(m)==3){
    int c=0;for(int b=0;b<8;b++)if(((gout[p]|(m<<4))>>b)&1)c^=b;
    if(c==0||gout[p]&1)continue;
   }
   D[p]|=1<<m;
  }
  LD L;
  for(int l=0;l<N;l++){
   int m=0,o[4]{},lb[4]{},ub[4]{};
   for(int p:lp[l]){
    m+=pc(gout[p]);
    for(int b=1;b<4;b++)for(int a=0;a<4;a++)if((gout[p]>>a&1)&&(pc(a&b)&1))o[b]++;
   }
   for(int b=1;b<4;b++){
    ub[b]=8-wt[b]/2-m+2*o[b];
    lb[b]=wt[b+4]/2+m-2*o[b]-8;
   }
   for(int a=0;a<=min(5,cnt[4]);a++)for(int b=0;b<=min(5,cnt[5]);b++)
   for(int c=0;c<=min(5,cnt[6]);c++)for(int d=0;d<=min(5,cnt[7]);d++){
    int z=a+b+c+d;
    if(z<2+m||z>8-m)continue;
    Tup h;for(int k=0;k<F;k++)h.x[k]=feature(a,b,c,d,k);
    bool ok=true;
    for(int b=1;b<4;b++)if(z-2*h.x[b+3]<lb[b]||z-2*h.x[b+3]>ub[b])ok=false;
    if(ok)L[l].push_back(h);
   }
  }
  using U=uint64_t;
 
  U targ[16]{};for(int q=0;q<16;q++)for(int k=0;k<F;k++)targ[q]|=(U)(nt[k]+4*pf[q].x[k])<<(8*k);
  U lb[N][9]{},ub[N][9]{};bool has[N][9]{};vector<Tup> Lt[N][9];int o[N],ol[N]{};
  for(int p=0;p<N;p++)o[p]=pc(gout[p]);for(int l=0;l<N;l++)for(int p:lp[l])ol[l]+=o[p];
  for(int l=0;l<N;l++)for(const auto&t:L[l])Lt[l][t.x[7]+ol[l]].push_back(t);
  for(int l=0;l<N;l++)for(int z=0;z<=8;z++)if(!Lt[l][z].empty()){has[l][z]=true;for(int k=0;k<F;k++){int lo=999,hi=-1;for(auto&t:Lt[l][z]){lo=min(lo,t.x[k]);hi=max(hi,t.x[k]);}lb[l][z]|=(U)lo<<(8*k);ub[l][z]|=(U)hi<<(8*k);}}
  int valid=0,caps=0,dead=0;long long bases=0;int mapid=-1;
  for(auto &m:geom[orb]){++mapid;
   int z[21];bool ok=true;U low[21],high[21];for(int l=0;l<N;l++){int v=0;for(int p:lp[l])v+=m[p];z[l]=v;if(!has[l][v]){ok=false;break;}low[l]=lb[l][v];high[l]=ub[l][v];}if(!ok)continue;
   Dom E;for(int p=0;p<N;p++){U a=0,b=0;for(int l:pl[p]){a+=low[l];b+=high[l];}uint d=0;for(uint bits=D[p];bits;bits&=bits-1){int q=__builtin_ctz(bits);if(pc(q)!=m[p]-o[p])continue;
     U v=targ[q];bool good=true;for(int k=0;k<8;k++){const int av=(a>>(k*8))&255,bv=(b>>(k*8))&255,vv=(v>>(k*8))&255;if(av>vv||vv>bv){good=false;break;}}if(good)d|=1<<q;}
    if(!d){ok=false;break;}E[p]=d;
   }if(!ok)continue;valid++;
   LD LL;for(int l=0;l<N;l++)LL[l]=Lt[l][z[l]];
   visits=0;auto r=dfs(E,LL);bases+=visits;if(r==LIMIT){caps++;}else if(r==UNSAT)dead++;else{
    cout<<"WITNESS j "<<j<<" orb "<<orb<<" map "<<mapid<<endl;for(int p=0;p<N;p++)cout<<gout[p]<<"/"<<__builtin_ctz(answer[p])<<" ";cout<<endl;return 1;}
  }
  cout<<"case "<<j<<" orbit "<<orb<<" survivors "<<valid<<" dead "<<dead<<" cap "<<caps<<" nodes "<<bases<<endl;
  if(!caps)completed++;else capped++;total+=bases;
 }
 cout<<"total closed "<<completed<<" capped "<<capped<<" visits "<<total<<endl;
}
