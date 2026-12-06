/* Order-five action with one moving F16 module. Enumerate a spanning F (the
   ten fixed columns) in systematic form, quotient by every ordered basis of
   F, and exhaust the three subsets of fixed labels of size 5,4,4. */
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <set>
#include <unordered_set>
#include <vector>
using namespace std;
using M=uint32_t;
struct Labels{M mask;array<unsigned char,32> w{}; int sum=0;};
M dotm[32];
Labels labels(M m){Labels z;z.mask=m;for(int t=1;t<32;t++)z.w[t]=popcount(m&dotm[t]);for(int u=0;u<32;u++)if((m>>u)&1)z.sum^=u;return z;}
vector<Labels> set4,set5;
vector<M> fixes;
unordered_set<M> seen;
const M basis= (1u<<1)|(1u<<2)|(1u<<4)|(1u<<8)|(1u<<16);
void subsets(int n,int start,M mask, vector<Labels>&v){if(n==0){v.push_back(labels(mask));return;}for(int u=start;u<=32-n;u++)subsets(n-1,u+1,mask|(1u<<u),v);}
void mark(int d,M f, array<int,32>&img, M span){
 if(d==5){M g=0; for(int i=0;i<32;i++)if((f>>img[i])&1)g|=1u<<i; seen.insert(g);return;}
 for(M a=f&~span;a;a&=a-1){int v=countr_zero(a);M ext=span;for(int i=0;i<1<<d;i++){img[i+(1<<d)]=img[i]^v;ext|=1u<<img[i+(1<<d)];}mark(d+1,f,img,ext);}
}
int kallow[11][6][5]{}, apossible[11]{},bpossible[11]{};
int main(){
 for(int t=1;t<32;t++)for(int u=0;u<32;u++)if(popcount(unsigned(t&u))%2)dotm[t]|=1u<<u;
 subsets(4,0,0,set4);subsets(5,0,0,set5);
 for(int f=0;f<=10;f++)for(int a=0;a<=5;a++)for(int b=0;b<=4;b++)for(int c=0;c<=4;c++){int s=a+b+c; bool ok=true;for(int w:{5*s,36+s-4*a,34+s-4*b,34+s-4*c})if(w+f<34||w+f>70||(w+f)%2)ok=false;if(ok){kallow[f][a][b]|=1<<c; apossible[f]|=1<<a;bpossible[f]|=1<<b;}}
 // Zero fixed weight never works, so F has rank 5. Normalize a basis to I.
 for(auto &e:set5){M f=e.mask|basis;if(popcount(f)!=10||(f&1)||seen.count(f))continue;auto z=labels(f);bool ok=true;for(int t=1;t<32;t++)if(!apossible[z.w[t]])ok=false;if(!ok)continue;array<int,32>img{};mark(0,f,img,1); fixes.push_back(f);}
 long long nsA=0,nsAB=0,nsC=0;
 for(M fm:fixes){auto F=labels(fm);vector<const Labels*> Bs;array<vector<const Labels*>,32>bysum;for(auto &B:set4){bool ok=true;for(int t=1;t<32;t++)if(!(bpossible[F.w[t]]>>B.w[t]&1)){ok=false;break;}if(ok){Bs.push_back(&B);bysum[B.sum].push_back(&B);}}
 for(auto &A:set5){bool ok=true;for(int t=1;t<32;t++)if(!(apossible[F.w[t]]>>A.w[t]&1)){ok=false;break;}if(!ok)continue;nsA++;
 for(auto B:Bs){array<int,32> dom{};ok=true;for(int t=1;t<32;t++)if(!(dom[t]=kallow[F.w[t]][A.w[t]][B->w[t]])){ok=false;break;}if(!ok)continue;nsAB++;
 for(auto C:bysum[F.sum^A.sum^B->sum]){if(B->mask>C->mask)continue;nsC++;ok=true;for(int t=1;t<32;t++)if(!(dom[t]>>C->w[t]&1)){ok=false;break;}if(ok){cout<<"SAT "<<fm<<" "<<A.mask<<" "<<B->mask<<" "<<C->mask<<"\n";return 0;}}
 }}}
 cout<<"UNSAT "<<fixes.size()<<" "<<seen.size()<<" "<<nsA<<" "<<nsAB<<" "<<nsC<<"\n";
}
