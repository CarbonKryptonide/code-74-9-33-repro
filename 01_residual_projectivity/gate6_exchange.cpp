// Enumerate multiplicity-preserving-distance candidates and separate GL(7,2) classes.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <map>
#include <vector>
#include <cassert>

using Counts = std::array<int,128>;
using Key = std::array<int,14>;
using Bits = std::array<uint64_t,2>;
struct Code {
    Counts counts, weights{};
    Key profile{};
    std::array<Key,128> colors{};
    std::map<Key,std::vector<int>> fibers;
    explicit Code(const Counts& c):counts(c){
        auto f=c;
        for(int d=1;d<128;d*=2) for(int i=0;i<128;i++) if(!(i&d)){
            int a=f[i], b=f[i+d]; f[i]=a+b; f[i+d]=a-b;
        }
        for(int y=1;y<128;y++) {
            weights[y]=(40-f[y])/2;
            assert(weights[y]>=18 && weights[y]%2==0);
            ++profile[(weights[y]-18)/2];
        }
        for(int k=0;k<12;k++){
            if(!profile[k]) continue;
            for(int y=0;y<128;y++) f[y]=weights[y]==18+2*k;
            for(int d=1;d<128;d*=2) for(int i=0;i<128;i++) if(!(i&d)){
                int a=f[i], b=f[i+d]; f[i]=a+b; f[i+d]=a-b;
            }
            for(int i=0;i<128;i++) colors[i][k]=f[i];
        }
        for(int i=0;i<128;i++){
            colors[i][12]=c[i]; colors[i][13]=i==0;
            fibers[colors[i]].push_back(i);
        }
    }
};
bool equivalent(const Code& a,const Code& b){
    if(a.profile!=b.profile || a.fibers.size()!=b.fibers.size()) return false;
    for(auto& [key,vs]:a.fibers){
        auto it=b.fibers.find(key);
        if(it==b.fibers.end() || it->second.size()!=vs.size()) return false;
    }
    std::array<int,128> domain{}, image{};
    std::array<std::vector<int>,7> options;
    std::array<bool,128> used{};
    used[0]=true;
    for(int d=0;d<7;d++){
        int v=-1, size=129;
        for(auto& [key,vs]:a.fibers){
            if((int)vs.size()>=size) continue;
            for(int u:vs) if(!used[u]){v=u; size=vs.size(); break;}
        }
        options[d]=b.fibers.at(a.colors[v]);
        for(int i=0;i<(1<<d);i++){domain[i+(1<<d)]=domain[i]^v; used[domain[i]^v]=true;}
    }
    auto rec=[&](auto&& self,int depth)->bool{
        if(depth==7) return true;
        int len=1<<depth;
        for(int v:options[depth]){
            if(std::find(image.begin(),image.begin()+len,v)!=image.begin()+len) continue;
            bool ok=true;
            for(int i=0;i<len;i++){
                image[i+len]=image[i]^v;
                if(a.colors[domain[i+len]]!=b.colors[image[i+len]]){ok=false;break;}
            }
            if(ok && self(self,depth+1)) return true;
        }
        return false;
    };
    return rec(rec,0);
}
struct Triple {std::array<int,3> pts; Bits heavy;};
using Buckets=std::array<std::vector<Triple>,128>;
Bits dotmask[128];
Buckets tuples(const Counts& available,int size){
    Buckets out;
    for(int i=1;i<128;i++) if(available[i]) for(int j=i;j<128;j++) if(available[j]>(j==i)){
        int start=size==2?0:j, end=size==2?1:128;
        for(int k=start;k<end;k++) {
            if(k && available[k]<=((k==j)+(k==i))) continue;
            Bits h;
            for(int w=0;w<2;w++)
                h[w]=(dotmask[i][w]&dotmask[j][w])|(dotmask[k][w]&(dotmask[i][w]|dotmask[j][w]));
            out[i^j^k].push_back({{i,j,k},h});
        }
    }
    return out;
}
int main(){
    for(int v=1;v<128;v++) for(int y=1;y<128;y++) if(std::popcount(unsigned(v&y))%2)
        dotmask[v][y/64]|=1ull<<(y%64);
    int count, index; std::cin>>count>>index;
    std::vector<Code> bank;
    for(int i=0;i<count;i++){Counts c{}; for(int j=0,v;j<40;j++){std::cin>>v;++c[v];}bank.emplace_back(c);}
    auto c=bank[index].counts;
    Counts vacancies{};
    for(int i=1;i<128;i++)vacancies[i]=2-c[i];
    Bits minwords{};
    for(int i=1;i<128;i++) if(bank[index].weights[i]==18)minwords[i/64]|=1ull<<(i%64);
    for(int n:{2,3}){
        auto removed=tuples(c,n), added=tuples(vacancies,n);
        uint64_t accepted=0;
        for(int key=0;key<128;key++) for(auto& r:removed[key]){
            Bits critical={r.heavy[0]&minwords[0],r.heavy[1]&minwords[1]};
            for(auto& a:added[key]){
                if((critical[0]&~a.heavy[0])||(critical[1]&~a.heavy[1])) continue;
                // A common removed and added point cancels, giving a smaller exchange.
                bool overlap=false;
                for(int i=0;i<n;i++) for(int j=0;j<n;j++) overlap |= r.pts[i]==a.pts[j];
                if(overlap) continue;
                ++accepted;
                auto candidate=c;
                for(int k=0;k<n;k++){--candidate[r.pts[k]];++candidate[a.pts[k]];}
                Code code(candidate);
                bool known=false;
                for(auto& rep:bank) if(equivalent(code,rep)){known=true;break;}
                if(known)continue;
                bank.push_back(std::move(code));
                std::cout<<"N "<<n;
                for(int j=0;j<n;j++)std::cout<<" "<<r.pts[j];
                for(int j=0;j<n;j++)std::cout<<" "<<a.pts[j];
                std::cout<<"\n";
            }
        }
        std::cout<<"C "<<n<<" "<<accepted<<"\n";
    }
    return 0;
}
