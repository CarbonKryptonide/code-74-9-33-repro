// Translate four selected columns by the same nonzero seven-bit vector.
// The bad messages determine a linear space of admissible translations.
#define main gate6_pair_triple_program
#include "gate6_exchange.cpp"
#undef main

using Mask = unsigned __int128;
static Mask orthogonal[16][256];
static Mask ones[128];
static Mask admissible(Mask forbidden){
    Mask dirs = ~Mask(1);
    for(int block=0; forbidden && dirs; ++block, forbidden >>= 8)
        dirs &= orthogonal[block][unsigned(forbidden)&255];
    return dirs;
}
int main(){
    for(int y=0;y<128;++y) for(int v=0;v<128;++v)
        if(std::popcount(unsigned(y&v))&1) ones[v] |= Mask(1)<<y;
    for(int block=0;block<16;++block){
        orthogonal[block][0] = ~Mask(0);
        for(unsigned b=1;b<256;++b)
            orthogonal[block][b] = orthogonal[block][b&(b-1)] & ~ones[8*block+std::countr_zero(b)];
    }
    int n; std::cin>>n;
    std::vector<Code> bank;
    std::vector<std::array<int,40>> seeds(n);
    for(auto& s:seeds){Counts c{}; for(int& v:s){std::cin>>v;++c[v];}bank.emplace_back(c);}
    for(int i=0;i<n;++i){
        const auto s=seeds[i];
        const auto base=bank[i].counts;
        Mask w18=0,w20=0;
        for(int y=1;y<128;++y){
            if(bank[i].weights[y]==18)w18 |= Mask(1)<<y;
            if(bank[i].weights[y]==20)w20 |= Mask(1)<<y;
        }
        for(int a=0;a<37;++a)for(int b=a+1;b<38;++b)for(int c=b+1;c<39;++c){
            Mask x=ones[s[a]],y=ones[s[b]],z=ones[s[c]];
            Mask two=(x&y)|(x&z)|(y&z), three=x&y&z;
            for(int d=c+1;d<40;++d){
                Mask t=ones[s[d]];
                Mask dirs=admissible((w18&(three|(two&t)))|(w20&three&t));
                for(int half=0;half<2;++half){
                    uint64_t part=uint64_t(dirs>>(half*64));
                    while(part){
                        int p=64*half+std::countr_zero(part); part&=part-1;
                        std::array<int,4> old{s[a],s[b],s[c],s[d]};
                        bool pure=true;
                        for(int v:old) if(v==p || std::find(old.begin(),old.end(),v^p)!=old.end())pure=false;
                        if(!pure)continue;
                        Counts next=base;
                        for(int v:old){--next[v]; if(++next[v^p]>2)pure=false;}
                        if(!pure)continue;
                        Code candidate(next);
                        bool known=false;
                        for(const auto& rep:bank) if(equivalent(candidate,rep)){known=true;break;}
                        if(known)continue;
                        bank.push_back(std::move(candidate));
                        std::cout<<i<<" "<<p;for(int v:old)std::cout<<" "<<v;
                        std::cout<<std::endl;
                    }
                }
            }
        }
    }
    return 0;
}
