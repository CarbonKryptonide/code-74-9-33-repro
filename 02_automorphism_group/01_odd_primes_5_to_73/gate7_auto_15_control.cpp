/* Small independent positive-control harness for the inverse-lattice routine.
   Use a planted size-five-orbit subset and narrow half-weight intervals.
   Outputs are test vectors for the controls, not length-75 target results. */
#define main auto15_search_main
#include "gate7_auto_15.cpp"
#undef main
#include <random>
int main(int argc,char **argv){
    if(argc!=2)return 2;
    unsigned seed=stoul(argv[1]);
    mt19937 rng(seed);
    init();
    n1=2+seed%13;
    L=5*n1;
    M x=0;
    while(popcount(x)<n1)x|=M(1)<<(rng()%n);
    outside=0;
    for(int y=0;y<n;y++){
        int a=0;
        for(int j=0;j<n;j++)if(x>>j&1)a+=W[y][j];
        low[y]=max(0,a-int(rng()%3));
        high[y]=min(L/2,a+int(rng()%3));
    }
    dfs(0,Vec{});
    return 1;
}
