// Developer-only workloads. The program writes generated alignments to
// stdout and never invokes the production executable or reads user data
// unless given the explicit 'read FILE' subcommand.
#include "mylineage/refinement.hpp"
#include "oracle.hpp"

#include <charconv>

namespace {
using namespace oracle;

int number(std::string_view s) {
    int value{};
    auto [end,ec]=std::from_chars(s.data(),s.data()+s.size(),value);
    require(ec==std::errc{} && end==s.data()+s.size() && value>0 && value<=1000000,
            "expected an integer in 1..1000000");
    return value;
}

void alignment(bool conflict,bool noisy=false,int leaves=4608,int seed=340) {
    require(leaves>=512 && leaves<=8192,"hotspot size must be 512..8192");
    int n=conflict?leaves:4377, m=conflict?6*n:44554;
    std::mt19937 rng(conflict?seed:888);
    std::vector<Edge> ranges;
    auto split=[&](auto&& self,int a,int b)->void {
        if (b-a==1) return;
        if (b-a<=n-2) ranges.emplace_back(a,b);
        int k=std::max(a+1,a+(b-a)/3+int(rng()%std::max(1,(b-a)/3)));
        self(self,a,k);
        self(self,k,b);
    };
    split(split,0,n);
    Matrix mtx(n,std::string(m,'A'));
    std::vector<int> order(n);
    std::iota(order.begin(),order.end(),0);
    std::shuffle(order.begin(),order.end(),rng);
    for (int j=0;j<m;++j) {
        auto [a,b]=ranges[j%ranges.size()];
        if (j>=m/3) {
            a=rng()%n;
            b=a+1;
            if (j<2*m/5) mtx[rng()%n][j]='G';
        }
        if (conflict && j>=m/3 && j<m/3+n/4) {
            int u=ranges[(j/2)%ranges.size()].first;
            a=(u+n/5+93)%n;
            b=a+1;
            mtx[(a+76+u%100)%n][j]='G';
            if (j%9==0) mtx[rng()%n][j]='G';
        }
        if (conflict && j>=m/2 && j<m/2+n/3)
            for (int v=0;v<2;++v) mtx[rng()%n][j]=j%3?'G':'T';
        if (j%233==0) for (int k=0;k<n/7;++k) mtx[rng()%n][j]='N';
        for (int i=a;i<b;++i) mtx[i][j]='G';
    }
    for (auto& x:mtx) for (int j=0;j<m/1100;++j) x[rng()%m]='N';
    // Independent weak blocks with small recurrent haplotypes. Their
    // boundaries have intact support, the interior is deliberately noisy.
    if (noisy) for (int block=1;block<=4;++block) {
        int size=12*block;
        int first=block*n/5;
        for (int i=first+1;i<first+size;++i) mtx[i]=mtx[first];
        int base=2*m/3+block*120;
        for (int j=0;j<size*2;++j) for (int i=first;i<first+size;++i)
            mtx[i][base+j]="AAGGNN"[rng()%(j%2?5:4)];
        for (int i=first;i<first+size;++i)
            for (int j=0;j<10;++j) mtx[i][base+100+j]='T';
    }
    for (int i:order) std::cout<<">s"<<i<<'\n'<<mtx[i]<<'\n';
}

void haploid() {
    constexpr int n=8193,m=36000;
    std::mt19937 g(20261227);
    std::cout<<"##fileformat=VCFv4.4\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
    for (int i=0;i<n;++i) std::cout<<"\ttip_"<<i;
    std::cout<<'\n';
    for (int j=0;j<m;++j) {
        bool flip=j%5==0;
        std::string s(n*2,'\t');
        for (int i=0;i<n;++i) s[2*i+1]='0'+flip;
        for (int i=0;i<40;++i) s[2*(g()%n)+1]='.';
        int k=j%23?1+g()%5:2+g()%(n/10);
        int first=g()%(n-k+1);
        for (int i=0;i<k;++i) s[2*(first+i)+1]='1'-flip;
        std::cout<<"Y\t"<<j+201<<"\t.\t"<<(j%7?"G\tA":"C\tG")<<"\t+30\tPASS\tNOTE=one marker\tGT"<<s<<'\n';
    }
}

void read_panel(const char* path) {
    auto start=Clock::now();
    auto d=read_data(path);
    auto seconds=elapsed(start);
    std::uint64_t checksum=0;
    for (auto& t:d.tips) {
        for (auto [x,b]:t.mutations) checksum=checksum*31+std::uint64_t(x)*5+b;
        for (auto [a,b]:t.missing) checksum=checksum*37+std::uint64_t(a)*119+b;
        checksum=checksum*23+17;
    }
    std::cout<<d.n()<<" "<<d.sites.size()<<" "<<d.unknown_calls<<" "<<d.n_haplotypes<<" checksum "<<checksum
             <<" read "<<d.read_s<<" encode "<<d.encode_s<<" total "<<seconds<<'\n';
}

void polytomy() {
    constexpr int n=480;
    Matrix m(n,"A");
    for (int i=1;i<n;i+=2) m[i]="C";
    auto d=encode(m);
    Tree t(n);
    int u=t.node(),v=t.node();
    t.link(u,v);
    for (int i=0;i<n-2;++i) t.link(i,i<(n-2)/2?u:v);
    Constraint old(t,d,true);
    t.insert(n-2,0,u);
    t.insert(n-1,n-3,v);
    auto start=Clock::now();
    auto scan=examine(t,d,&old,1);
    auto sec=elapsed(start);
    Score total=0,legal=0,sum=0;
    for (auto& edge:scan.edges) for (auto& a:edge.alternatives) {
        ++total;
        legal+=a.legal;
        sum+=a.delta;
    }
    std::cout<<n<<" alternatives "<<total<<" legal "<<legal<<" sum "<<sum<<" MP "<<scan.total
             <<" seconds "<<sec<<'\n';
}

// Two adjacent stars. One quarter of each side carries the opposite
// allele. The full neighborhood has n*n/4 distinct exchanges.
void stars(int n,bool tree) {
    require(n>=16 && n%8==0,"expected a multiple of eight, at least 16");
    if (tree) std::cout<<"((";
    for (int i=0;i<n;++i) {
        if (tree) {
            if (i==n/2) std::cout<<"),(";
            else if (i) std::cout<<',';
            std::cout<<'p'<<i;
        } else std::cout<<">p"<<i<<'\n'<<((i<n/2)!=(i%4==0)?'G':'A')<<'\n';
    }
    if (tree) std::cout<<"));\n";
}

void quality(int first,int last) {
    require(first<=last,"empty case range");
    std::cout<<"case n sites baseline adaptive thorough records starts wall\n";
    for (int test=first;test<=last;++test) {
        constexpr int sizes[]{8,10,14,20,32,48};
        int n=sizes[test%6],k=n*3/2;
        std::mt19937 g(2100+test*13);
        Matrix m(n);
        for (int j=0;j<k;++j) for (int i=0;i<n;++i) {
            char b="AGCT"[g()%(test%5<3?2u:4u)];
            if (test%4==0 && g()%5==0) b='N';
            if (test%3==2 && j%5==0 && i>=n/2) b='A';
            m[i]+=b;
        }
        auto d=encode(m);
        for (int j=0;j<k;++j) d.sites[j].pos=j+1;
        for (auto& row:m) d.unknown_calls+=std::count(row.begin(),row.end(),'N');
        auto start=Clock::now();
        auto fast=de_novo(d,20261226,1).tree;
        auto scan=optimize(fast,d,nullptr);
        auto a=fast,b=fast;
        auto x=scan,y=scan;
        auto ad=refine(a,x,d,nullptr,SearchMode::adaptive,20261226,1,false);
        auto th=refine(b,y,d,nullptr,SearchMode::thorough,20261226,1,false);
        require(sankoff(fast,m)==scan.final.total && sankoff(a,m)==ad.best && sankoff(b,m)==th.best &&
                ad.best<=scan.final.total && th.best<=ad.best && !scan.final.negative(true) &&
                !x.final.negative(true) && !y.final.negative(true),"incorrect MP or NNI in case "+std::to_string(test));
        std::cout<<test<<' '<<n<<' '<<k<<' '<<scan.final.total<<' '<<ad.best<<' '<<th.best
                 <<' '<<th.regions.size()<<' '<<th.starts<<' '<<elapsed(start)<<'\n';
    }
}
} // namespace
int main(int argc,char** argv) try {
    std::ios::sync_with_stdio(false);
    std::cout.exceptions(std::ios::failbit|std::ios::badbit);
    std::string_view mode=argc>1?argv[1]:"";
    if (argc==2 && mode=="sparse") alignment(false);
    else if (argc==2 && mode=="conflict") alignment(true);
    else if (argc==2 && mode=="hotspots") alignment(true,true);
    else if (argc==4 && mode=="hotspots") alignment(true,true,number(argv[2]),number(argv[3]));
    else if (argc==2 && mode=="haploid") haploid();
    else if (argc==2 && mode=="poly") polytomy();
    else if (argc==3 && (mode=="stars-fa" || mode=="stars-nwk")) stars(number(argv[2]),mode=="stars-nwk");
    else if (argc==3 && mode=="read") read_panel(argv[2]);
    else if (argc==4 && mode=="quality") quality(number(argv[2]),number(argv[3]));
    else throw std::runtime_error("search_benchmark sparse|conflict|hotspots [N SEED]|haploid|poly|stars-fa N|stars-nwk N|read FILE|quality FIRST LAST");
    std::cout.flush();
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
