// Integer verifier of individual pointwise Riccati lower bounds.
// Build via check_pair_frame.py. No floating-point instruction is needed.
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <vector>

using Z=std::int64_t;
using Row=std::array<Z,4>;
constexpr Z M=256, S=1<<21, Den=2*M*S, M4=M*M*M*M;
constexpr Z A=16*M, N=2*A+1;
using Table=std::array<Z,N>;

Z ceildiv(Z a) { return a>=0 ? (a+Den-1)/Den : a/Den; }

bool verify(const Table& w,Z target) {
    Z f=0;
    // Test both endpoints of each linear segment, including the known
    // interpolation allowance already deducted from w.
    for (Z i=0;i<N-1;++i) {
        Z lhs=(target-w[i])*S+f*f;
        Z df=ceildiv(lhs);
        for (int j=0;j<16;++j) {
            Z next=f+df;
            if (std::abs(next)>500*S) return false;
            Z rhs=(target-w[i+1])*S+next*next;
            if (df*Den>=lhs && df*Den>=rhs) {f=next;break;}
            if (j==15) return false;
            df=ceildiv(rhs);
        }
    }
    return f<=0;
}

int solve(const Row& p) {
    if (std::abs(p[0])>25*S || std::abs(p[1])>4*S ||
        std::abs(p[2])>2*S || p[3]*100<13*S || p[3]*5>S)
        return -1000000;
    if(4096*p[3]-256*std::abs(p[2])-16*std::abs(p[1])-std::abs(p[0])<4*S) return -1000000;
    Table w;
    for (Z i=-A;i<=A;++i) {
        __int128 q=0, m=1;
        for (int j=3;j>=0;--j) {q=(q+p[j]*m)*i; m*=M;}
        // truncate toward 0, then deduct one ulp and ceiling of
        // S * 815 / (8*M^2) = 3260.
        w[i+A]=Z(q/M4)-3261;
        if (std::abs(w[i+A])>25000*S) return -1000000;
    }
    int lo=-256*1024,hi=32*1024;
    while (hi-lo>1) {
        int mid=(hi+lo)/2;
        if (verify(w,Z(mid)*(S/1024))) lo=mid;
        else hi=mid;
    }
    // Only this final successful verification is used. No monotonicity
    // of the discrete construction is required.
    if (!verify(w,Z(lo)*(S/1024))) return -1000000;
    return lo;
}
int main(){
    std::vector<Row> rows;
    Row p;
    while(std::cin>>p[0]>>p[1]>>p[2]>>p[3]) rows.push_back(p);
    std::vector<int> values(rows.size());
    #pragma omp parallel for schedule(dynamic,16)
    for(std::size_t i=0;i<rows.size();++i) values[i]=solve(rows[i]);
    for(auto val:values){
        if(val < -256*1024) return 1;
        std::cout<<val<<'\n';
    }
}
