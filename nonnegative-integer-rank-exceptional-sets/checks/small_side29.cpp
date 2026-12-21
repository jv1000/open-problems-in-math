// Additional finite audit of Paper 2, Proposition 2.2, and N=29.
// Given h=29, choose the smaller of the two directions by transposition.
// This check needs no prescribed determinant or modular inverse test.
// Build with a C++17 compiler, e.g. g++ -O2 -std=c++17 small_side29.cpp
#include <algorithm>
#include <array>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <vector>
using I = long long;
using V = std::array<I,3>;
using Target = std::array<V,4>;
constexpr I W[4][4] = {{85,-13,70,2},{-13,2,-11,0},{70,-11,65,-6},{2,0,-6,8}};
V normal(V a,V b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
I dot(V a,V b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
I choose3(I s) { return s*(s-1)*(s-2)/6; }
struct Counts {I inputs=0, cases=0, pool=0, tested=0, nonsingular=0, feasible=0;};
// For a fixed d the directions imply that every column of the
// oriented left factor is (a,b,c,a+b-c) with entries from 0 to d
// and with 3a+25b+c divisible by d. Include zero and endpoint values.
std::vector<V> vectors(I d) {
    std::vector<V> v;
    for (I a=0;a<=d;++a) for (I b=0;b<=d;++b) for (I c=0;c<=d;++c) {
        if (a+b>=c && a+b-c<=d && (3*a+25*b+c)%d==0) v.push_back({a,b,c});
    }
    return v;
}
bool check(I N, Counts& count) {
    if (N<13 || N%29==10) throw std::logic_error("outside the h=29 cases");
    Target t{};
    for(int j=0;j<4;++j) for(int i=0;i<3;++i) t[j][i]=N+W[i][j];
    ++count.inputs;
    for (I d=2;d*d<=29*N;++d) if (29*N%d==0) {
        ++count.cases;
        const auto v=vectors(d);
        count.pool+=choose3(v.size());
        for (size_t i=0;i<v.size();++i) for (size_t j=0;j<i;++j) {
            const V z=normal(v[i],v[j]);
            I num[4]; bool pos=false,neg=false;
            for(int r=0;r<4;++r) {
                num[r]=dot(t[r],z);
                pos|=(num[r]>0); neg|=(num[r]<0);
            }
            // The coefficient of the third column has this numerator
            // and a common denominator for all four target columns.
            if (pos && neg) continue;
            for (size_t k=0;k<j;++k) {
                ++count.tested;
                I D=dot(v[k],z);
                if (!D) continue;
                ++count.nonsingular;
                if ((pos && D<0) || (neg && D>0)) continue;
                bool ok=true;
                for (I c:num) if (c%D) {ok=false;break;}
                if(!ok) continue;
                const V x=normal(v[j],v[k]),y=normal(v[k],v[i]);
                I B[3][4]{};
                for(int r=0;r<4;++r) {
                    I a=dot(t[r],x),b=dot(t[r],y);
                    if(a%D || b%D || a/D<0 || b/D<0) {ok=false;break;}
                    B[0][r]=a/D; B[1][r]=b/D; B[2][r]=num[r]/D;
                }
                if (!ok) continue;
                // Verify a positive control by multiplying the full factors.
                I A[4][3]{};
                for(int r=0;r<3;++r){A[r][0]=v[i][r];A[r][1]=v[j][r];A[r][2]=v[k][r];}
                for(int s=0;s<3;++s) A[3][s]=A[0][s]+A[1][s]-A[2][s];
                for(int r=0;r<4;++r) for(int s=0;s<4;++s){
                    I entry=0;
                    for(int l=0;l<3;++l) entry+=A[r][l]*B[l][s];
                    if(entry!=N+W[r][s]) throw std::logic_error("invalid witness");
                }
                ++count.feasible;
                return true;
            }
        }
    }
    return false;
}
int main() {
    const std::vector<I> exceptions={13,14,15,16,17,18,19,20,21,22,23,24,26,27,31,
        33,37,41,43,47,49,51,53,57,59,61,67,69,71,73,87,89,93,103,107,109,113,127,
        149,157,163,167,169,211,223,227,263,281,379,397,439};
    if(exceptions.size()!=51 || !std::is_sorted(exceptions.begin(),exceptions.end()) ||
       std::adjacent_find(exceptions.begin(),exceptions.end())!=exceptions.end())
        throw std::logic_error("bad input list");
    Counts a,b,c;
    for(I N:exceptions) if(check(N,a)) {
        std::cerr<<"unexpected width three at "<<N<<"\n"; return 1;
    }
    std::cout<<"Sporadic list: "<<a.inputs<<" values, "<<a.cases<<" smaller-side cases\n"
             <<"Candidate triples before the sign test: "<<a.pool<<"\n"
             <<"Triples after the sign test: "<<a.tested<<", nonsingular: "<<a.nonsingular
             <<", feasible: "<<a.feasible<<"\n";
    if(check(29,b)) throw std::logic_error("unexpected width three at 29");
    std::cout<<"Power control: N=29 excluded at width three\n";
    std::cout<<"Positive controls with full products checked:";
    for(I N:{25,28,30,32,34,440,443,698}) {
        if(!check(N,c)) throw std::logic_error("missing positive control");
        std::cout<<" "<<N;
    }
    std::cout<<"\n";
}
