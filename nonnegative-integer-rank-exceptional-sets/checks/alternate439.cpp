// Independent finite cross-check. Keep only the weighted sum and range
// restrictions on an individual row. Test every unordered triple of rows.
#include <iostream>
#include <vector>
#include <array>
using Row = std::array<long long,3>;
Row cross(Row a, Row b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
long long dot(Row a, Row b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
int main(){
    std::vector<Row> rows;
    for(int a=0;a<=29;++a)for(int b=0;b<=29;++b)for(int c=0;c<=29;++c){
        if(a+b-c<0 || a+b-c>29 || (3*a+25*b+c)%29!=0)continue;
        rows.push_back({a,b,c});
    }
    Row H[]={{524,426,509},{426,441,428},{509,428,504},{441,439,433}};
    int count=0,surv=0;
    for(unsigned i=0;i<rows.size();++i)for(unsigned j=0;j<i;++j){
        Row a=rows[i],b=rows[j],ab=cross(a,b);
        for(unsigned k=0;k<j;++k){
            ++count;
            Row c=rows[k];
            long long d=dot(ab,c);
            if(!d)continue;
            ++surv;
            bool ok=true;
            for(Row h:H){
                for(Row w:{ab,cross(b,c),cross(c,a)}){
                    long long z=dot(h,w);
                    if(z%d!=0 || z/d<0)ok=false;
                }
                if(!ok)break;
            }
            if(ok){std::cout<<"Feasible triple found\n";return 1;}
        }
    }
    std::cout<<rows.size()<<" rows, "<<count<<" triples, "<<surv<<" nonsingular, 0 feasible\n";
}
