// Exhaustive early interval for the index-ten matrix, with exact integer arithmetic.
// Compile using a C++17 compiler. No file inputs.
#include <array>
#include <algorithm>
#include <iostream>
#include <numeric>
#include <vector>
#include <stdexcept>
using namespace std;
using V = array<long long,3>;
long long inner(V a,V b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
bool primitive(V a){return gcd(gcd(a[0],a[1]),a[2])==1;}
long long det(V a,V b,V c){
    return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0]);
}
const long long W[4][4]={{1,0,-3,-2},{0,1,-6,-7},{-3,-6,45,48},{-2,-7,48,53}};
vector<V> shell(V t,int v,int low){
    vector<V> S;
    for(int i=low;i*t[0]<=v;i++)for(int j=low;i*t[0]+j*t[1]<=v;j++){
        auto r=v-i*t[0]-j*t[1];
        if(r%t[2]==0 && r/t[2]>=low)S.push_back({i,j,r/t[2]});
    }
    return S;
}
long long tested;
bool works(int N){
    for(int h:{5,10,25,50}){
        if(h%25==0 && N%5!=2)continue;
        for(int v=2;v*v<=h*N;v++){
            if(10*N%v || h*N%v || 10*v%h)continue;
            int u=h*N/v;
            if(10*N%u || 10*u%h)continue;
            int m=10*v/h;
            for(int i=1;i<=v;i++)for(int j=i;j<=v;j++)for(int k=j;k<=v;k++){
                V t={i,j,k};
                if(!primitive(t))continue;
                auto cols=shell(t,v,0);
                if(cols.size()<4)continue;
                for(auto s:shell(t,h,1)){
                    if(!primitive(s))continue;
                    for(auto a:cols)for(auto b:cols){
                        V c{},d{};
                        bool ok=true;
                        for(int l=0;l<3;l++){
                            c[l]=m*s[l]-3*a[l]-6*b[l];
                            d[l]=a[l]+c[l]-b[l];
                            if(c[l]<0||d[l]<0){ok=false;break;}
                        }
                        if(!ok)continue;
                        auto D=det(a,b,c);
                        if(!D)continue;
                        tested++;
                        // Cramer's rule for columns a,b,c.
                        array<V,4>A;
                        for(int row=0;row<4 && ok;row++){
                            V rhs={N+W[row][0],N+W[row][1],N+W[row][2]};
                            for(int l=0;l<3;l++){
                                V x=a,y=b,z=c;
                                x[l]=rhs[0];y[l]=rhs[1];z[l]=rhs[2];
                                auto num=det(x,y,z);
                                if(num%D || num/D<0){ok=false;break;}
                                A[row][l]=num/D;
                            }
                        }
                        if(!ok)continue;
                        array<V,4>B={{a,b,c,d}};
                        for(int l=0;l<4;l++)for(int m0=0;m0<4;m0++)
                            if(inner(A[l],B[m0])!=N+W[l][m0])throw logic_error("product");
                        cout<<N<<" yes "<<h<<" "<<v<<" "<<tested;
                        for(auto row:A) for(auto a0:row)cout<<" "<<a0;
                        for(auto col:B) for(auto b0:col)cout<<" "<<b0;
                        cout<<"\n";
                        return true;
                    }
                }
            }
        }
    }
    return false;
}
int main(){
   for(int N=7;N<=113;N++){
       tested=0;
       if(!works(N))cout<<N<<" no "<<tested<<"\n";
   }
}
