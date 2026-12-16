// IEPM, 16 December 2026. Separate finite test of the six reported ranges.
// g++ -std=c++17 -O2 order_three.cpp -o check && ./check
// Each nonzero generator of a width-two factorization is used by some row,
// and is therefore bounded coordinatewise by that row. At ordinary rank two
// both generators belong to the row plane. Enumerate all candidates there,
// then solve every pair of independent generators by exact 2x2 determinants.
// The first and last columns are independent on every tested matrix.
// All matrix entries are < 120, so int64 arithmetic is more than sufficient.
#include <array>
#include <vector>
#include <iostream>
#include <set>
#include <stdexcept>
#include <algorithm>
using namespace std;
using I=long long;
using V=array<I,3>;
using Mat=array<V,3>;
I det(V u,V v){return u[0]*v[2]-u[2]*v[0];}
bool below(V u,V v){for(int j=0;j<3;++j)if(u[j]>v[j])return false;return true;}
bool width2(const Mat& x){
 V a=x[0],b=x[1]; I d=det(a,b);
 if(!d)throw logic_error("wrong pivot");
 V bound{};
 for(auto v:x){
   if(v[1]*d!=det(v,b)*a[1]+det(a,v)*b[1])throw logic_error("rank exceeds two");
   for(int j=0;j<3;++j)bound[j]=max(bound[j],v[j]);
 }
 vector<V> lo,hi;
 for(I l=0;l<=bound[0];++l)for(I r=0;r<=bound[2];++r){
   if(!l&&!r)continue;
   V u{l,0,r};I mid=det(u,b)*a[1]+det(a,u)*b[1];
   if(mid%d)continue;
   u[1]=mid/d;
   if(u[1]<0||(!below(u,x[0])&&!below(u,x[1])&&!below(u,x[2])))continue;
   bool low=true,high=true;
   for(auto row:x){low &= det(u,row)>=0; high &= det(row,u)>=0;}
   if(low)lo.push_back(u);
   if(high)hi.push_back(u);
 }
 // After ordering the generators by slope, nonnegative combinations
 // place every given row between the two rays. The tests above express this.
 for(auto u:lo)for(auto v:hi){
   I z=det(u,v);if(z<=0)continue;
   bool ok=true;
   for(auto w:x){
     I m=det(w,v),n=det(u,w);
     if(m<0||n<0||m%z||n%z){ok=false;break;}
     for(int j=0;j<3;++j)if((m/z)*u[j]+(n/z)*v[j]!=w[j])throw logic_error("product");
   }
   if(ok)return true;
 }
 return false;
}
bool prime(int n){if(n<2)return false;for(int i=2;i*i<=n;++i)if(n%i==0)return false;return true;}
bool power2(int n){return n>0&&!(n&(n-1));}
int main(){
 Mat a={V{3,2,1},V{2,3,4},V{1,4,7}}, b={V{5,4,3},V{3,4,5},V{1,4,7}};
 Mat d={V{54,54,54},V{54,60,42},V{54,42,78}},e={},f={};
 V u{1,2,-1},v{-1,1,3};
 for(int i=0;i<3;++i)for(int j=0;j<3;++j){
  e[i][j]=18+6*u[i]*u[j];f[i][j]=8+v[i]*v[j];
 }
 int total=0;set<Mat> seen;
 auto test=[&](const char* label,Mat data,int step,int last,auto rule){
   int yes=0;
   for(int c=0;c<=last;++c){
    Mat x=data;
    for(auto &row:x)for(auto &xij:row)xij+=step*c;
    const bool result=width2(x);
    if(result!=rule(c)){cerr<<label<<" at c="<<c<<endl;throw logic_error("disagreement");}
    yes+=result;seen.insert(x);++total;
   }
   cout<<label<<" c=0.."<<last<<"  rank2="<<yes<<"  rank3="<<last+1-yes<<endl;
 };
 test("Eq 1.2",a,1,30,[](int c){return !prime(2*c+5);});
 test("Prop 8.1",b,1,60,[](int c){return !power2(c+4);});
 test("Prop 6.3",d,1,30,[](int c){return c%3==0||(c%2==0&&!prime(27+c/2));});
 test("Ex 8.5 second",e,1,40,[](int c){int N=18+c;if(N%3==0)return true;for(int p=2;12*p<=N;++p)if(N%(2*p)==0)return true;return false;});
 test("Sec 11 step 4",f,4,11,[](int c){return !power2(c+2);});
 test("Sec 11 step 1",f,1,40,[](int c){int N=8+c;return !power2(N)&&!(N%2==0&&prime(N/2));});
 cout<<"Tests "<<total<<", distinct matrices "<<seen.size()<<", disagreements 0"<<endl;
}
