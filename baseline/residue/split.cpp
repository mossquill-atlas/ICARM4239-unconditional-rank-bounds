// Complete rational-prime splitting counts in rigorously bounded geometric bins.
// Method 0: quadratic sign and Frobenius. Method 1: gcd degree via modular powering.
#include <gmpxx.h>
#include <cstdint>
#include <cassert>
#include <fstream>
#include <iostream>
#include <vector>
#include <array>
#include <algorithm>
using namespace std;
using U=uint64_t; using V=array<U,3>;
U modpow(U a,U b,U p){U r=1;while(b){if(b&1)r=r*a%p;a=a*a%p;b/=2;}return r;}
V prod(V x,V y,V f,U p){
 U t[5]={};for(int i=0;i<3;i++)for(int j=0;j<3;j++)t[i+j]+=x[i]*y[j];
 for(int k=4;k>=3;k--){U a=t[k]%p;for(int j=0;j<3;j++)t[k-3+j]+=a*f[j];}
 return {t[0]%p,t[1]%p,t[2]%p};
}
int main(int argc,char**argv){
 assert(argc==3);int method=atoi(argv[1]);ifstream in(argv[2]);mpz_class a,b,c,d,D;in>>a>>b>>c>>d>>D;
 const U cap=536870912;vector<bool> prime(cap+1,true);
 for(U p=2;p*p<=cap;p++)if(prime[p])for(U q=p*p;q<=cap;q+=p)prime[q]=false;
 U lo=1000001;
 while(lo<=cap){
 U hi=min(cap,lo+lo/2048); int counts[3]={};
 for(U p=lo;p<=hi;p++)if(prime[p]){
 U disc=mpz_fdiv_ui(D.get_mpz_t(),p);assert(disc);
 U l=mpz_fdiv_ui(a.get_mpz_t(),p);assert(l);
 if(!method && modpow(disc,(p-1)/2,p)==p-1){counts[1]++;continue;}
 U iv=modpow(l,p-2,p);V f{};const mpz_class* v[3]={&d,&c,&b};
 for(int j=0;j<3;j++)f[j]=(p-mpz_fdiv_ui(v[j]->get_mpz_t(),p))*iv%p;
 V x={0,1,0},z={1,0,0};U n=p;
 while(n){if(n&1)z=prod(z,x,f,p);n/=2;if(n)x=prod(x,x,f,p);}
 if(z==V{0,1,0}){counts[0]++;continue;}
 if(!method){counts[2]++;continue;}
 // With squarefree f and x^p != x, gcd has degree 0 or 1.
 z[1]=(z[1]+p-1)%p;
 U root=0;bool has=false;
 if(z[2]){
 U inv=modpow(z[2],p-2,p),g=z[1]*inv%p,h=z[0]*inv%p;
 // f=X^3-f2 X^2-f1 X-f0; reduce by X^2+gX+h.
 U A=((g+f[2])*g%p+2*p-h-f[1])%p,C=((g+f[2])*h%p+p-f[0])%p;
 if(A){root=(p-C)*modpow(A,p-2,p)%p;has=((root+g)*root+h)%p==0;}
 else assert(C);
 }else if(z[1]){root=(p-z[0])*modpow(z[1],p-2,p)%p;
 has=(((root+p-f[2])*root%p+p-f[1])*root%p+p-f[0])%p==0;}
 counts[has?1:2]++;
 }
 cout<<lo<<" "<<hi<<" "<<counts[0]<<" "<<counts[1]<<" "<<counts[2]<<"\n";lo=hi+1;
 }
}
