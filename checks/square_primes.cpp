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
 assert(argc==4);std::ifstream in(argv[1]);mpz_class a,b,c,d,D;in>>a>>b>>c>>d>>D;
 const U cap=1<<25;std::ifstream sup(argv[2],std::ios::binary);
 std::vector<unsigned char> labels(cap+1);sup.read((char*)labels.data(),cap+1);assert(sup.gcount()==cap+1);
 vector<bool> prime(cap+1,true);for(U p=2;p*p<=cap;p++)if(prime[p])for(U q=p*p;q<=cap;q+=p)prime[q]=false;
 FILE*f=fopen(argv[3],"wb");assert(f);uint64_t total=0;
 for(U p=1000001;p<=cap;p++)if(prime[p]){
  U disc=mpz_fdiv_ui(D.get_mpz_t(),p),l=mpz_fdiv_ui(a.get_mpz_t(),p);assert(disc&&l);
  int n=labels[p],num=0;
  if(modpow(disc,(p-1)/2,p)==p-1){assert(n<=1);num=1-n;}
  else{
   bool full=n>0;
   if(!full){
    U iv=modpow(l,p-2,p);V f{};const mpz_class* co[3]={&d,&c,&b};
    for(int j=0;j<3;j++)f[j]=(p-mpz_fdiv_ui(co[j]->get_mpz_t(),p))*iv%p;
    V x={0,1,0},z={1,0,0};for(U e=p;e;e>>=1){if(e&1)z=prod(z,x,f,p);if(e>1)x=prod(x,x,f,p);}full=z==V{0,1,0};
   }
   num=(full&&n<2)?3-n:0;
  }
  if(num){uint32_t w=p*4+num;fwrite(&w,4,1,f);total+=num;}
 }
 fclose(f);std::cerr<<"admissible square ideals "<<total<<"\n";
}
