// Evaluate the first unit diagonal at each maximal-order residue homomorphism.
#include <gmpxx.h>
#include <array>
#include <fstream>
#include <iostream>
#include <cstdlib>
#include <cassert>
#include <cstdint>
#include <string>
using namespace std;
using U=uint64_t;
U power(U a,U b,U p){U s=1;while(b){if(b&1)s=s*a%p;a=a*a%p;b>>=1;}return s;}
U mod(const mpz_class& x,U p){return mpz_fdiv_ui(x.get_mpz_t(),p);}
int main(){
 ifstream field("work/abcd.txt"),diags("work/diag.txt"),dy("work/dyadic.txt");
 mpz_class a,b,c,d;field>>a>>b>>c>>d;
 mpz_class q[21][3][3];
 for(auto &m:q)for(auto &v:m)for(auto &x:v)diags>>x;
 assert(!diags.fail());uint32_t wb[2];dy>>wb[0]>>wb[1];
 ifstream labels("work/ICARM4239_Global_Index/work/labels.txt"); ofstream out("work/prime_words.u32",ios::binary);
 uint64_t nb=0,trials[3]={}; string line;
 auto evaluate=[&](const string& l){
    char* e=nullptr;U p=strtoull(l.c_str(),&e,10);assert(*e==':');U t=strtoul(e+1,&e,10);assert(*e==0);
    uint32_t word=0;
    if(p==2)word=wb[t==2];else {
       U u,v;if(t==p){u=(p-mod(b,p))%p;v=(p-mod(c,p))%p;}else{u=mod(a,p)*t%p;v=(u+mod(b,p))*t%p;}
       for(int j=0;j<21;j++){
          bool hit=false;
          for(int k=0;k<3;k++){
             auto &s=q[j][k];U g=(mod(s[0],p)+u*mod(s[1],p)+v*mod(s[2],p))%p;
             if(!g)continue;
             U e=power(g,(p-1)/2,p);assert(e==1||e==p-1);
             word|=(uint32_t)(e!=1)<<j;trials[k]++;hit=true;break;
          }
          assert(hit);
       }
    }
    out.write((char*)&word,4);nb++;
 };
 while(getline(labels,line))evaluate(line);
 evaluate("15389161:12840333");assert(nb==1453302);out.close();
 cout<<"labels "<<nb<<" first/second/third unit diagonal "<<trials[0]<<" "<<trials[1]<<" "<<trials[2]<<"\n";
}
