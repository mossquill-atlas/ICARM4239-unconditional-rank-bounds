// Evaluate source generators at fixed good degree-one probes, with valuations removed.
#include <gmpxx.h>
#include <fstream>
#include <string>
#include <vector>
#include <cstdlib>
#include <cassert>
#include <iostream>
#include <cstdint>
using namespace std;using U=uint64_t;using S=int64_t;
struct Probe {S p,t,der;vector<U> nonres;};
int main(int argc,char** argv){
 ifstream input("work/ICARM4239_Global_Index/work/rel.in"),fld("work/abcd.txt"),pr(argc>1?argv[1]:"work/probes.txt");
 ofstream out(argc>2?argv[2]:"work/source_obs.u64",ios::binary);mpz_class a,b,c,d;fld>>a>>b>>c>>d;
 vector<Probe> ps;S p,t;
 while(pr>>p>>t){
    mpz_class dd=(3*a*t+2*b)*t+c;Probe s={p,t,(S)mpz_fdiv_ui(dd.get_mpz_t(),p),vector<U>(p/64+1,~U(0))};
    assert(s.der);for(S i=1;i<=p/2;i++){U v=i*i%p;s.nonres[v/64]&=~(U(1)<<(v%64));};ps.push_back(s);
 }
 assert(ps.size()==64);string l;uint32_t count=0;U exceptions=0;
 while(getline(input,l)){
    if(l[0]!='[')continue;
    char *end;S x=strtoll(l.c_str()+1,&end,10),y=0;bool rational=*end==']';
    if(!rational){assert(*end==',');y=strtoll(end+1,&end,10);assert(*end==',');}
    U word=0;mpz_class ff=0;
    for(unsigned j=0;j<ps.size();j++){
       const auto& s=ps[j];S rem=(x%s.p-(y%s.p)*s.t)%s.p;rem=(rem+s.p)%s.p;
       if(rem==0){
          if(rational){assert(x==s.p);rem=1;}
          else {assert(y%s.p);if(!ff){mpz_class xx((long)x),yy((long)y);ff=((a*xx+b*yy)*xx+c*yy*yy)*xx+d*yy*yy*yy;}
             mpz_class u=ff;assert(u);while(mpz_divisible_ui_p(u.get_mpz_t(),s.p))mpz_divexact_ui(u.get_mpz_t(),u.get_mpz_t(),s.p);
             rem=mpz_fdiv_ui(u.get_mpz_t(),s.p)*s.der%s.p;exceptions++;
          }
       }
       word|=((s.nonres[rem/64]>>(rem%64))&1)<<j;
    }
    out.write((char*)&word,8);count++;
 }
 assert(count==1453304);cout<<"source rows "<<count<<" normalized nonrational exceptional residues "<<exceptions<<"\n";
}
