#include <gmpxx.h>
#include <iostream>
#include <vector>
#include <algorithm>
#include <string>
using namespace std;
using U=unsigned long;U hub=1748933, rt=216793;
U powm(U a,U e,U p){U z=1;for(;e;e>>=1,a=a*a%p)if(e&1)z=z*a%p;return z;}
int main(int argc,char**argv){
 int n=stoi(argv[1]); bool ter=stoi(argv[2]);mpz_class a(argv[3]),b(argv[4]),c(argv[5]),d(argv[6]);
 mpz_class start=ter?mpz_class(0):mpz_class("453974106541"); // use v=w=1 in the unrestricted ternary family
 U vv=1; if(argc>7){hub=stoul(argv[7]);vv=stoul(argv[8]);}
 auto um=[&](const mpz_class&v,U p){return mpz_fdiv_ui(v.get_mpz_t(),p);};
 auto root=[&](U p,U t)->U{if(!ter)return t*vv%p;U B=t==p?(p-um(b,p))%p:um(a,p)*t%p;
 U G=t==p?(p-um(c,p))%p:((um(a,p)*t+um(b,p))%p)*t%p;
 return (p-(B+G)%p)%p;};
 if(argc>9)start=mpz_class(argv[9]);
 start+= (root(hub,rt)+hub-um(start,hub))%hub;
 vector<mpz_class> v(n);
 for(int k=0;k<n;k++){
   mpz_class x=start+hub*k;mpz_class z;
   if(!ter)z=((a*x+b*vv)*x+c*vv*vv)*x+d*vv*vv*vv;
   else z=x*((x-b-c)*(x-c)+a*(c+d))+a*d*((x-c)+(c+d))-(a*d+b*d)*(a-(x-b-c));
   v[k]=abs(z);if(v[k]==0 || !mpz_divisible_ui_p(v[k].get_mpz_t(),hub))return 1;
   mpz_divexact_ui(v[k].get_mpz_t(),v[k].get_mpz_t(),hub);
 }
 string line;while(getline(cin,line)){size_t sep=line.find(':');U p=stoul(line.substr(0,sep)),t=stoul(line.substr(sep+1));
   if(p==hub || (!ter && p==t))continue;
   U z=(root(p,t)+p-um(start,p))%p;U k0=z*powm(hub%p,p-2,p)%p;
   for(U k=k0;k<(U)n;k+=p){auto z=v[k].get_mpz_t();while(mpz_divisible_ui_p(z,p))mpz_divexact_ui(z,z,p);}
 }
 vector<int> ix(n);for(int i=0;i<n;i++)ix[i]=i;
 partial_sort(ix.begin(),ix.begin()+min(300,n),ix.end(),[&](int i,int j){return v[i]<v[j];});
 for(int j=0;j<min(300,n);j++){int k=ix[j];if(!ter && vv>1 && mpz_gcd_ui(NULL,(mpz_class(start+hub*k)).get_mpz_t(),vv)>1)continue;cout<<start+hub*k<<" "<<v[k]<<"\n";}
}
