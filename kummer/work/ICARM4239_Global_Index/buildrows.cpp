#include <cstdio>
#include <vector>
#include <algorithm>
#include <cstdint>
#include <cassert>
using namespace std;
using U=uint32_t;
U readu(){U t;assert(fread(&t,4,1,stdin)==1);return t;}
int main(){
 U nr=readu(),nc=readu(),nl=readu(),ops=readu(),np=readu();
 vector<vector<U>> R(nr);for(auto& row:R){row.resize(readu());assert(fread(row.data(),4,row.size(),stdin)==row.size());sort(row.begin(),row.end());}
 vector<U> tmp;for(U i=0;i<ops;i++){U d=readu(),s=readu();tmp.clear();set_symmetric_difference(R[d].begin(),R[d].end(),R[s].begin(),R[s].end(),back_inserter(tmp));R[d].swap(tmp);}
 vector<U> selected(nr),used(nc);vector<U> P;for(U t=0;t<np;t++){U j=readu();selected[j]=1;P.push_back(j);for(U c:R[j])used[c]=1;}
 FILE* f=fopen("work/pivotcols.u32","wb");for(U i=0;i<nc;i++)if(used[i])fwrite(&i,4,1,f);fclose(f);
 f=fopen("work/pivotrows.bin","wb");fwrite(&nc,4,1,f);fwrite(&np,4,1,f);vector<U> cs(nc);
 for(U j:P){U n=R[j].size();fwrite(&n,4,1,f);fwrite(R[j].data(),4,n,f);for(auto c:R[j])cs[c]++;}fclose(f);
 vector<unsigned long long>deg(21);unsigned long long nn=0;for(auto x:cs)if(x){deg[min(20u,x)]++;nn+=x;}
 fprintf(stderr,"COL degrees / NNZ %llu: ",nn);for(auto i:deg)fprintf(stderr,"%llu ",i);fprintf(stderr,"\n");
}
