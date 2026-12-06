#include <cstdio>
#include <vector>
#include <queue>
#include <cassert>
#include <cstdint>
using namespace std;using U=uint32_t;
U get(FILE*f){U x;assert(fread(&x,4,1,f));return x;}
int main(){FILE*f=fopen("work/rank.bin","rb");U n=get(f),m=get(f);for(int i=0;i<3;i++)get(f);
 vector<U>off(n+1),pos(m+1),all,x(n),left(n);vector<char>known(m);
 FILE*c=fopen("work/pivotcols.u32","rb");U t;while(fread(&t,4,1,c)==1)known[t]=1;
 queue<U>q;for(U i=0;i<n;i++){U l=get(f);while(l--){t=get(f);all.push_back(t);pos[t+1]++;if(!known[t]){left[i]++;x[i]^=t;}}
 off[i+1]=all.size();if(left[i]==1)q.push(i);}
 for(U i=1;i<=m;i++)pos[i]+=pos[i-1];vector<U>cur=pos,inc(all.size());
 for(U i=0;i<n;i++)for(U j=off[i];j<off[i+1];j++)inc[cur[all[j]]++]=i;
 FILE*out=fopen("work/closure.u32","wb");int count=0;
 while(!q.empty()){U i=q.front();q.pop();if(left[i]!=1)continue;U col=x[i];assert(!known[col]);known[col]=1;count++;
 fwrite(&i,4,1,out);for(U j=pos[col];j<pos[col+1];j++){U r=inc[j];assert(left[r]);x[r]^=col;if(--left[r]==1)q.push(r);}}
 fclose(out);int missing=0;for(auto b:known)missing+=!b;
 printf("one-unknown eliminations %d missing %d of %u\n",count,missing,m);
 FILE*g=fopen("work/known.bin","wb");fwrite(known.data(),1,m,g);fclose(g);
}
