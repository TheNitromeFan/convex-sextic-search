#include <array>
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <unordered_map>
#include <vector>
#include <cassert>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif
using namespace std;
using u64=uint64_t;

struct action{int val; int eq; uint8_t a[256];};
action act[128][256];
unordered_map<u64,int> M;
vector<u64> keys;
static_assert(sizeof(int)==4);
void init(){
 for(int t=0;t<128;t++){
  for(int b=0;b<256;b++){
    int p[8];for(int i=0;i<8;i++)p[i]=i;
    for(int j=0,k;j<8;j=k){
      k=j+1;while(k<8&&(t>>(k-1)&1))k++;
      stable_sort(p+j,p+k,[b](int x,int y){return (b>>x&1)>(b>>y&1);});
    }
    auto &h=act[t][b];
    for(int c=0;c<256;c++){
      int v=0;
      for(int j=0;j<8;j++)v|=(c>>p[j]&1)<<j;
      h.a[c]=v;
    }
    h.val=h.a[b]; h.eq=t&~(h.val^(h.val>>1));
  }
 }
}
template<int n>
inline u64 canon(const int *v,int t){
 int best=999;
 for(int i=0;i<n;i++)best=min(best,(v[i]&256)+act[t][v[i]&255].val);
 if(n==1)return best;
 if(!t){
   int w[6]={};copy(v,v+n,w);sort(w,w+n);
   u64 q=0;for(int i=0;i<n;i++)q=q*512+w[i];
   return q;
 }
 u64 z=~u64(0);
 for(int i=0;i<n;i++){
   auto &h=act[t][v[i]&255];
   if((v[i]&256)+h.val!=best)continue;
   bool skip=false;
   for(int j=0;j<i;j++) if(v[j]==v[i]){skip=true;break;}
   if(skip)continue;
   int w[6];int k=0;
   for(int j=0;j<n;j++)if(j!=i)w[k++]=(v[j]&256)+h.a[v[j]&255];
   z=min(z,canon<n-1>(w,h.eq));
 }
 return ((u64)best<<(9*(n-1)))+z;
}
template<> inline u64 canon<0>(const int*,int){return 0;}
int ident(int *v){
 u64 a=canon<6>(v,127);
 for(int j=0;j<6;j++)if(v[j]>=256)v[j]^=255;
 u64 b=canon<6>(v,127);
 u64 s=min(a,b);
 auto p=M.emplace(s,(int)keys.size());
 if(p.second)keys.push_back(s);
 return p.first->second;
}
int put(int r,int t,int s,uint8_t*W,uint8_t*Z,int*G,int*I){
 for(int i=0;i<r;i++)for(int j=0;j<t;j++)for(int k=0;k<s;k++){
  int v[6];
  for(int a=0;a<6;a++){
    int x=W[6*i+a], y=Z[6*j+G[6*k+a]];
    v[a]=((x&15)+((31-y)<<4))^((x&16)?511:0);
  }
  *I++=ident(v);
 }
 return keys.size();
}

int main(){
#ifdef _WIN32
 _setmode(_fileno(stdin),_O_BINARY);
 _setmode(_fileno(stdout),_O_BINARY);
#endif
 init();
 int h[3];
 while(fread(h,sizeof(int),3,stdin)==3){
   int r=h[0],t=h[1],s=h[2];
   if(!r){
     if(keys.size()!=114937)return 2;
     return fwrite(keys.data(),sizeof(u64),keys.size(),stdout)==keys.size()?0:3;
   }
   if(r<1||t<1||s<1||r>600||t>600||s>720)return 4;
   vector<uint8_t> W(6*r), Z(6*t);
   vector<int> G(6*s), I(r*t*s);
   if(fread(W.data(),1,W.size(),stdin)!=W.size()||
      fread(Z.data(),1,Z.size(),stdin)!=Z.size()||
      fread(G.data(),sizeof(int),G.size(),stdin)!=G.size())return 5;
   int nc=put(r,t,s,W.data(),Z.data(),G.data(),I.data());
   if(fwrite(&nc,sizeof(int),1,stdout)!=1||
      fwrite(I.data(),sizeof(int),I.size(),stdout)!=I.size())return 6;
   fflush(stdout);
 }
 return 7;
}



