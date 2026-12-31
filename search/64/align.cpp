#include <algorithm>
#include <vector>
#include <unordered_map>
#include <cassert>
#include <cstdint>
#include <stdexcept>
#include <cstdio>
using namespace std;
using i128=__int128;
using i64=int64_t;
using key=uint64_t;
static_assert(sizeof(int)==4);
#ifdef _WIN32
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif 
unordered_map<key,int> classes;
vector<i128> result;
API int setup(int n,int m,key* labels,int* ids){
    result.assign(n,0);
    classes.clear();
    for(int i=0;i<m;i++){
       if(ids[i]<0||ids[i]>=n)return 1;
       auto v=classes.emplace(labels[i],ids[i]);
       if(v.first->second!=ids[i])return 2;
    }
    return 0;
}
API int expand(int n,int d,int* W,int* ip,int* ix,i64* U,i64* G){
    vector<int> M(size_t(n)*n);
    for(int a=0;a<n;a++)for(int b=0;b<=a;b++){
       int x[8],s=W[5*a+4];
       for(int j=0;j<4;j++){
          x[j]=W[a*5+j]^s;
          x[4+j]=W[b*5+j]^31^s;
       }
       sort(x,x+8);
       key t=W[b*5+4]^31^s;
       for(int j=0;j<8;j++)t=t*32+x[j];
       auto v=classes.find(t);
       if(v==classes.end())return 3;
       M[size_t(a)*n+b]=M[size_t(b)*n+a]=v->second;
    }
    for(int a=0;a<d;a++)for(int b=0;b<=a;b++){
       i128 factor=(i128)G[size_t(a)*d+b]*(a==b?1:2);
       for(int i=ip[a];i<ip[a+1];i++){
           i128 left;
           if(__builtin_mul_overflow(factor,(i128)U[i],&left))return 4;
           int* row=&M[size_t(ix[i])*n];
           for(int j=ip[b];j<ip[b+1];j++){
              i128 value;
              if(__builtin_mul_overflow(left,(i128)U[j],&value))return 5;
              i128& target=result[row[ix[j]]];
              if(__builtin_add_overflow(value,target,&target))return 6;
           }
       }
    }
    return 0;
}
API void finish(uint64_t* dst){
    for(size_t j=0;j<result.size();j++){
       __uint128_t u=(__uint128_t)result[j];
       dst[2*j]=(uint64_t)u;dst[2*j+1]=(uint64_t)(u>>64);
    }
}


