#include <cmath>
#include <algorithm>
#include <cstdio>
#include <vector>
#include <array>
#include <complex>
#include <cstdint>
using namespace std;
#ifdef _WIN32
#define EXPORTED __declspec(dllexport)
#else
#define EXPORTED
#endif
using c=complex<double>;
struct row { int a,b; double coef; };
struct power {c u,v,w;};
array<vector<row>,27> rows;
array<long long,27> sizes;
array<array<int,3>,45760> tri;
int idx[64][64][64];
void dfs(int* ids, int* h,int low,int m,const int16_t* Y,const int* p){
 if(m==5){
    int j=0;
    for(int i=0;i<6;++i) j|=(3-h[i])<<i;
    if(j<low||ids[0]+j>63)return;
    ids[5]=j;
    int rep=0,mult=720,cc=1;
    for(int k=0;k<6;++k){
        int patt=0;
        for(int i=0;i<6;++i)patt|=((ids[i]>>k)&1)<<i;
        rep=rep*10+p[patt];
        if(k&&ids[k]==ids[k-1]){cc++;mult/=cc;}else cc=1;
    }
    int kind=Y[rep];
    int cmp=0;
    for(int k=0;k<3;k++)if(ids[k]+ids[5-k]!=63){cmp=ids[k]+ids[5-k]-63;break;}
    if(cmp>0)return;if(cmp<0)mult*=2;
    rows[kind].push_back({idx[ids[0]][ids[1]][ids[2]],idx[ids[3]][ids[4]][ids[5]],(double)mult});
    sizes[kind]+=mult;
    return;
 }
 int must=0,ban=0;
 for(int i=0;i<6;++i){if(h[i]==3)ban|=1<<i;if(3-h[i]==6-m)must|=1<<i;}
 for(int j=low;j<(m==0?32:64);++j){
    if((j&ban)||((j&must)!=must))continue;
    ids[m]=j;
    for(int i=0;i<6;++i)h[i]+=(j>>i)&1;
    dfs(ids,h,j,m+1,Y,p);
    for(int i=0;i<6;++i)h[i]-=(j>>i)&1;
 }
}
extern "C" EXPORTED int init(const int16_t* Y,const int* p,long long* out){
 int n=0;
 for(int i=0;i<64;++i)for(int j=i;j<64;++j)for(int k=j;k<64;++k){tri[n]={i,j,k};idx[i][j][k]=n++;}
 int ids[6]={},h[6]={};
 for(int i=0;i<27;++i)rows[i].clear();
 sizes.fill(0);
 dfs(ids,h,0,0,Y,p);
 int count=0;
 for(int i=0;i<27;++i){out[i]=sizes[i];count+=rows[i].size();}
 return count;
}
vector<power> V(45760),G(45760);
extern "C" EXPORTED void calc(const double* u,const double* coeff,double* vals,double* grad){
 c x[64],y[64],g[64]={},h[64]={};
 for(int i=0;i<32;++i){x[i]=c(u[i],u[i+32]);x[63-i]=conj(x[i]);y[i]=c(u[i+64],u[i+96]);y[63-i]=conj(y[i]);}
 for(int i=0;i<45760;++i){
    int a=tri[i][0],b=tri[i][1],d=tri[i][2];
    c p=x[a]*x[b],q=x[a]*y[b]+x[b]*y[a],r=y[a]*y[b];
    V[i]={p*x[d],q*x[d]+p*y[d],r*x[d]+q*y[d]};
 }
 if(coeff)fill(G.begin(),G.end(),power{});
 for(int i=0;i<27;++i){
    double v=0;
    if(!coeff){
      for(auto t:rows[i]){
        auto &a=V[t.a],&b=V[t.b];
        v+=t.coef*real(a.u*b.w+a.v*b.v+a.w*b.u);
      }
      vals[i]=v/(24.*sizes[i]);
    }else{
      double m=coeff[i]/(24.*sizes[i]);
      for(auto t:rows[i]){
       auto &a=V[t.a],&b=V[t.b],&l=G[t.a],&r=G[t.b];double z=t.coef*m;
       l.u+=z*b.w;l.v+=z*b.v;l.w+=z*b.u;
       r.u+=z*a.w;r.v+=z*a.v;r.w+=z*a.u;
      }
    }
 }
 if(!coeff)return;
 for(int i=0;i<45760;++i){
    auto z=G[i];
    for(int j=0;j<3;++j){
      int a=tri[i][j],b=tri[i][(j+1)%3],d=tri[i][(j+2)%3];
      c p=x[b]*x[d],q=x[b]*y[d]+x[d]*y[b],r=y[b]*y[d];
      g[a]+=p*z.u+q*z.v+r*z.w;
      h[a]+=p*z.v+q*z.w;
    }
 }
 for(int i=0;i<32;++i){
    c a=g[i]+conj(g[63-i]),b=h[i]+conj(h[63-i]);
    grad[i]=real(a);grad[i+32]=-imag(a);grad[i+64]=real(b);grad[i+96]=-imag(b);
 }
}

