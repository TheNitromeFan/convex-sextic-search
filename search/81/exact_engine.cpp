#include <algorithm>
#include <cstdint>
#include <vector>
#ifdef _WIN32
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif

// Integer arithmetic is safe when the caller checks the product of the four
// sums of absolute local coefficients is at most INT64_MAX.
API void contract4_integer(const int16_t* lookup,const int* lengths,const int* ids,const int64_t* w,int64_t* out) {
 for(int i=0;i<lengths[0];++i) for(int j=0;j<lengths[1];++j) {
  const int a0=ids[i],b0=ids[105+j];const int64_t v0=w[i]*w[105+j];
  for(int k=0;k<lengths[2];++k) {const int c0=ids[210+k];const int64_t v1=v0*w[210+k];
   for(int l=0;l<lengths[3];++l) {
    int a=a0,b=b0,c=c0,d=ids[315+l];
    if(a>b)std::swap(a,b);if(c>d)std::swap(c,d);if(a>c)std::swap(a,c);if(b>d)std::swap(b,d);if(b>c)std::swap(b,c);
    int idx=lookup[((a*105+b)*105+c)*105+d];
    out[idx]+=v1*w[315+l];
   }
  }
 }
}

// Connected components under generators of S_8 (all X slots),
// and S_4 (tensor modes, represented by sorting). No numerical arithmetic.
API int build_orbit_lookup(int16_t* lookup,const int* gens,int* representatives) {
 const int count=105*105*105*105;std::fill(lookup,lookup+count,int16_t(-1));
 int orbit=0;std::vector<int> queue;
 for(int a=0;a<105;++a)for(int b=a;b<105;++b)for(int c=b;c<105;++c)for(int d=c;d<105;++d) {
  int code=((a*105+b)*105+c)*105+d;if(lookup[code]>=0)continue;
  if(orbit>=6000)return -1;
  representatives[4*orbit]=a;representatives[4*orbit+1]=b;representatives[4*orbit+2]=c;representatives[4*orbit+3]=d;
  queue.clear();queue.push_back(code);lookup[code]=int16_t(orbit);
  for(size_t k=0;k<queue.size();++k) {
   int p=queue[k],v[4];for(int j=3;j>=0;--j){v[j]=p%105;p/=105;}
   for(int g=0;g<7;++g) {
    int q[4];for(int j=0;j<4;++j)q[j]=gens[g*105+v[j]];std::sort(q,q+4);
    int cc=((q[0]*105+q[1])*105+q[2])*105+q[3];
    if(lookup[cc]<0){lookup[cc]=int16_t(orbit);queue.push_back(cc);}
   }
  }
  ++orbit;
 }
 return orbit;
}
