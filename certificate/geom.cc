#include <cstdint>
#ifdef __BMI2__
#include <immintrin.h>
#else
static inline uint64_t _pext_u64(uint64_t x,uint64_t mask){uint64_t v=0,p=1;while(mask){auto m=mask&-mask;if(x&m)v|=p;mask-=m;p<<=1;}return v;}
#endif
extern "C" void six(int n,uint64_t *ww,uint64_t *m,uint16_t *perm,int16_t *root,uint16_t *lookup,uint32_t *out){for(int h=0;h<n;++h){const auto lo=ww[2*h],hi=ww[2*h+1];for(int t=0;t<28;++t){int e[3];for(int i=0;i<3;++i){int u=t*3+i;int w=(int)(_pext_u64(lo,m[2*u])|(_pext_u64(hi,m[2*u+1])<<__builtin_popcountll(m[2*u])));e[i]=perm[1024*u+w];}int s=e[0];const auto *cc=lookup+1024*s;out[28*h+t]=(((int)root[s]<<20)+(cc[e[1]]<<10)+cc[e[2]]);}}}
