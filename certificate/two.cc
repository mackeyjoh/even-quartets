#include <cstdint>
#include <cstring>
#ifdef __BMI2__
#include <immintrin.h>
#else
static inline uint64_t _pext_u64(uint64_t x,uint64_t mask){uint64_t o=0,p=1;while(mask){auto m=mask&-mask;if(x&m)o|=p;mask-=m;p<<=1;}return o;}
#endif
extern "C" void go(int n,int nr,uint64_t *word,uint64_t *m,unsigned char *tab,uint16_t *pp,unsigned char *orb,uint16_t *out){for(int h=0;h<n;++h){unsigned char tmp[560];for(int j=0;j<56;j++){int w=_pext_u64(word[2*h],m[2*j])|(_pext_u64(word[2*h+1],m[2*j+1])<<__builtin_popcountll(m[2*j]));memcpy(tmp+10*j,tab+(j*32+w)*10,10);}uint16_t *v=out+nr*h;memset(v,0,2*nr);for(int j=0;j<280;j++)++v[orb[8*tmp[pp[2*j]]+tmp[pp[2*j+1]]]];}}
