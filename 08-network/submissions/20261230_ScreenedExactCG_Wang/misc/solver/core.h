#pragma once
#include <immintrin.h>
#include <cstdint>
#include <cstring>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <algorithm>
#include <vector>
#include <string>
#include <chrono>
typedef uint8_t u8; typedef uint16_t u16; typedef uint32_t u32; typedef uint64_t u64;
struct Rng{u64 s[2];
  Rng(u64 seed=1){u64 z=seed*0x9E3779B97F4A7C15ull+0x1234567;for(int i=0;i<2;i++){z+=0x9E3779B97F4A7C15ull;u64 x=z;x=(x^(x>>30))*0xBF58476D1CE4E5B9ull;x=(x^(x>>27))*0x94D049BB133111EBull;s[i]=x^(x>>31);}}
  inline u64 next(){u64 a=s[0],b=s[1];s[0]=b;a^=a<<23;s[1]=a^b^(a>>17)^(b>>26);return s[1]+b;}
  inline u32 below(u32 n){return (u32)(((next()>>32)*(u64)n)>>32);}
  inline double uni(){return ((next()>>11)+0.5)*(1.0/9007199254740992.0);}
};
#ifndef NN
#define NN 24
#endif
constexpr int N=NN, M=2*NN;
alignas(64) static u16 T[N][32];
static u32 Tpos[N];
static u32 Tsum;
static double nowsec(){return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();}

static void load_demand(const char*fn){
  FILE*f=fopen(fn,"r"); if(!f){perror(fn);exit(1);} char buf[4096]; memset(T,0,sizeof T); int rows=0;
  while(fgets(buf,sizeof buf,f)){ if(buf[0]!='|')continue; int r=atoi(buf+1); if(r<1||r>N)continue;
    char*p=strchr(buf+1,'|')+1; for(int j=0;j<N;j++){T[r-1][j]=strtol(p,&p,10); while(*p==' '||*p==',')p++;} rows++; }
  fclose(f); if(rows!=N){fprintf(stderr,"bad demand\n");exit(1);}
  Tsum=0; for(int i=0;i<N;i++){Tpos[i]=0;for(int j=0;j<N;j++){Tsum+=T[i][j]; if(T[i][j])Tpos[i]|=1u<<j;}}
}
static inline u32 hsum_epi16(__m512i v){ return _mm512_reduce_add_epi32(_mm512_madd_epi16(v,_mm512_set1_epi16(1))); }

// arcs: e=2*i+p, tail e/2, head h[e]. q: integer lengths, sum<=65000.
// returns sum T*dist ; load (if GRAD) filled; feasible=false when some demand pair is unreachable
template<bool GRAD> static inline u32 evalq(const u8*h,const u16*q,u16*load,bool&feas){
  alignas(64) u16 D[N][32]; u32 mk[N][N];
  const __m512i inf=_mm512_set1_epi16(-1);
  for(int i=0;i<N;i++)_mm512_store_si512(D[i],inf);
  for(int i=0;i<N;i++){D[i][h[2*i]]=q[2*i];D[i][h[2*i+1]]=q[2*i+1];D[i][i]=0;}
  for(int k=0;k<N;k++){
    __m512i rk=_mm512_load_si512(D[k]);
    for(int i=0;i<N;i++){
      u16 dik=D[i][k];
      if(GRAD) mk[k][i]=0;
      if(dik==65535||i==k)continue;
      __m512i di=_mm512_load_si512(D[i]);
      __m512i c=_mm512_adds_epu16(_mm512_set1_epi16(dik),rk);
      if(GRAD){ __mmask32 m=_mm512_cmplt_epu16_mask(c,di); mk[k][i]=m; _mm512_store_si512(D[i],_mm512_mask_mov_epi16(di,m,c)); }
      else _mm512_store_si512(D[i],_mm512_min_epu16(c,di));
    }
  }
  __m512i acc=_mm512_setzero_si512(); const __m512i off=_mm512_set1_epi16((short)0x8000); u32 bad=0;
  for(int i=0;i<N;i++){ __m512i d=_mm512_load_si512(D[i]); bad|=_mm512_cmpeq_epi16_mask(d,inf)&Tpos[i];
    acc=_mm512_dpwssd_epi32(acc,_mm512_xor_si512(d,off),_mm512_load_si512(T[i])); }
  feas=!bad;
  u32 val=(u32)(_mm512_reduce_add_epi32(acc))+32768u*Tsum;
  if(bad) return 0xffffffffu;
  if(GRAD){
    alignas(64) u16 F[N][32]; memcpy(F,T,sizeof T);
    for(int k=N-1;k>=0;k--){
      __m512i a=_mm512_load_si512(F[k]);
      for(int i=0;i<N;i++){ u32 m=mk[k][i]; if(!m)continue;
        __m512i f=_mm512_load_si512(F[i]); __m512i v=_mm512_maskz_mov_epi16(m,f);
        u32 s=hsum_epi16(v); if(!s)continue;
        a=_mm512_add_epi16(a,v);
        f=_mm512_mask_mov_epi16(f,m,_mm512_setzero_si512());
        f=_mm512_mask_add_epi16(f,1u<<k,f,_mm512_set1_epi16(s));
        _mm512_store_si512(F[i],f);
      }
      _mm512_store_si512(F[k],a);
    }
    for(int i=0;i<N;i++){load[2*i]=F[i][h[2*i]];load[2*i+1]=F[i][h[2*i+1]];}
  }
  return val;
}
constexpr int MV=(M+15)/16;
struct alignas(64) Wts{ float w[MV*16]; };
static inline __m512 exp512(__m512 x){
  x=_mm512_max_ps(_mm512_min_ps(x,_mm512_set1_ps(8.f)),_mm512_set1_ps(-8.f));
  __m512 t=_mm512_mul_ps(x,_mm512_set1_ps(1.44269504f)); __m512 r=_mm512_roundscale_ps(t,0); __m512 f=_mm512_sub_ps(t,r);
  __m512 p=_mm512_set1_ps(0.0013333558f); p=_mm512_fmadd_ps(p,f,_mm512_set1_ps(0.0096181291f)); p=_mm512_fmadd_ps(p,f,_mm512_set1_ps(0.0555041087f));
  p=_mm512_fmadd_ps(p,f,_mm512_set1_ps(0.2402265070f)); p=_mm512_fmadd_ps(p,f,_mm512_set1_ps(0.6931471806f)); p=_mm512_fmadd_ps(p,f,_mm512_set1_ps(1.f));
  return _mm512_scalef_ps(p,r);
}
constexpr float QS=65000.f;
// quantise, return integer sum
static inline u32 quant(const Wts&w,u16*q){
  __m512i tot=_mm512_setzero_si512();
  for(int b=0;b<MV;b++){ __m512i v=_mm512_cvtps_epi32(_mm512_mul_ps(_mm512_load_ps(w.w+16*b),_mm512_set1_ps(QS))); tot=_mm512_add_epi32(tot,v); _mm256_storeu_si256((__m256i*)(q+16*b),_mm512_cvtepi32_epi16(v)); }
  return _mm512_reduce_add_epi32(tot);
}
static inline void normalise(Wts&w){
  __m512 s=_mm512_setzero_ps(); for(int b=0;b<MV;b++)s=_mm512_add_ps(s,_mm512_load_ps(w.w+16*b));
  __m512 r=_mm512_set1_ps(1.f/_mm512_reduce_add_ps(s)); for(int b=0;b<MV;b++)_mm512_store_ps(w.w+16*b,_mm512_mul_ps(_mm512_load_ps(w.w+16*b),r));
}
constexpr float WMIN=1e-5f;
struct AscRes{ double lb; int its; bool feas; bool rejected; };
// Dual ascent on arc lengths. thr: reject level (stop as soon as lb>thr). w in: start, out: best weights.
// step: exponentiated gradient with Polyak length toward a moving target.
static float P_GAP=1.f,P_DEFL=0.75f,P_EPS=2e-3f,P_KS=1.f; static int P_PAT=10;
static inline AscRes ascend(const u8*h,Wts&w,double thr,int maxit,double gap0,int pat,float kstep=1.0f){
  alignas(64) u16 q[MV*16]; alignas(64) u16 load[MV*16]={0}; Wts cur=w,best=w; double lb=-1; double gap=gap0; int since=0; AscRes r{0,0,true,false};
  __m512 gd[MV]; bool hv=false;
  for(int it=0;it<maxit;it++){
    u32 W=quant(cur,q); bool feas; u32 v=evalq<true>(h,q,load,feas); r.its=it+1;
    if(!feas){r.feas=false;r.lb=1e30;r.rejected=true;return r;}
    double f=(double)v/W;
    if(f>lb){ if(f>lb*(1+0.1*gap))since=0; else since++; lb=f;best=cur; } else since++;
    if(lb>thr){r.lb=lb;r.rejected=true;w=best;return r;}
    if(since>=pat){gap*=0.5;since=0;cur=best; if(gap<1e-5)break; }
    double tgt=lb*(1+gap); if(tgt>thr*(1+P_EPS)) tgt=thr*(1+P_EPS); if(tgt<f*(1+1e-5))tgt=f*(1+1e-5);
    // gradient
    __m512 ff=_mm512_set1_ps((float)f); __m512 var=_mm512_setzero_ps(); __m512 g[MV];
    for(int b=0;b<MV;b++){ g[b]=_mm512_sub_ps(_mm512_cvtepi32_ps(_mm512_cvtepu16_epi32(_mm256_load_si256((__m256i*)(load+16*b)))),ff);
      }
    if(P_DEFL>0){ if(hv)for(int b=0;b<MV;b++)g[b]=_mm512_fmadd_ps(_mm512_set1_ps(P_DEFL),gd[b],g[b]); hv=true; __m512 mm=_mm512_setzero_ps(); for(int b=0;b<MV;b++)mm=_mm512_fmadd_ps(g[b],_mm512_load_ps(cur.w+16*b),mm); float mean=_mm512_reduce_add_ps(mm); for(int b=0;b<MV;b++){g[b]=_mm512_sub_ps(g[b],_mm512_set1_ps(mean));gd[b]=g[b];} }
    for(int b=0;b<MV;b++) var=_mm512_fmadd_ps(_mm512_mul_ps(g[b],g[b]),_mm512_load_ps(cur.w+16*b),var);
    float V=_mm512_reduce_add_ps(var)+1e-9f; __m512 eta=_mm512_set1_ps((float)((tgt-f)/V)*kstep);
    for(int b=0;b<MV;b++){ __m512 x=_mm512_mul_ps(_mm512_load_ps(cur.w+16*b),exp512(_mm512_mul_ps(eta,g[b])));
      x=_mm512_max_ps(x,_mm512_set1_ps(WMIN)); if(b==MV-1&&(M&15)) x=_mm512_maskz_mov_ps((1u<<(M&15))-1,x); _mm512_store_ps(cur.w+16*b,x); }
    normalise(cur);
  }
  r.lb=lb; w=best; return r;
}
static inline void initw(Wts&w){for(int e=0;e<MV*16;e++)w.w[e]=e<M?1.f/M:0.f;}
