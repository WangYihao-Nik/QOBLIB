// Exact min-congestion routing by path column generation with a GUB-reduced primal simplex.
// One convexity row per demand pair is handled implicitly through a "key" path, so the
// working basis is only M x M (M = 2N arcs).
#pragma once
#include "core.h"
typedef uint64_t PM; // path as arc-slot bit mask
struct Pairs{ int np; u8 s[N*N],t[N*N]; double T[N*N]; int id[N][N]; };
static Pairs PR;
static void init_pairs(){ PR.np=0; Rng r(777); for(int i=0;i<N;i++)for(int j=0;j<N;j++){PR.id[i][j]=-1; if(T[i][j]){PR.s[PR.np]=i;PR.t[PR.np]=j;PR.T[PR.np]=T[i][j]+1e-6*r.uni();PR.id[i][j]=PR.np++;}} }
constexpr int M8=(M+7)/8;
// APSP with via matrix for path extraction
struct Apsp{ alignas(64) u16 D[N][32]; alignas(64) u16 V[N][32]; u8 dir[N][N];
  bool run(const u8*h,const u16*q,u32&val){
    const __m512i inf=_mm512_set1_epi16(-1);
    for(int i=0;i<N;i++){_mm512_store_si512(D[i],inf);_mm512_store_si512(V[i],inf);}
    for(int i=0;i<N;i++){D[i][h[2*i]]=q[2*i];D[i][h[2*i+1]]=q[2*i+1];V[i][h[2*i]]=100;V[i][h[2*i+1]]=101;D[i][i]=0;}
    for(int k=0;k<N;k++){ __m512i rk=_mm512_load_si512(D[k]); __m512i kk=_mm512_set1_epi16(k);
      for(int i=0;i<N;i++){ u16 dik=D[i][k]; if(dik==65535||i==k)continue; __m512i di=_mm512_load_si512(D[i]);
        __m512i c=_mm512_adds_epu16(_mm512_set1_epi16(dik),rk); __mmask32 m=_mm512_cmplt_epu16_mask(c,di);
        _mm512_store_si512(D[i],_mm512_mask_mov_epi16(di,m,c)); _mm512_mask_storeu_epi16(V[i],m,kk); } }
    __m512i acc=_mm512_setzero_si512(); const __m512i off=_mm512_set1_epi16((short)0x8000); u32 bad=0;
    for(int i=0;i<N;i++){ __m512i d=_mm512_load_si512(D[i]); bad|=_mm512_cmpeq_epi16_mask(d,inf)&Tpos[i]; acc=_mm512_dpwssd_epi32(acc,_mm512_xor_si512(d,off),_mm512_load_si512(T[i])); }
    val=(u32)(_mm512_reduce_add_epi32(acc))+32768u*Tsum; return !bad; }
  PM path(int i,int j)const{ int v=V[i][j]; if(v>=100) return 1ull<<(2*i+v-100); return path(i,v)|path(v,j); }
};
static inline float mlen(PM p,const float*w){ // sum of w over mask bits
  float s=0; while(p){int a=__builtin_ctzll(p);p&=p-1;s+=w[a];} return s; }
struct CGSol{ PM key[N*N]; int nb; int bp[M]; PM bm[M]; float w[MV*16]; double z,lb; };  // nonkey basic paths
static long g_piv=0,g_rounds=0,g_calls=0;
static float P_AL=0.85f; static int P_MP=25,P_SC=1;
struct CG{
  alignas(64) double C[M][M8*8]; // C[a][r] = Binv[r][a]
  alignas(64) double x[M8*8], d[M8*8];
  int typ[M]; // -2 z, -1 slack, >=0 pair index of nonkey basic path
  int sl[M]; PM bm[M]; PM key[N*N]; double xk[N*N]; double kr[N*N]; int rz; alignas(64) float w[MV*16];
  int pv;
  void start(const PM*k0){
    memcpy(key,k0,sizeof(PM)*PR.np); alignas(64) double L[M]={0};
    for(int k=0;k<PR.np;k++){ xk[k]=PR.T[k]; PM p=key[k]; while(p){int a=__builtin_ctzll(p);p&=p-1;L[a]+=PR.T[k];} }
    int am=0; for(int a=1;a<M;a++)if(L[a]>L[am])am=a;
    memset(C,0,sizeof C); memset(x,0,sizeof x); memset(d,0,sizeof d); memset(w,0,sizeof w);
    for(int a=0;a<M;a++){ typ[a]=-1; sl[a]=a; if(a!=am){C[a][a]=1;C[am][a]=-1;x[a]=L[am]-L[a];} }
    C[am][am]=-1; x[am]=L[am]; typ[am]=-2; rz=am; w[am]=1; pv=0;
  }
  // enter column: pair k with path p (k>=0) or slack a (k=-1)
  void pivot(int k,PM p,int a){
    pv++;
    __m512d dv[M8]; for(int b=0;b<M8;b++)dv[b]=_mm512_setzero_pd();
    if(k>=0){ PM K=key[k]; PM add=p&~K, sub=K&~p; while(add){int e=__builtin_ctzll(add);add&=add-1;for(int b=0;b<M8;b++)dv[b]=_mm512_add_pd(dv[b],_mm512_load_pd(C[e]+8*b));}
      while(sub){int e=__builtin_ctzll(sub);sub&=sub-1;for(int b=0;b<M8;b++)dv[b]=_mm512_sub_pd(dv[b],_mm512_load_pd(C[e]+8*b));} }
    else for(int b=0;b<M8;b++)dv[b]=_mm512_load_pd(C[a]+8*b);
    for(int b=0;b<M8;b++)_mm512_store_pd(d+8*b,dv[b]);
    // ratio test
    double t=1e300; int r=-1; int lk=-1; double bestp=0;
    int ks[M+1],nk=0;
    if(k>=0){kr[k]=-1;ks[nk++]=k;}
    for(int i=0;i<M;i++){ if(typ[i]>=0){int q=typ[i]; bool f=false; for(int j=0;j<nk;j++)if(ks[j]==q){f=true;break;} if(!f){kr[q]=0;ks[nk++]=q;} kr[q]+=d[i];}
      if(d[i]>1e-7&&i!=rz){ double q=x[i]/d[i]; if(q<t-1e-12||(q<t+1e-12&&d[i]>bestp)){t=q;r=i;lk=-1;bestp=d[i];} } }
    for(int j=0;j<nk;j++){ double rr=kr[ks[j]]; if(rr<-1e-7){ double q=xk[ks[j]]/-rr; if(q<t){t=q;lk=ks[j];r=-1;} } }
    if(t<0)t=0;
    int ek=k; PM ep=p;
    if(lk>=0){ // key of pair lk leaves
      int rr=-1; double bv=-1; for(int i=0;i<M;i++)if(typ[i]==lk){ double val=x[i]-t*d[i]; if(val>bv){bv=val;rr=i;} }
      if(rr<0){ // entering path becomes key
        for(int b=0;b<M8;b++)_mm512_store_pd(x+8*b,_mm512_fnmadd_pd(_mm512_set1_pd(t),dv[b],_mm512_load_pd(x+8*b)));
        for(int j=0;j<nk;j++) xk[ks[j]]+=t*kr[ks[j]];
        xk[k]=t; key[k]=p; return; // t equals old key flow
      }
      // swap key with row rr
      int mem[M],nm=0; for(int i=0;i<M;i++)if(typ[i]==lk&&i!=rr)mem[nm++]=i;
      for(int e=0;e<M;e++){ double v=-C[e][rr]; for(int j=0;j<nm;j++)v-=C[e][mem[j]]; C[e][rr]=v; }
      double v=-d[rr]; for(int j=0;j<nm;j++)v-=d[mem[j]]; if(k==lk)v+=1; d[rr]=v;
      double xr=x[rr]; x[rr]=xk[lk]; xk[lk]=xr; double krn=-0.0; // new key's rate
      PM tmp=bm[rr]; bm[rr]=key[lk]; key[lk]=tmp;
      // rate of new key = -(old d of rr) ; recompute from members
      krn=0; for(int j=0;j<nm;j++)krn+=d[mem[j]]; krn+=d[rr]; if(k==lk)krn-=1; kr[lk]=krn; r=rr; t=x[rr]/d[rr];
      for(int b=0;b<M8;b++)dv[b]=_mm512_load_pd(d+8*b);
    }
    // standard pivot on row r
    double inv=1.0/d[r];
    for(int e=0;e<M;e++){ double c=C[e][r]; if(c==0)continue; double fct=c*inv; __m512d F=_mm512_set1_pd(fct);
      for(int b=0;b<M8;b++)_mm512_store_pd(C[e]+8*b,_mm512_fnmadd_pd(F,dv[b],_mm512_load_pd(C[e]+8*b))); C[e][r]=fct; }
    for(int b=0;b<M8;b++)_mm512_store_pd(x+8*b,_mm512_fnmadd_pd(_mm512_set1_pd(t),dv[b],_mm512_load_pd(x+8*b)));
    x[r]=t; for(int j=0;j<nk;j++) xk[ks[j]]+=t*kr[ks[j]];
    typ[r]=ek; if(ek>=0)bm[r]=ep; else sl[r]=a;
    for(int e=0;e<M;e++)w[e]=-C[e][rz];
  }
  struct Cand{int k;PM p;};
  // pivot on candidates until none has negative reduced cost
  void run_list(Cand*cl,int&nc,int maxp){
    for(int it=0;it<maxp;it++){
      double best=-1e-7;int bi=-1,ba=-1;
      for(int a=0;a<M;a++)if(w[a]<best){best=w[a];ba=a;}
      for(int i=0;i<nc;i++){ PM K=key[cl[i].k],p=cl[i].p; if(K==p)continue; float rc=mlen(p&~K,w)-mlen(K&~p,w); if(P_SC)rc*=(float)(P_SC==1?xk[cl[i].k]:PR.T[cl[i].k])*0.03f; if(rc<best){best=rc;bi=i;ba=-1;} }
      if(bi>=0) pivot(cl[bi].k,cl[bi].p,-1); else if(ba>=0) pivot(-1,0,ba); else break;
    }
  }
  // solve for topology h; thr: reject if lower bound exceeds thr. warm: optional parent solution
  // returns lb (>=thr => rejected) ; sol filled when optimal
  double solve(const u8*h,const u8*hpar,const CGSol*par,Wts&wb,double lb0,double thr,CGSol*sol,bool&rej,double tol=2e-6){
    g_calls++; rej=false; Apsp A; alignas(64) u16 q[MV*16]; Cand cl[N*N+M]; int nc=0; PM k0[N*N];
    quant(wb,q); u32 v; if(!A.run(h,q,v)){rej=true;return 1e30;}
    PM badm=0; if(par)for(int e=0;e<M;e++)if(h[e]!=hpar[e])badm|=1ull<<e;
    double lb=lb0;
    for(int k=0;k<PR.np;k++) k0[k]=(par&&!(par->key[k]&badm))?par->key[k]:0;
    if(par)for(int i=0;i<par->nb;i++)if(!(par->bm[i]&badm)){ int k=par->bp[i]; if(!k0[k])k0[k]=par->bm[i]; else {cl[nc].k=k;cl[nc].p=par->bm[i];nc++;} }
    for(int k=0;k<PR.np;k++)if(!k0[k])k0[k]=A.path(PR.s[k],PR.t[k]);
    start(k0);
    if(par){ // also offer current shortest paths
    }
    Wts ws=wb; double z=x[rz]; double alpha=P_AL; int R=0;
    for(;R<400;R++){
      run_list(cl,nc,P_MP+(R==0?60:0)); z=x[rz];
      // separation point
      Wts wc; for(int e=0;e<MV*16;e++)wc.w[e]=e<M?std::max(w[e],0.f):0.f; normalise(wc);
      bool found=false;
      for(int att=0;att<2&&!found;att++){
        float al=att==0?(float)alpha:0.f; for(int e=0;e<MV*16;e++)ws.w[e]=al*wb.w[e]+(1-al)*wc.w[e];
        u32 W=quant(ws,q); if(!A.run(h,q,v)){rej=true;return 1e30;} double f=(double)v/W;
        if(f>lb){lb=f;wb=ws;} if(lb>thr){rej=true;goto done;}
        if(z-lb<tol*z)goto done;
        // collect violated pairs
        nc=0; const float qs=1.f/QS;
        for(int k=0;k<PR.np;k++){ float th=mlen(key[k],w); int dq=A.D[PR.s[k]][PR.t[k]];
          // candidate if new path shorter under actual master duals
          if(al>0||th-dq*qs>2e-5f){ if(al>0&&mlen(key[k],ws.w)-dq*qs<1e-5f)continue; PM p=A.path(PR.s[k],PR.t[k]); if(p!=key[k]&&mlen(p,w)<th-1e-6f){cl[nc].k=k;cl[nc].p=p;nc++;found=true;} } }
        for(int a=0;a<M;a++)if(w[a]<-1e-6)found=true;
      }
      if(!found)break;
    }
    done:
    g_rounds+=R; g_piv+=pv;
    if(!rej&&sol){ memcpy(sol->key,key,sizeof(PM)*PR.np); sol->nb=0; for(int i=0;i<M;i++)if(typ[i]>=0){sol->bp[sol->nb]=typ[i];sol->bm[sol->nb++]=bm[i];} memcpy(sol->w,wb.w,sizeof sol->w); sol->z=z;sol->lb=lb; }
    return lb;
  }
};
