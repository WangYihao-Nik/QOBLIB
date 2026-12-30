// Simulated annealing over 2-in/2-out digraphs with exact, duality-screened energies.
#include "cg.h"
#include <unistd.h>
#include <sys/stat.h>
static CG cg;
static u64 Z[M][N];
struct HT{ u64 k; float lb; float pad; }; static HT*ht; constexpr u32 HB=20;
static inline u64 hsh(const u8*h){ u64 a=0; for(int i=0;i<N;i++)a^=Z[2*i][h[2*i]]^Z[2*i][h[2*i+1]]; return a; }
static inline float hget(u64 k){ HT&e=ht[k>>(64-HB)]; return e.k==k?e.lb:-1; }
static inline void hput(u64 k,double lb){ HT&e=ht[k>>(64-HB)]; if(e.k==k){ if(lb>e.lb)e.lb=lb; } else {e.k=k;e.lb=lb;} }
struct State{ u8 h[M]; double E; CGSol s; };
static bool simple(const u8*h){ for(int i=0;i<N;i++){ if(h[2*i]==h[2*i+1]||h[2*i]==i||h[2*i+1]==i)return false; } return true; }
static bool evalfull(State&S){ Wts w;initw(w); bool rej; double lb=cg.solve(S.h,0,0,w,0,1e30,&S.s,rej); if(rej||lb>1e29)return false; S.E=S.s.z; return true; }
static void random_state(State&S,Rng&r){ while(1){ u8 p[2][N]; for(int c=0;c<2;c++){for(int i=0;i<N;i++)p[c][i]=i; for(int i=N-1;i>0;i--)std::swap(p[c][i],p[c][r.below(i+1)]);} bool ok=true;
    for(int i=0;i<N&&ok;i++){ if(p[0][i]==i||p[1][i]==i||p[0][i]==p[1][i])ok=false; } if(!ok)continue; for(int i=0;i<N;i++){S.h[2*i]=p[0][i];S.h[2*i+1]=p[1][i];} if(evalfull(S))return; } }
static bool propose(const u8*h,u8*g,Rng&r,float p3,float pv){
  memcpy(g,h,M); double u=r.uni();
  if(u<pv){ int a=r.below(N),b=r.below(N-1); if(b>=a)b++; // relabel a<->b : swap roles
    for(int e=0;e<M;e++){ if(g[e]==a)g[e]=b; else if(g[e]==b)g[e]=a; } std::swap(g[2*a],g[2*b]); std::swap(g[2*a+1],g[2*b+1]); return true; }
  int e1=r.below(M),e2=r.below(M); if((e1>>1)==(e2>>1))return false;
  if(u<pv+p3){ int e3=r.below(M); if((e3>>1)==(e1>>1)||(e3>>1)==(e2>>1))return false; if(g[e1]==g[e2]||g[e2]==g[e3]||g[e1]==g[e3])return false; u8 t=g[e1]; g[e1]=g[e2]; g[e2]=g[e3]; g[e3]=t; for(int e:{e1,e2,e3}){ if(g[e]==(e>>1)||g[e]==g[e^1])return false; } return true; }
  if(g[e1]==g[e2])return false; std::swap(g[e1],g[e2]); for(int e:{e1,e2}){ if(g[e]==(e>>1)||g[e]==g[e^1])return false; } return true; }
static long c_ascit,c_prop,c_hash,c_s1,c_s2,c_cg,c_acc,c_cgrej; static double t_cg,t_asc; static int KASC=60;
// returns true if accepted (S replaced)
static bool step(State&S,const u8*g,double thr){
  c_prop++; u64 hk=hsh(g); float cl=hget(hk); if(cl>thr){c_hash++;return false;}
  Wts w; memcpy(w.w,S.s.w,sizeof w.w);
  alignas(64) u16 q[MV*16]; u32 W=quant(w,q); bool feas; u32 v=evalq<false>(g,q,0,feas); if(!feas){hput(hk,1e30);c_s1++;return false;} double f=(double)v/W; if(f>thr){hput(hk,f);c_s1++;return false;}
  for(int e=0;e<M;e++)w.w[e]=std::max(w.w[e],1e-3f/M*1.f); normalise(w);
  u64 tc0=__rdtsc(); AscRes a=ascend(g,w,thr,KASC,P_GAP,P_PAT,P_KS); u64 tc1=__rdtsc(); t_asc+=tc1-tc0; c_ascit+=a.its; if(a.rejected){hput(hk,a.lb);c_s2++;return false;}
  c_cg++; static State S2; bool rej; double lb=cg.solve(g,S.h,&S.s,w,std::max(a.lb,f),thr,&S2.s,rej);
  t_cg+=__rdtsc()-tc1; if(rej){hput(hk,lb);c_cgrej++;return false;} double z=S2.s.z; hput(hk,z*(1-3e-6)); if(z>thr)return false;
  memcpy(S2.h,g,M); S2.E=z; S=S2; c_acc++; return true; }
static void dump(FILE*f,const State&S){ fprintf(f,"%.6f",S.E); for(int e=0;e<M;e++)fprintf(f," %d",S.h[e]); fprintf(f,"\n"); fflush(f); }

// ---------------------------------------------------------------- driver with checkpoint/resume
// phases: 0 = first cooling of a basin, >=1 reheats from the basin incumbent
struct Ck{ long seed; int phase; double i; int stall; Rng r{1}; u8 cur[M],best[M],cyc[M]; double tused; };
static const char*ckf;
static void save(const Ck&k){ std::string t=std::string(ckf)+".tmp"; FILE*f=fopen(t.c_str(),"w"); fprintf(f,"%ld %d %.3f %d %lu %lu %.3f\n",k.seed,k.phase,k.i,k.stall,k.r.s[0],k.r.s[1],k.tused);
  for(const u8*h:{k.cur,k.best,k.cyc}){for(int e=0;e<M;e++)fprintf(f,"%d ",h[e]);fprintf(f,"\n");} fclose(f); rename(t.c_str(),ckf); }
static bool rdl(Ck&k){ FILE*f=fopen(ckf,"r"); if(!f)return false; bool ok=fscanf(f,"%ld %d %lf %d %lu %lu %lf",&k.seed,&k.phase,&k.i,&k.stall,&k.r.s[0],&k.r.s[1],&k.tused)==7; for(u8*h:{k.cur,k.best,k.cyc})for(int e=0;e<M;e++){int x;ok=ok&&fscanf(f,"%d",&x)==1;h[e]=x;} fclose(f); return ok; }
int main(int c,char**v){
  if(c<6){fprintf(stderr,"net demand ckpt out seconds seed0   env: P0 P1 T0 T1 TR STALL P3 PV INIT\n");return 1;}
  load_demand(v[1]); init_pairs(); ckf=v[2]; const char*out=v[3]; double secs=atof(v[4]); long seed0=atol(v[5]);
  auto ge=[&](const char*n,double d){return getenv(n)?atof(getenv(n)):d;}; double P0=ge("P0",1e6),P1=ge("P1",3e5),T0=ge("T0",0.18)/100,T1=ge("T1",0.07)/100,TR=ge("TR",0.14)/100; int ST=(int)ge("STALL",10); float p3=ge("P3",0.3),pv=ge("PV",0.1); const char*init=getenv("INIT");
  Rng zr(12345); for(int e=0;e<M;e++)for(int j=0;j<N;j++)Z[e][j]=zr.next(); ht=(HT*)calloc(1u<<HB,sizeof(HT));
  double t0=nowsec(); Ck K; State S,B,CB; bool have=rdl(K); FILE*fo=fopen(out,"a");
  auto fresh=[&](long seed){ K.seed=seed;K.phase=0;K.i=0;K.stall=0;K.r=Rng(seed*7919+N);K.tused=0; if(init){ // start pool: random line of file
        FILE*f=fopen(init,"r"); std::vector<std::vector<int>> L; char buf[1024]; while(fgets(buf,sizeof buf,f)){ std::vector<int> a; char*p=buf; strtod(p,&p); for(int e=0;e<M;e++)a.push_back(strtol(p,&p,10)); L.push_back(a);} fclose(f); auto&a=L[K.r.below(L.size())]; for(int e=0;e<M;e++)S.h[e]=a[e]; evalfull(S); K.phase=1; }
      else random_state(S,K.r); B=S;CB=S; };
  if(have){ memcpy(S.h,K.cur,M);memcpy(B.h,K.best,M);memcpy(CB.h,K.cyc,M); evalfull(S);evalfull(B);evalfull(CB);} else fresh(seed0);
  double gb=1e30; std::string log; double tl=nowsec();
  while(1){
    double P=K.phase?P1:P0, Th=K.phase?TR:T0;
    bool cut=false;
    for(long it=0;K.i<P;it++){ if((it&255)==0&&nowsec()-t0>secs){cut=true;break;} long w0=c_s1*1+(c_s2)*8+c_cg*60, h0=c_hash;
      double Tm=B.E*Th*pow(T1/Th,K.i/P); u8 g[M]; if(!propose(S.h,g,K.r,p3,pv))continue; double thr=S.E-Tm*log1p(-K.r.uni()); if(step(S,g,thr)&&S.E<CB.E-1e-9)CB=S; K.i+=((c_s1+c_s2*8+c_cg*60)-w0)*0.1+(c_hash-h0)*0.015; }
    if(cut)break;
    bool imp=CB.E<B.E-1e-9||K.phase==0; if(CB.E<B.E-1e-9)B=CB; if(imp)K.stall=0; else K.stall++;
    if(K.phase==0){printf("[%ld:%.3f",K.seed,B.E);} else if(imp)printf(" %.3f",B.E);
    if(K.stall>=ST||(ST==0)){ dump(fo,B); K.tused+=nowsec()-tl; tl=nowsec(); printf(" ]%.0fs",K.tused); fflush(stdout); gb=std::min(gb,B.E); fresh(K.seed+1); continue; }
    K.phase++; K.i=0; S=B; CB=S;
  }
  K.tused+=nowsec()-tl; memcpy(K.cur,S.h,M);memcpy(K.best,B.h,M);memcpy(K.cyc,CB.h,M); save(K);
  printf(" ..seed %ld ph %d i %.0f cur %.3f best %.3f stall %d | props %ld (%.0f/s)\n",K.seed,K.phase,K.i,S.E,std::min(B.E,CB.E),K.stall,c_prop,c_prop/(nowsec()-t0));
}
