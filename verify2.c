// Erdős #1056: K(p)=max multiplicity of a residue among 0!,1!,...,(p-1)! mod p,
// for all primes p<=N. Wilson reflection halves the factorial walk:
// (p-1-n)! = (-1)^{n+1} (n!)^{-1} mod p.  Split half-counts by parity of n,
// batch-invert the distinct half residues, then full count of residue a is
// c[a] + c_even[-a^{-1}] + c_odd[a^{-1}]  (+ midpoint term if a=(m)!).
// Checkpoint: after each block of primes, cumulative state is written to
// checkpoint.txt (and can be resumed with --resume).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>

static uint32_t N;
static uint64_t dist[64]; static uint64_t sumK=0,sumK2=0,nprimes=0;
static uint32_t first_ge[64]; static uint32_t maxK=0; static uint64_t fnv=1469598103934665603ULL;
static FILE *high; // primes with K>=11

static void fnv_mix(uint64_t x){ for(int i=0;i<8;i++){ fnv^=(x&0xff); fnv*=1099511628211ULL; x>>=8; } }

#define FMOD(x,p,invp) ({ uint64_t _x=(x); uint64_t _q=(uint64_t)((double)_x*(invp)); int64_t _r=(int64_t)_x-(int64_t)(_q*(p)); if(_r>=(int64_t)(p)) _r-=(p); if(_r>=(int64_t)(p)) _r-=(p); if(_r<0) _r+=(p); (uint64_t)_r; })
static void save_ckpt(uint32_t next_i){
  FILE*f=fopen("checkpoint.txt","w"); if(!f) return;
  fprintf(f,"%u %llu %llu %llu %u %016llx\n",next_i,(unsigned long long)nprimes,
    (unsigned long long)sumK,(unsigned long long)sumK2,maxK,(unsigned long long)fnv);
  for(int k=0;k<64;k++) fprintf(f,"%llu %u\n",(unsigned long long)dist[k],first_ge[k]);
  fclose(f);
}
static int load_ckpt(uint32_t *next_i){
  FILE*f=fopen("checkpoint.txt","r"); if(!f) return 0;
  unsigned long long a,b,c; unsigned int d;
  if(fscanf(f,"%u %llu %llu %llu %u %llx",next_i,&a,&b,&c,&d,(unsigned long long*)&fnv)!=6){fclose(f);return 0;}
  nprimes=a;sumK=b;sumK2=c;maxK=d;
  for(int k=0;k<64;k++){ unsigned long long x; unsigned int y;
    if(fscanf(f,"%llu %u",&x,&y)!=2){fclose(f);return 0;} dist[k]=x;first_ge[k]=y; }
  fclose(f); return 1;
}

int main(int argc,char**argv){
  N = argc>1? (uint32_t)atol(argv[1]) : 1000000;
  int resume = argc>2 && !strcmp(argv[2],"--resume");
  // sieve
  char *comp=calloc(N+1,1); uint32_t *primes=malloc((N/10+100)*4); uint32_t np=0;
  for(uint32_t i=2;i<=N;i++){ if(!comp[i]){primes[np++]=i; if((uint64_t)i*i<=N) for(uint32_t j=i*i;j<=N;j+=i) comp[j]=1;} }
  free(comp);
  uint32_t start=0;
  if(resume && load_ckpt(&start)) fprintf(stderr,"resumed at prime index %u\n",start);
  high=fopen(resume?"highK.txt":"highK.txt", resume?"a":"w");
  // buffers sized N
  uint8_t *ce=calloc(N,1), *co=calloc(N,1);
  uint32_t *distinct=malloc((size_t)N*4), *prefix=malloc((size_t)N*4), *inv=malloc((size_t)N*4);
  uint32_t *stamp=calloc(N,4); uint32_t curstamp=0;
  // snapshot counts at powers of ten
  uint32_t snaps[]={10,100,1000,10000,100000,1000000}; int nsn=6;
  for(uint32_t idx=start; idx<np; idx++){
    uint32_t p=primes[idx]; uint32_t K;
    if(p==2){ K=2; } // 0!=1,1!=1 mod2
    else{
      curstamp++;
      double invp=1.0/(double)p;
      uint32_t nd=0; uint64_t f=1;
      uint32_t m=(p-1)/2;
      // n=0..m-1 (half), f=n! ; Barrett-ish: use % with 64-bit (p<=1e6 pilot decides)
      for(uint32_t n=0;n<m;n++){
        if(n>0) f=FMOD(f*n,p,invp);
        uint32_t r=(uint32_t)f;
        if(stamp[r]!=curstamp){ stamp[r]=curstamp; ce[r]=0; co[r]=0; distinct[nd++]=r; }
        if(n&1) co[r]++; else ce[r]++;
      }
      uint64_t fm=FMOD(f*m,p,invp); // m!
      // batch inversion of distinct residues
      uint64_t acc=1;
      for(uint32_t i=0;i<nd;i++){ prefix[i]=(uint32_t)acc; acc=FMOD(acc*distinct[i],p,invp); }
      // acc^{-1} via Fermat
      uint64_t base=acc, e=p-2, invacc=1;
      while(e){ if(e&1) invacc=(invacc*base)%p; base=(base*base)%p; e>>=1; }
      for(uint32_t i=nd;i-- >0;){ inv[i]=(uint32_t)FMOD(invacc*prefix[i],p,invp); invacc=FMOD(invacc*distinct[i],p,invp); }
      // full count of EVERY residue a (not only half-walk residues):
      // c[a] + c_even[-a^{-1}] + c_odd[a^{-1}] (+ midpoint).
      // Build inverse lookup invof[a] for distinct a, then scan a=1..p-1;
      // a^{-1} is needed only when -a^{-1} or a^{-1} is a half residue,
      // i.e. a in {-inv[i]} U {inv[i]}; collect those candidates too.
      K=0;
      for(uint32_t i=0;i<nd;i++){
        uint32_t cand[3]={distinct[i], inv[i], p-inv[i]};
        for(int t=0;t<3;t++){
          uint32_t a=cand[t];
          // a^{-1}: if a=distinct[j] use inv[j]; if a=inv[i] inverse is distinct[i];
          // if a=-inv[i] inverse is -distinct[i].  Handle by cases:
          uint32_t ai;
          if(t==0) ai=inv[i]; else if(t==1) ai=distinct[i]; else ai=p-distinct[i];
          uint32_t full=0;
          if(stamp[a]==curstamp) full += ce[a]+co[a];
          uint32_t neg=p-ai;
          if(stamp[neg]==curstamp) full += ce[neg];
          if(stamp[ai]==curstamp) full += co[ai];
          if(a==(uint32_t)fm) full += 1;
          if(full>K) K=full;
        }
      }
      if(K<1) K=1;
    }
    dist[K]++; sumK+=K; sumK2+=(uint64_t)K*K; nprimes++;
    if(K>maxK) maxK=K;
    for(uint32_t t=2;t<=K && t<64;t++) if(!first_ge[t]) first_ge[t]=p;
    fnv_mix(((uint64_t)p<<8)|K);
    if(K>=11) fprintf(high,"%u %u\n",p,K);
    for(int s=0;s<nsn;s++) if(p<=snaps[s] && (idx+1==np || primes[idx+1]>snaps[s]) && snaps[s]<=N){
      printf("SNAP %u primes=%llu maxK=%u dist:",snaps[s],(unsigned long long)nprimes,maxK);
      for(uint32_t k=0;k<=maxK;k++) printf(" %u:%llu",k,(unsigned long long)dist[k]);
      printf("\n"); fflush(stdout);
    }
    if((idx+1)%2000==0){ save_ckpt(idx+1); fflush(high); }
  }
  save_ckpt(np); fclose(high);
  printf("N=%u primes=%llu maxK=%u sumK=%llu sumK2=%llu fnv=%016llx\n",N,
    (unsigned long long)nprimes,maxK,(unsigned long long)sumK,(unsigned long long)sumK2,(unsigned long long)fnv);
  printf("dist:"); for(uint32_t k=0;k<=maxK;k++) printf(" %u:%llu",k,(unsigned long long)dist[k]); printf("\n");
  printf("first_ge:"); for(uint32_t t=2;t<=maxK;t++) printf(" %u:%u",t,first_ge[t]); printf("\n");
  return 0;
}
