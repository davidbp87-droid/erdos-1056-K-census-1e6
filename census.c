// Erdős #1056 census: K(p) = max multiplicity of a residue among
// 0!,1!,...,(p-1)! (mod p), for every prime p <= N.
// Direct factorial walk, Barrett reduction, timestamped count arrays,
// OpenMP over blocks of 2000 primes; sequential in-order merge gives the
// distribution, first prime with K>=t, sum K, sum K^2, FNV-1a hash of the
// (p,K) stream, snapshots at powers of ten, highK.txt (K>=11), and a
// checkpoint after every block (resume with --resume).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#ifdef _OPENMP
#include <omp.h>
#endif
static uint64_t dist[64],sumK=0,sumK2=0,nprimes=0,fnv=1469598103934665603ULL;
static uint32_t first_ge[64],maxK=0;
static void mix(uint64_t x){for(int i=0;i<8;i++){fnv^=x&0xff;fnv*=1099511628211ULL;x>>=8;}}
static void save_ckpt(uint32_t ni){FILE*f=fopen("checkpoint.txt","w");if(!f)return;
 fprintf(f,"%u %llu %llu %llu %u %016llx\n",ni,(unsigned long long)nprimes,(unsigned long long)sumK,(unsigned long long)sumK2,maxK,(unsigned long long)fnv);
 for(int k=0;k<64;k++)fprintf(f,"%llu %u\n",(unsigned long long)dist[k],first_ge[k]);fclose(f);}
static int load_ckpt(uint32_t*ni){FILE*f=fopen("checkpoint.txt","r");if(!f)return 0;
 unsigned long long a,b,c;unsigned int d;
 if(fscanf(f,"%u %llu %llu %llu %u %llx",ni,&a,&b,&c,&d,(unsigned long long*)&fnv)!=6){fclose(f);return 0;}
 nprimes=a;sumK=b;sumK2=c;maxK=d;
 for(int k=0;k<64;k++){unsigned long long x;unsigned int y;if(fscanf(f,"%llu %u",&x,&y)!=2){fclose(f);return 0;}dist[k]=x;first_ge[k]=y;}
 fclose(f);return 1;}
static uint32_t K_of_prime(uint32_t p,uint8_t*cnt,uint32_t*stamp,uint32_t cur){
 uint64_t mu=(uint64_t)(((unsigned __int128)1<<64)/p)+1;
 uint64_t f=1;uint32_t K=0;
 for(uint32_t n=0;n<p;n++){
  if(n>1){uint64_t x=f*n;uint64_t q=(uint64_t)(((unsigned __int128)x*mu)>>64);
   int64_t r=(int64_t)x-(int64_t)(q*p); if(r>=(int64_t)p)r-=p; if(r<0)r+=p; f=(uint64_t)r;}
  uint32_t rr=(uint32_t)f;               // n=0,1: f=1=0!=1!
  if(stamp[rr]!=cur){stamp[rr]=cur;cnt[rr]=0;}
  uint32_t c=++cnt[rr]; if(c>K)K=c;
 }
 return K;
}
int main(int argc,char**argv){
 uint32_t N=argc>1?(uint32_t)atol(argv[1]):1000000;
 int resume=argc>2&&!strcmp(argv[2],"--resume");
 char*comp=calloc(N+1,1);uint32_t*primes=malloc((N/10+100)*4);uint32_t np=0;
 for(uint32_t i=2;i<=N;i++)if(!comp[i]){primes[np++]=i;if((uint64_t)i*i<=N)for(uint32_t j=i*i;j<=N;j+=i)comp[j]=1;}
 free(comp);
 uint32_t start=0; if(resume&&load_ckpt(&start))fprintf(stderr,"resumed at %u\n",start);
 FILE*high=fopen("highK.txt",resume?"a":"w");
 uint32_t snaps[]={10,100,1000,10000,100000,1000000};
 uint8_t*Ks=malloc(2000);
 for(uint32_t base=start;base<np;base+=2000){
  uint32_t lim=base+2000<np?base+2000:np;
  #pragma omp parallel
  {
   uint8_t*cnt=calloc(N,1);uint32_t*stamp=calloc(N,4);uint32_t cur=0;
   #pragma omp for schedule(dynamic,8)
   for(uint32_t idx=base;idx<lim;idx++){cur++;Ks[idx-base]=(uint8_t)K_of_prime(primes[idx],cnt,stamp,cur);}
   free(cnt);free(stamp);
  }
  for(uint32_t idx=base;idx<lim;idx++){
   uint32_t p=primes[idx],K=Ks[idx-base];
   dist[K]++;sumK+=K;sumK2+=(uint64_t)K*K;nprimes++;if(K>maxK)maxK=K;
   for(uint32_t t=2;t<=K;t++)if(!first_ge[t])first_ge[t]=p;
   mix(((uint64_t)p<<8)|K);
   if(K>=11)fprintf(high,"%u %u\n",p,K);
   for(int s=0;s<6;s++)if(snaps[s]<=N&&p<=snaps[s]&&(idx+1==np||primes[idx+1]>snaps[s])){
    printf("SNAP %u primes=%llu maxK=%u dist:",snaps[s],(unsigned long long)nprimes,maxK);
    for(uint32_t k=0;k<=maxK;k++)printf(" %u:%llu",k,(unsigned long long)dist[k]);printf("\n");fflush(stdout);}
  }
  save_ckpt(lim);fflush(high);
  fprintf(stderr,"block to prime %u (%u/%u)\n",primes[lim-1],lim,np);
 }
 fclose(high);
 printf("N=%u primes=%llu maxK=%u sumK=%llu sumK2=%llu fnv=%016llx\n",N,(unsigned long long)nprimes,maxK,(unsigned long long)sumK,(unsigned long long)sumK2,(unsigned long long)fnv);
 printf("dist:");for(uint32_t k=0;k<=maxK;k++)printf(" %u:%llu",k,(unsigned long long)dist[k]);printf("\n");
 printf("first_ge:");for(uint32_t t=2;t<=maxK;t++)printf(" %u:%u",t,first_ge[t]);printf("\n");
 return 0;}
