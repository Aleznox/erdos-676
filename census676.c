// Erdős #676 exception census: n>=1 with no representation n = a*u^2 + b,
// a>=1, 0<=b<u, where u ranges over primes (mode "prime") or over all
// integers u>=2 (mode "all", the Selfridge-Wagstaff variant).
// Equivalent: for every allowed u with u^2<=n, n mod u^2 >= u.
// Method: segmented interval marking. For each u, the representable n are
// the union of intervals [a*u^2, a*u^2+u-1] for a>=1; mark them in each
// segment and count the unmarked n>=1. Deterministic; OpenMP over segments.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#ifdef _OPENMP
#include <omp.h>
#endif

static uint64_t splitmix64(uint64_t x){
  x += 0x9e3779b97f4a7c15ULL;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
  return x ^ (x >> 31);
}

int main(int argc, char **argv){
  if(argc < 3){ fprintf(stderr,"usage: %s prime|all N [segment]\n",argv[0]); return 2; }
  int prime_only = strcmp(argv[1],"prime")==0;
  if(!prime_only && strcmp(argv[1],"all")!=0){ fprintf(stderr,"mode must be prime|all\n"); return 2; }
  uint64_t N = strtoull(argv[2],0,10);
  uint64_t seg = argc>3 ? strtoull(argv[3],0,10) : 10000000ULL;
  uint64_t lim = (uint64_t)sqrt((long double)N) + 1;
  // allowed u values
  uint64_t *us = malloc((lim+1)*sizeof(uint64_t)); uint64_t nu=0;
  if(prime_only){
    char *ispr = malloc(lim+1); memset(ispr,1,lim+1);
    if(lim>=0) ispr[0]=0; if(lim>=1) ispr[1]=0;
    for(uint64_t i=2;i*i<=lim;i++) if(ispr[i]) for(uint64_t j=i*i;j<=lim;j+=i) ispr[j]=0;
    for(uint64_t i=2;i<=lim;i++) if(ispr[i]) us[nu++]=i;
    free(ispr);
  } else {
    for(uint64_t i=2;i<=lim;i++) us[nu++]=i;
  }
  uint64_t nseg = (N + seg - 1) / seg; // segments [1+k*seg, min(1+(k+1)*seg, N+1))
  uint64_t *segcount = calloc(nseg,sizeof(uint64_t));
  uint64_t *seglargest = calloc(nseg,sizeof(uint64_t));
  uint64_t *seghash = calloc(nseg,sizeof(uint64_t));
  #pragma omp parallel
  {
    unsigned char *mark = malloc(seg);
    #pragma omp for schedule(dynamic,1)
    for(uint64_t k=0;k<nseg;k++){
      uint64_t L = 1 + k*seg;
      uint64_t R = L+seg; if(R > N+1) R = N+1; // n in [L,R)
      if(L>=R){ continue; }
      memset(mark,0,R-L);
      for(uint64_t i=0;i<nu;i++){
        uint64_t u = us[i], u2 = u*u;
        if(u2 >= R && L > 0 && u2 > R) {
          // intervals start at a*u2>=u2>=R: nothing in this segment,
          // but larger u only start later
          if(u2 >= R) { /* still need check a=1 interval [u2,u2+u) vs [L,R): empty if u2>=R */ }
        }
        uint64_t a = L / u2; if(a < 1) a = 1;
        for(uint64_t s = a*u2; s < R; s += u2){
          uint64_t e = s + u; if(e > R) e = R;
          if(e <= L) continue;
          uint64_t ss = s < L ? L : s;
          memset(mark + (ss-L), 1, e-ss);
        }
      }
      uint64_t cnt=0, largest=0, h=0;
      for(uint64_t n=L;n<R;n++){
        if(n>=1 && !mark[n-L]){ cnt++; largest=n; h += splitmix64(n); }
      }
      segcount[k]=cnt; seglargest[k]=largest; seghash[k]=h;
    }
    free(mark);
  }
  // checkpoints (multiples of seg assumed for those >= seg; smaller ones
  // are covered by verify676.py brute force)
  uint64_t checkpoints[] = {10000000ULL,100000000ULL,200000000ULL,500000000ULL,
    1000000000ULL,2000000000ULL,5000000000ULL,10000000000ULL};
  uint64_t cum=0, hash=0, largest=0; size_t ci=0;
  printf("mode=%s N=%llu segment=%llu u_count=%llu\n", argv[1],
         (unsigned long long)N,(unsigned long long)seg,(unsigned long long)nu);
  for(uint64_t k=0;k<nseg;k++){
    cum += segcount[k]; hash += seghash[k];
    if(seglargest[k]>largest) largest=seglargest[k];
    uint64_t R = 1 + (k+1)*seg; if(R > N+1) R = N+1;
    while(ci < sizeof(checkpoints)/sizeof(uint64_t) && checkpoints[ci] < R){
      // checkpoint X means n<=X, i.e. n<X+1; exact only if X+1==R or X+1 multiple of seg handled below
      if(checkpoints[ci]+1 == R || (checkpoints[ci]+1) % seg == 0)
        printf("checkpoint X=%llu exceptions=%llu\n",
               (unsigned long long)checkpoints[ci],(unsigned long long)cum);
      ci++;
    }
  }
  printf("RESULT mode=%s N=%llu exceptions=%llu largest=%llu hash=%016llx\n",
         argv[1],(unsigned long long)N,(unsigned long long)cum,
         (unsigned long long)largest,(unsigned long long)hash);
  return 0;
}
