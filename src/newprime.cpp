// For every n <= N decide whether p(n) (partition number) has a prime factor dividing no p(k), k < n.
// c_n = p(n) with every prime dividing some earlier p(k) removed; "new prime" <=> c_n > 1.
// Usage: newprime N block out.tsv [1 = also certify a second prime by a Fermat-type test, slow]
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <cstdint>
#include <ctime>
#include <omp.h>
#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/fmpz_vec.h>
#include <flint/arith.h>
#include <flint/ulong_extras.h>
#include <flint/nmod.h>
typedef std::vector<fmpz> V;
static double now(){timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static double T0; 
#define LOG(...) do{printf("[%7.1f] ",now()-T0);printf(__VA_ARGS__);puts("");fflush(stdout);}while(0)
struct Tree{ // product tree over x[lo,hi)
  std::vector<std::vector<fmpz*>> lv; // lv[0]=leaves (borrowed)
};
static fmpz* nw(){fmpz*f=(fmpz*)malloc(sizeof(fmpz));fmpz_init(f);return f;}
static void del(fmpz*f){fmpz_clear(f);free(f);}
static void build(Tree&t,fmpz*x,long n,bool noroot=false){ t.lv.clear(); std::vector<fmpz*> a(n); for(long i=0;i<n;i++)a[i]=x+i; t.lv.push_back(a);
  while(t.lv.back().size()>1&&!(noroot&&t.lv.back().size()==2)){auto&b=t.lv.back(); std::vector<fmpz*> c; for(size_t i=0;i<b.size();i+=2){fmpz*f=nw(); if(i+1<b.size())fmpz_mul(f,b[i],b[i+1]); else fmpz_set(f,b[i]); c.push_back(f);} t.lv.push_back(c);} }
static void clr(Tree&t){for(size_t l=1;l<t.lv.size();l++)for(auto f:t.lv[l])if(f)del(f);}
// on entry v = (product of everything before the node) mod node ; on exit leaf i of out holds the same for the leaf
static void down(Tree&t,int l,size_t i,fmpz_t v,fmpz*out){
  if(l==0){fmpz_swap(out+i,v);return;}
  auto&b=t.lv[l-1]; size_t a=2*i;
  if(a+1>=b.size()){down(t,l-1,a,v,out);return;}
  fmpz_t r,s; fmpz_init(r);fmpz_init(s);
  fmpz_mod(r,v,b[a+1]); fmpz_mod(s,b[a],b[a+1]); fmpz_mul(r,r,s); fmpz_mod(r,r,b[a+1]); fmpz_mod(s,v,b[a]); fmpz_clear(v); fmpz_init(v);
  if(l>=2){ del(b[a]);del(b[a+1]);b[a]=b[a+1]=nullptr; } // products no longer needed; leaves (l-1 == 0) are borrowed
  down(t,l-1,a,s,out); fmpz_clear(s); down(t,l-1,a+1,r,out); fmpz_clear(r);
}
int main(int c,char**v){
  long N=atol(v[1]),B=atol(v[2]); T0=now(); int nt=omp_get_max_threads(); 
  bool fer=c>4&&atoi(v[4]); double bits=3.7007*__builtin_sqrt((double)N); int np=(int)(bits/62)+3;
  std::vector<ulong> pr(np+1); ulong q=UWORD(1)<<62; for(int i=0;i<=np;i++){q=n_nextprime(q,1);pr[i]=q;}
  std::vector<std::vector<ulong>> res(np+1,std::vector<ulong>(N+1)); 
  #pragma omp parallel for schedule(dynamic,1)
  for(int i=0;i<=np;i++){nmod_t m;nmod_init(&m,pr[i]);arith_number_of_partitions_nmod_vec(res[i].data(),N+1,m);}
  LOG("p(n) mod %d primes, n<=%ld",np+1,N);
  V x(N+1); for(auto&z:x)fmpz_init(&z); long bad=0;
  #pragma omp parallel reduction(+:bad)
  { fmpz_comb_t C; fmpz_comb_temp_t W; fmpz_comb_init(C,pr.data(),np); fmpz_comb_temp_init(W,C); std::vector<ulong> r(np);
    #pragma omp for schedule(static)
    for(long n=0;n<=N;n++){for(int i=0;i<np;i++)r[i]=res[i][n]; fmpz_multi_CRT_ui(&x[n],r.data(),C,W,0); if(fmpz_fdiv_ui(&x[n],pr[np])!=res[np][n])bad++; }
    fmpz_comb_temp_clear(W); fmpz_comb_clear(C); }
  std::vector<std::vector<ulong>>().swap(res);
  { fmpz_t h; fmpz_init(h); for(long n:{1L,2L,100L,N/7,N/3,N/2,N-1,N}){arith_number_of_partitions(h,n); if(!fmpz_equal(h,&x[n]))bad++;} fmpz_clear(h);}
  LOG("CRT done, p(N) has %ld bits, mismatches with the extra prime / Rademacher values: %ld",(long)fmpz_bits(&x[N]),bad); if(bad)return 1;
  // blocks over n=1..N
  long nb=(N+B-1)/B; V M(nb),A(nb); for(long i=0;i<nb;i++){fmpz_init(&M[i]);fmpz_init(&A[i]);}
  #pragma omp parallel for schedule(dynamic,1)
  for(long b=nb-1;b>=0;b--){long lo=1+b*B,hi=std::min(N+1,lo+B); Tree t; build(t,&x[lo],hi-lo); fmpz_set(&M[b],t.lv.back()[0]); clr(t);}
  LOG("%ld block products",nb); flint_cleanup();
  // A[b] = (prod_{j<b} M[j]) mod M[b], computed directly (O(nb^2) modular products, low memory; replaces the top tree)
  #pragma omp parallel for schedule(dynamic,1)
  for(long b=nb-1;b>=0;b--){ fmpz_t r,s; fmpz_init_set_ui(r,1); fmpz_init(s);
    for(long j=0;j<b;j++){ fmpz_mod(s,&M[j],&M[b]); fmpz_mul(r,r,s); fmpz_mod(r,r,&M[b]); }
    if(b==0) fmpz_mod(r,r,&M[0]);
    fmpz_swap(&A[b],r); fmpz_clear(r); fmpz_clear(s); }
  LOG("accumulated remainders for blocks"); for(auto&z:M)fmpz_clear(&z);
  std::vector<uint32_t> cb(N+1); std::vector<uint8_t> two(N+1); std::vector<uint64_t> cr(N+1); long done=0;
  #pragma omp parallel for schedule(dynamic,1)
  for(long b=nb-1;b>=0;b--){long lo=1+b*B,hi=std::min(N+1,lo+B),m=hi-lo; Tree t; build(t,&x[lo],m); V a(m); for(auto&z:a)fmpz_init(&z); down(t,t.lv.size()-1,0,&A[b],a.data()); clr(t);
    fmpz_t g,y,two2; fmpz_init(g);fmpz_init(y);fmpz_init_set_ui(two2,2);
    for(long i=0;i<m;i++){long n=lo+i; fmpz*d=&x[n]; fmpz_gcd(g,d,&a[i]); while(!fmpz_is_one(g)){fmpz_divexact(d,d,g);fmpz_gcd(g,g,d);} 
      cb[n]=fmpz_is_one(d)?0:fmpz_bits(d); cr[n]=fmpz_fdiv_ui(d,UWORD(2305843009213693951));
      if(fer&&cb[n]>1){ if(fmpz_cmp_ui(d,3)>0&&fmpz_is_odd(d)){fmpz_powm(y,two2,d,d);fmpz_sub_ui(y,y,2);fmpz_gcd(g,y,d);two[n]=fmpz_is_one(g);} }
      fmpz_clear(&a[i]); }
    fmpz_clear(g);fmpz_clear(y);fmpz_clear(two2);
    #pragma omp critical
    { done++; if(done%(nb/8+1)==0)LOG("blocks %ld/%ld",done,nb); } }
  long cnt=0,c2=0; FILE*f=fopen(v[3],"w"); fprintf(f,"# n\tbits(c_n)\tc_n mod 2^61-1\t1 if c_n has >=2 distinct primes (gcd(2^c-2,c)=1)\n");
  printf("n without a new prime:"); for(long n=1;n<=N;n++){fprintf(f,"%ld\t%u\t%lu\t%d\n",n,cb[n],cr[n],two[n]); if(!cb[n])printf(" %ld",n); else cnt++; c2+=two[n];} fclose(f);
  printf("\nn with a new prime: %ld ; c_n certified to have two distinct primes: %ld ; F(N) >= %ld\n",cnt,c2,cnt+c2); LOG("end");
}
