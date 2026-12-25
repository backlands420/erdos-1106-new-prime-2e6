/* Decide, for n<=N, whether p(n) has a prime factor not dividing any p(k), k<n.
   Method: all-others tree X_v = (P/T_v) mod T_v  (P = prod p(k), T_v = product over node),
   so leaf value X_n = (P/p(n)) mod p(n) = (P mod p(n)^2)/p(n).
   Private part u_n = p(n) stripped of all primes of gcd(p(n), X_n). u_n>1 => new prime.
   If u_n==1: direct one-sided test with prod_{k<n} p(k) mod p(n). */
#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/fmpz_vec.h>
#include <flint/ulong_extras.h>
#include <flint/arith.h>
#include <flint/thread_support.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/time.h>
#include <sys/resource.h>
static double T0;
static double now(){struct timeval t;gettimeofday(&t,0);return t.tv_sec+1e-6*t.tv_usec;}
static long maxrss(){struct rusage r;getrusage(RUSAGE_SELF,&r);return r.ru_maxrss/1024;}
#define LOG(...) do{printf("[%8.1fs %5ldMB] ",now()-T0,maxrss());printf(__VA_ARGS__);fflush(stdout);}while(0)

static long N; static fmpz *p; static double *pre; /* pre[i] = sum bits p(1..i-1)... */
static long THR;
static unsigned char *priv; static int *ubits; static unsigned char *chk;
static fmpz *chkR; static long nchk; static long *chkn;
static const unsigned long M61 = (1UL<<61)-1;

static void partitions(void){
  p = _fmpz_vec_init(N+1);
  fmpz_one(p+0);
  fmpz_t pos,neg; fmpz_init(pos); fmpz_init(neg);
  for(long n=1;n<=N;n++){
    fmpz_zero(pos); fmpz_zero(neg);
    for(long k=1;;k++){
      long g1=k*(3*k-1)/2; if(g1>n) break;
      long g2=g1+k;
      fmpz *acc = (k&1)? pos:neg;
      fmpz_add(acc,acc,p+n-g1);
      if(g2<=n) fmpz_add(acc,acc,p+n-g2);
    }
    fmpz_sub(p+n,pos,neg);
    if(n%100000==0) LOG("p(%ld) done, %ld bits\n",n,(long)fmpz_bits(p+n));
  }
  fmpz_clear(pos); fmpz_clear(neg);
}

static long split(long lo,long hi){ /* bit-balanced split, lo<mid<hi */
  double target=(pre[lo]+pre[hi])/2; long a=lo+1,b=hi-1;
  while(a<b){long m=(a+b)/2; if(pre[m]<target) a=m+1; else b=m;}
  return a;
}
static void prod(fmpz_t out,long lo,long hi){
  if(hi-lo<=16){fmpz_one(out); for(long i=lo;i<hi;i++) fmpz_mul(out,out,p+i); return;}
  long mid=split(lo,hi); fmpz_t a; fmpz_init(a);
  prod(a,lo,mid); prod(out,mid,hi); fmpz_mul(out,out,a); fmpz_clear(a);
}
static void strip(fmpz_t g,const fmpz_t x){ /* remove from g every prime dividing gcd(g,x) */
  fmpz_t d; fmpz_init(d); fmpz_gcd(d,g,x);
  while(!fmpz_is_one(d)){ fmpz_divexact(g,g,d); fmpz_gcd(d,g,d);} fmpz_clear(d);
}
static long nleaf=0;
static void leaf(long n,const fmpz_t X){
  fmpz_t g; fmpz_init_set(g,p+n); strip(g,X);
  priv[n]= !fmpz_is_one(g); ubits[n]=fmpz_bits(g);
  if(chk[n]){ for(long i=0;i<nchk;i++) if(chkn[i]==n) fmpz_set(chkR+i,X);}
  fmpz_clear(g); nleaf++;
}
typedef struct node{fmpz_t T; struct node *l,*r; long lo,hi;} node;
static node* build(long lo,long hi){
  node *v=malloc(sizeof(node)); v->lo=lo; v->hi=hi; fmpz_init(v->T);
  if(hi-lo==1){ v->l=v->r=0; fmpz_set(v->T,p+lo); return v;}
  long mid=split(lo,hi); v->l=build(lo,mid); v->r=build(mid,hi);
  fmpz_mul(v->T,v->l->T,v->r->T); return v;
}
static void descend(node *v, fmpz_t X){ /* consumes X; T of v is already freed by parent */
  if(!v->l){ leaf(v->lo,X); fmpz_clear(X); fmpz_clear(v->T); free(v); return;}
  fmpz_t XL,XR; fmpz_init(XL); fmpz_init(XR);
  fmpz_mul(XL,v->r->T,X); fmpz_mod(XL,XL,v->l->T);
  fmpz_mul(XR,v->l->T,X); fmpz_mod(XR,XR,v->r->T);
  fmpz_clear(X); fmpz_clear(v->T);
  node *l=v->l,*r=v->r; free(v);
  if(l->l){ fmpz_clear(l->T); fmpz_init(l->T);} if(r->l){ fmpz_clear(r->T); fmpz_init(r->T);}
  descend(l,XL); descend(r,XR);
}
static void solve(long lo,long hi,fmpz_t X){ /* consumes X = (P/T) mod T */
  if(pre[hi]-pre[lo] <= THR || hi-lo<=2){
    node *v=build(lo,hi); fmpz_clear(v->T); fmpz_init(v->T); descend(v,X); return;
  }
  long mid=split(lo,hi); fmpz_t A,B,XL,XR; fmpz_init(A);fmpz_init(B);fmpz_init(XL);fmpz_init(XR);
  prod(A,lo,mid); prod(B,mid,hi);
  fmpz_mul(XL,B,X); fmpz_mod(XL,XL,A);
  fmpz_mul(XR,A,X); fmpz_mod(XR,XR,B);
  fmpz_clear(X); fmpz_clear(A); fmpz_clear(B);
  if(pre[hi]-pre[lo] > 1e8) LOG("split [%ld,%ld) at %ld done\n",lo,hi,mid);
  solve(lo,mid,XL); solve(mid,hi,XR);
}
/* c_n: strip from p(n) all primes dividing prod_{k<n} p(k) */
static void onesided(fmpz_t c,long n){
  fmpz_t Q,t; fmpz_init(Q); fmpz_init(t); fmpz_one(Q);
  for(long k=1;k<n;){ /* batch a few factors before reducing */
    fmpz_one(t); long cnt=0; while(k<n && cnt<4){fmpz_mul(t,t,p+k);k++;cnt++;}
    fmpz_mul(Q,Q,t); fmpz_mod(Q,Q,p+n);
  }
  fmpz_set(c,p+n); strip(c,Q); fmpz_clear(Q); fmpz_clear(t);
}
static unsigned long mod61(const fmpz_t x){ fmpz_t m,r; fmpz_init(m); fmpz_init(r);
  fmpz_set_ui(m,M61); fmpz_mod(r,x,m); unsigned long v=fmpz_get_ui(r); fmpz_clear(m); fmpz_clear(r); return v;}

int main(int argc,char**argv){
  T0=now(); N=atol(argv[1]); THR=(argc>2)?atol(argv[2]):(1L<<27);
  int verify_vec=(argc>3)?atoi(argv[3]):1;
  flint_set_num_threads(2);
  partitions(); LOG("partitions computed up to %ld\n",N);
  /* known values */
  { const char *kv[][2]={{"100","190569292"},{"200","3972999029388"},
      {"1000","24061467864032622473692149727991"},{"10000",0}};
    for(int i=0;kv[i][1];i++){ long n=atol(kv[i][0]); if(n>N) continue; fmpz_t a; fmpz_init(a); fmpz_set_str(a,kv[i][1],10);
      LOG("known p(%ld): %s\n",n,fmpz_equal(a,p+n)?"OK":"MISMATCH"); fmpz_clear(a);}
  }
  { /* HRR (FLINT arith_number_of_partitions) spot checks */
    long tn[]={1,2,3,4,5,7,50,1234,9999,10000,54321,99999,100000,123457,299999,300000,500000,777777,999999,1000000};
    flint_rand_t st; flint_rand_init(st); int bad=0,cnt=0;
    for(int i=0;i<20+30;i++){ long n= i<20? tn[i] : 1+(long)(n_randint(st,N)); if(n>N) continue;
      fmpz_t a; fmpz_init(a); arith_number_of_partitions(a,n); if(!fmpz_equal(a,p+n)){bad++; LOG("HRR MISMATCH at %ld\n",n);} cnt++; fmpz_clear(a);}
    LOG("HRR spot checks: %d values, %d mismatches\n",cnt,bad); flint_rand_clear(st);
  }
  if(verify_vec){ fmpz *q=_fmpz_vec_init(N+1); arith_number_of_partitions_vec(q,N+1);
    LOG("arith_number_of_partitions_vec(0..N) vs pentagonal: %s\n", _fmpz_vec_equal(q,p,N+1)?"ALL EQUAL":"DIFFER");
    _fmpz_vec_clear(q,N+1);}
  pre=malloc(sizeof(double)*(N+2)); pre[1]=0; for(long i=1;i<=N;i++) pre[i+1]=pre[i]+fmpz_bits(p+i);
  LOG("total bits of prod p(1..N) ~ %.4g\n",pre[N+1]);
  priv=calloc(N+2,1); ubits=calloc(N+2,sizeof(int)); chk=calloc(N+2,1);
  long req[]={1000,5000,20000,50000,99999,100000,299999,300000,500000,999999,1000000,1500000,1999999,2000000};
  int nreq=sizeof(req)/sizeof(long);
  nchk=nreq+8; chkn=malloc(sizeof(long)*nchk); chkR=_fmpz_vec_init(nchk);
  { flint_rand_t st; flint_rand_init(st);
    for(long i=0;i<nchk;i++){ chkn[i]= i<nreq? req[i] : 2+(long)n_randint(st,N-1); if(chkn[i]<=N) chk[chkn[i]]=1; } flint_rand_clear(st);}
  /* all-others tree over indices [1, N+1) */
  fmpz_t X; fmpz_init(X); fmpz_one(X);
  solve(1,N+1,X);
  LOG("tree done, %ld leaves\n",nleaf);
  /* spot check leaf values with literal (P mod p(n)^2)/p(n) computed by streaming */
  for(long i=0;i<nchk;i++){ long n=chkn[i]; if(n>N) continue;
    fmpz_t m,Q; fmpz_init(m); fmpz_init(Q); fmpz_mul(m,p+n,p+n); fmpz_one(Q);
    for(long k=1;k<=N;k++){ fmpz_mul(Q,Q,p+k); if((k&3)==0||k==N) fmpz_mod(Q,Q,m);}
    int ok = fmpz_divisible(Q,p+n); fmpz_divexact(Q,Q,p+n);
    LOG("check n=%ld: (P mod p^2)/p %s tree value\n",n,(ok&&fmpz_equal(Q,chkR+i))?"==":"!=");
    fmpz_clear(m); fmpz_clear(Q);}
  /* stats & candidates */
  FILE *f=fopen("ubits.txt","w"); long nopriv=0;
  for(long n=1;n<=N;n++){ fprintf(f,"%ld %ld %d\n",n,(long)fmpz_bits(p+n),ubits[n]); if(!priv[n]) nopriv++; }
  fclose(f);
  LOG("n with no private prime (u_n=1): %ld\n",nopriv);
  printf("no-private list:"); for(long n=1;n<=N;n++) if(!priv[n]) printf(" %ld",n); printf("\n");
  printf("RESULT n<=%ld with NO new prime:",N); long cntres=0; long maxnp=0;
  for(long n=1;n<=N;n++) if(!priv[n]){ fmpz_t c; fmpz_init(c); onesided(c,n);
     if(fmpz_is_one(c)){printf(" %ld",n);cntres++;} fmpz_clear(c); if(n>maxnp) maxnp=n;}
  printf("\n"); LOG("count=%ld (largest n without private prime: %ld)\n",cntres,maxnp);
  for(int i=0;i<nreq;i++){ long n=req[i]; if(n>N) continue; fmpz_t c; fmpz_init(c); onesided(c,n);
    LOG("c_%ld mod (2^61-1) = %lu, bits(c_n)=%ld, bits(p(n))=%ld, bits(u_n)=%d, p(n) mod M61=%lu\n",n,mod61(c),(long)fmpz_bits(c),(long)fmpz_bits(p+n),ubits[n],mod61(p+n)); fmpz_clear(c);}
  return 0;
}
