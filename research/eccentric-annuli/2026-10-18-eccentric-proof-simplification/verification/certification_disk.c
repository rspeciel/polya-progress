#include <math.h>
#include <stddef.h>
typedef struct { long prec; int sign; long exp; unsigned long *limbs; } mpfr_struct;
typedef mpfr_struct mpfr_t[1];
typedef mpfr_struct *mpfr_ptr;
typedef const mpfr_struct *mpfr_srcptr;
extern void mpfr_init2(mpfr_ptr,long);
extern void mpfr_clear(mpfr_ptr);
extern int mpfr_set_d(mpfr_ptr,double,int);
extern int mpfr_set_ui(mpfr_ptr,unsigned long,int);
extern int mpfr_add(mpfr_ptr,mpfr_srcptr,mpfr_srcptr,int);
extern int mpfr_sub(mpfr_ptr,mpfr_srcptr,mpfr_srcptr,int);
extern int mpfr_mul(mpfr_ptr,mpfr_srcptr,mpfr_srcptr,int);
extern int mpfr_mul_ui(mpfr_ptr,mpfr_srcptr,unsigned long,int);
extern int mpfr_div(mpfr_ptr,mpfr_srcptr,mpfr_srcptr,int);
extern int mpfr_sqrt(mpfr_ptr,mpfr_srcptr,int);
extern int mpfr_acos(mpfr_ptr,mpfr_srcptr,int);
extern int mpfr_jn(mpfr_ptr,long,mpfr_srcptr,int);
extern int mpfr_atan(mpfr_ptr,mpfr_srcptr,int);
extern int mpfr_const_pi(mpfr_ptr,int);
extern int mpfr_cmp_ui(mpfr_srcptr,unsigned long);
extern long mpfr_get_si(mpfr_srcptr,int);
extern double mpfr_get_d(mpfr_srcptr,int);
enum {NEAR=0,UP=2,DOWN=3};

/* Returns rigorous lower/upper disk counts from FLPS phase enclosures. */
int disk_bracket(double t,long *lower,long *upper) {
 if(!(t>0) || t>10000000) return -1;
 mpfr_t x,x2,nu,nu2,u,slo,shi,alo,ahi,rlo,rhi,pi_lo,pi_hi,numlo,numhi,glo,ghi,tmp,err,den,num,quarter;
 mpfr_ptr vars[]={x,x2,nu,nu2,u,slo,shi,alo,ahi,rlo,rhi,pi_lo,pi_hi,numlo,numhi,glo,ghi,tmp,err,den,num,quarter};
 size_t count=sizeof(vars)/sizeof(vars[0]);
 for(size_t i=0;i<count;i++) mpfr_init2(vars[i],128);
 mpfr_set_d(x,t,NEAR);mpfr_mul(x2,x,x,NEAR); /* exact: binary64 squared fits 106 bits */
 mpfr_set_d(quarter,.25,NEAR);mpfr_const_pi(pi_lo,DOWN);mpfr_const_pi(pi_hi,UP);
 *lower=*upper=0;
 long maxn=(long)ceil(t)-1;
 for(long n=0;n<=maxn;n++) {
  mpfr_set_ui(nu,(unsigned long)n,NEAR);mpfr_mul(nu2,nu,nu,NEAR);mpfr_sub(u,x2,nu2,NEAR); /* exact */
  mpfr_sqrt(slo,u,DOWN);mpfr_sqrt(shi,u,UP);
  mpfr_div(rlo,nu,x,DOWN);mpfr_div(rhi,nu,x,UP);
  mpfr_acos(alo,rhi,DOWN);mpfr_acos(ahi,rlo,UP);
  mpfr_mul_ui(tmp,ahi,n,UP);mpfr_sub(numlo,slo,tmp,DOWN);
  if(mpfr_cmp_ui(numlo,0)<0)mpfr_set_ui(numlo,0,NEAR);
  mpfr_mul_ui(tmp,alo,n,DOWN);mpfr_sub(numhi,shi,tmp,UP);
  mpfr_div(glo,numlo,pi_hi,DOWN);mpfr_div(ghi,numhi,pi_lo,UP);
  mpfr_mul_ui(num,x2,3,UP);mpfr_mul_ui(tmp,nu2,2,UP);mpfr_add(num,num,tmp,UP);
  mpfr_mul(den,u,slo,DOWN);mpfr_mul(den,den,pi_lo,DOWN);mpfr_mul_ui(den,den,24,DOWN);mpfr_div(err,num,den,UP);
  mpfr_add(glo,glo,quarter,DOWN);mpfr_sub(glo,glo,err,DOWN);mpfr_add(ghi,ghi,quarter,UP);
  long lo=mpfr_cmp_ui(glo,0)<=0?0:mpfr_get_si(glo,DOWN);long hi=mpfr_get_si(ghi,DOWN);
  *lower+=(n==0?1:2)*lo;*upper+=(n==0?1:2)*hi;
 }
 for(size_t i=0;i<count;i++)mpfr_clear(vars[i]);
 return 0;
}

#include <float.h>
#include <fenv.h>
#if FLT_RADIX != 2 || DBL_MANT_DIG != 53
#error Requires IEEE binary64
#endif

typedef struct {double lo,hi;} interval;
static interval pt(double x){interval a={x,x};return a;}
static interval add(interval a,interval b){interval c={nextafter(a.lo+b.lo,-INFINITY),nextafter(a.hi+b.hi,INFINITY)};return c;}
static interval neg(interval a){interval c={-a.hi,-a.lo};return c;}
static interval sub(interval a,interval b){return add(a,neg(b));}
static interval mul(interval a,interval b){
 double p[]={a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi};double l=p[0],h=p[0];
 for(int j=1;j<4;j++){if(p[j]<l)l=p[j];if(p[j]>h)h=p[j];}
 interval c={nextafter(l,-INFINITY),nextafter(h,INFINITY)};return c;
}
static interval divide(interval a,interval b){
 interval r={nextafter(1/b.hi,-INFINITY),nextafter(1/b.lo,INFINITY)};return mul(a,r);
}
/* Each square-root endpoint is checked by outward square multiplication;
   correctness therefore does not require an accuracy promise for libc sqrt. */
static interval root(interval a){
 interval c={sqrt(a.lo),sqrt(a.hi)};
 if(a.lo==0)c.lo=0;
 else while(nextafter(c.lo*c.lo,INFINITY)>a.lo)c.lo=nextafter(c.lo,-INFINITY);
 if(a.hi==0)c.hi=0;
 else while(nextafter(c.hi*c.hi,-INFINITY)<a.hi)c.hi=nextafter(c.hi,INFINITY);
 return c;
}
static interval arctan_small(interval x){
 interval x2=mul(x,x),term=x,sum=pt(0);
 for(int j=0;j<8;j++){
  interval v=divide(term,pt(2*j+1));
  sum=(j%2)?sub(sum,v):add(sum,v);term=mul(term,x2);
 }
 /* Eight terms: the first omitted positive term bounds the remainder. */
 interval rem=divide(term,pt(17));
 sum.hi=nextafter(sum.hi+rem.hi,INFINITY);
 return sum;
}
static interval arctan_01(interval x){
 double factor=1;
 while(x.hi>.1){x=divide(x,add(pt(1),root(add(pt(1),mul(x,x)))));factor*=2;}
 return mul(pt(factor),arctan_small(x));
}
static interval atan_table[65];
static int atan_ready=0;
static void init_atan_table(void){
 if(atan_ready)return;
 mpfr_t x,y;mpfr_init2(x,128);mpfr_init2(y,128);
 for(int j=0;j<=64;j++){
  mpfr_set_d(x,j/64.0,NEAR);
  mpfr_atan(y,x,DOWN);atan_table[j].lo=mpfr_get_d(y,DOWN);
  mpfr_atan(y,x,UP);atan_table[j].hi=mpfr_get_d(y,UP);
 }
 mpfr_clear(x);mpfr_clear(y);atan_ready=1;
}
static interval arctan_table_01(interval x){
 int j=(int)floor((x.lo+x.hi)*32+.5);if(j<0)j=0;if(j>64)j=64;
 interval a=pt(j/64.0);
 interval r=divide(sub(x,a),add(pt(1),mul(x,a)));
 if(r.lo<-.02||r.hi>.02)return arctan_01(x);
 interval r2=mul(r,r),term=r,sum=pt(0);
 for(int k=0;k<4;k++){
  interval v=divide(term,pt(2*k+1));sum=(k%2)?sub(sum,v):add(sum,v);term=mul(term,r2);
 }
 interval rem=divide(term,pt(9));double e=fmax(fabs(rem.lo),fabs(rem.hi));
 sum.lo=nextafter(sum.lo-e,-INFINITY);sum.hi=nextafter(sum.hi+e,INFINITY);
 return add(atan_table[j],sum);
}
static int disk_bracket_impl(double t,long *lower,long *upper,int resolve){
 if(!(t>0)||t>10000000)return -1;
 fesetround(FE_TONEAREST);
 init_atan_table();
 mpfr_t sx,sv;
 if(resolve){mpfr_init2(sx,80);mpfr_init2(sv,80);mpfr_set_d(sx,t,NEAR);}
 /* These exact binary64 numbers enclose pi, as can also be checked by MPFR. */
 interval pi={3.141592653589793,3.1415926535897936};
 interval x=pt(t),x2=mul(x,x),quarter=pt(.25);
 *lower=*upper=0;long maxn=(long)ceil(t)-1;
 for(long n=0;n<=maxn;n++){
  interval nu=pt((double)n),nu2=mul(nu,nu),u=sub(x2,nu2);
  /* Recompute t^2-n^2 as (t-n)(t+n) to preserve positivity near n=t. */
  u=mul(sub(x,nu),add(x,nu));
  if(u.lo<=0)return -2;
  interval s=root(u);
  interval acosv=n==0?divide(pi,pt(2)):mul(pt(2),arctan_table_01(root(divide(sub(x,nu),add(x,nu)))));
  interval g=divide(sub(s,mul(nu,acosv)),pi);
  if(g.lo<0)g.lo=0;
  interval num=add(mul(pt(3),x2),mul(pt(2),nu2));
  interval den=mul(mul(mul(pt(24),pi),u),s);interval err=divide(num,den);
  interval hi=add(g,quarter);interval lo=sub(hi,err);
  long a=lo.lo<=0?0:(long)floor(lo.lo);long b=(long)floor(hi.hi);
  if(resolve && b==a+1){
   mpfr_jn(sv,n,sx,NEAR);int sign=mpfr_cmp_ui(sv,0);
   if(sign){if((sign>0)==(a%2==0))b=a;else a=b;}
  }
  *lower+=(n==0?1:2)*a;*upper+=(n==0?1:2)*b;
 }
 if(resolve){mpfr_clear(sx);mpfr_clear(sv);}
 return 0;
}
int disk_bracket_fast(double t,long *lower,long *upper){return disk_bracket_impl(t,lower,upper,0);}
int disk_bracket_sharp(double t,long *lower,long *upper){return disk_bracket_impl(t,lower,upper,1);}

