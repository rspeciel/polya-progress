#include "certification_disk.c"
#include <stdint.h>

static void geometry(double t,double m,interval *g,interval *der,interval *curv,interval *h){
 interval pi={3.141592653589793,3.1415926535897936};interval x=pt(t),nu=pt(m);
 interval u=mul(sub(x,nu),add(x,nu)),s=root(u);
 interval angle=m==0?divide(pi,pt(2)):mul(pt(2),arctan_table_01(root(divide(sub(x,nu),add(x,nu)))));
 *g=divide(sub(s,mul(nu,angle)),pi);if(g->lo<0)g->lo=0;
 *der=neg(divide(angle,pi));*curv=divide(pt(1),mul(pi,s));
 interval num=add(mul(pt(3),mul(x,x)),mul(pt(2),mul(nu,nu)));
 *h=divide(num,mul(mul(mul(pt(24),pi),u),s));
}
static __int128 floor_div128(__int128 a,__int128 m){__int128 q=a/m;if(a%m<0)q--;return q;}
/* Exact Euclidean floor summation, including negative slope/intercept. */
static long floor_sum_signed(long length,long long mod,long long slope,long long intercept){
 __int128 n=length,m=mod,a=slope,b=intercept,ans=0;
 __int128 qa=floor_div128(a,m),qb=floor_div128(b,m);
 ans+=qa*n*(n-1)/2+qb*n;a-=qa*m;b-=qb*m;
 while(1){
  if(a>=m){ans+=(n-1)*n*(a/m)/2;a%=m;}
  if(b>=m){ans+=n*(b/m);b%=m;}
  __int128 y=a*n+b;if(y<m)break;
  n=y/m;b=y%m;__int128 old=m;m=a;a=old;
 }
 return (long)ans;
}
static long floor_sum_lower(long length,long long mod,long long slope,long long intercept){
 /* A decreasing line may be clipped at zero because physical counts are nonnegative. */
 if(slope<0){
  if(intercept<0)return 0;
  __int128 last=(__int128)intercept/(-(__int128)slope);
  if(last+1<length)length=(long)(last+1);
 }
 return floor_sum_signed(length,mod,slope,intercept);
}
static void scalar_bounds(interval g,interval h,long *lo,long *hi){
 interval a=add(g,pt(.25)),b=sub(a,h);
 *lo=b.lo<=0?0:(long)floor(b.lo);*hi=(long)floor(a.hi);
}
static int disk_bracket_poly_impl(double t,long *lower,long *upper,double gap_limit){
 if(!(t>0)||t>10000000)return -1;
 fesetround(FE_TONEAREST);init_atan_table();
 interval g,d,c,e;long l,h;
 geometry(t,0,&g,&d,&c,&e);scalar_bounds(g,e,&l,&h);*lower=l;*upper=h;
 long last=(long)ceil(t)-1,bulk=(long)floor(t-4*cbrt(t));if(bulk>last)bulk=last;if(bulk<0)bulk=0;
 long a=1;const long long Q=4294967296LL;
 long H=(long)ceil(sqrt(t));if(H<1)H=1;
 interval ga,da,ca,ea;
 if(a<=bulk)geometry(t,(double)a,&ga,&da,&ca,&ea);
 while(a<=bulk){
  if(a+H>bulk+1)H=bulk+1-a;long b=a+H;
  interval gb,db,cb,eb;
  geometry(t,(double)b,&gb,&db,&cb,&eb);
  while(H>1){
   interval gap=mul(cb,pt((double)H*H/8));
   if(gap.hi<=gap_limit)break;
   H/=2;b=a+H;geometry(t,(double)b,&gb,&db,&cb,&eb);
  }
  interval gm,dm,cm,em;
  geometry(t,a+H/2.0,&gm,&dm,&cm,&em);
  interval upper_b=add(ga,pt(.25));interval upper_a=divide(sub(gb,ga),pt(H));
  interval lower_b=sub(add(sub(gm,mul(dm,pt(H/2.0))),pt(.25)),eb);interval lower_a=dm;
  long long AU=(long long)ceil(nextafter(upper_a.hi*Q,INFINITY));
  long long BU=(long long)ceil(nextafter(upper_b.hi*Q,INFINITY));
  long long AL=(long long)floor(nextafter(lower_a.lo*Q,-INFINITY));
  long long BL=(long long)floor(nextafter(lower_b.lo*Q,-INFINITY));
  *lower+=2*floor_sum_lower(H,Q,AL,BL);*upper+=2*floor_sum_signed(H,Q,AU,BU);
  a=b;ga=gb;da=db;ca=cb;ea=eb;
 }
 for(;a<=last;a++){
  geometry(t,(double)a,&g,&d,&c,&e);scalar_bounds(g,e,&l,&h);*lower+=2*l;*upper+=2*h;
 }
 return 0;
}
int disk_bracket_poly(double t,long *lower,long *upper){return disk_bracket_poly_impl(t,lower,upper,.005);}
int disk_bracket_poly_coarse(double t,long *lower,long *upper){return disk_bracket_poly_impl(t,lower,upper,.02);}
