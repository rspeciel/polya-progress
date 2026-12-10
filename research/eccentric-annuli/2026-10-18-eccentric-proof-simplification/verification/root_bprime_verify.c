/* Directed MPFR interval certificate for B'(t) <= t/2 + 3/5.
 * Domain: 1 <= t <= 1728; mesh endpoints are exact multiples of 1/8.
 * MPFR 4.x ABI declarations are local because development headers are absent.
 * No hardware floating-point value participates in an acceptance decision.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>

typedef struct { long prec; int sign; long exp; unsigned long *limbs; } F;
typedef F F_t[1];
enum { RN=0, RZ=1, RU=2, RD=3 };
extern void mpfr_init2(F*,long), mpfr_clear(F*);
extern void mpfr_set_prec(F*,long);
extern int mpfr_set_ui(F*,unsigned long,int), mpfr_set(F*,const F*,int);
extern int mpfr_add(F*,const F*,const F*,int), mpfr_sub(F*,const F*,const F*,int);
extern int mpfr_mul(F*,const F*,const F*,int), mpfr_div(F*,const F*,const F*,int);
extern int mpfr_mul_ui(F*,const F*,unsigned long,int), mpfr_div_ui(F*,const F*,unsigned long,int);
extern int mpfr_ui_div(F*,unsigned long,const F*,int), mpfr_sqr(F*,const F*,int);
extern int mpfr_neg(F*,const F*,int), mpfr_const_pi(F*,int);
extern int mpfr_j0(F*,const F*,int), mpfr_j1(F*,const F*,int);
extern int mpfr_y0(F*,const F*,int), mpfr_y1(F*,const F*,int);
extern int mpfr_cmp(const F*,const F*), mpfr_cmp_ui(const F*,unsigned long);
extern int mpfr_number_p(const F*);
extern double mpfr_get_d(const F*,int);
extern const char *mpfr_get_version(void);

typedef struct { F_t lo,hi; } I;
#ifndef PREC
#define PREC 4096
#endif
static long active_prec=PREC;
static void init(F *a) { mpfr_init2(a,active_prec); }
static void ini(I *a) { init(a->lo); init(a->hi); }
static void clr(I *a) { mpfr_clear(a->lo); mpfr_clear(a->hi); }
static void cpy(I *a,const I *b) {mpfr_set(a->lo,b->lo,RD);mpfr_set(a->hi,b->hi,RU);}
static void base(I *a,const F *x,int which) {
 int (*f)(F*,const F*,int) = which==0?mpfr_j0:which==1?mpfr_j1:which==2?mpfr_y0:mpfr_y1;
 f(a->lo,x,RD);f(a->hi,x,RU);
}
/* out = c*current - previous, for c positive. */
static void recurrence(I *out,const I *c,const I *current,const I *previous) {
 if(mpfr_cmp_ui(current->lo,0)>=0) {
  mpfr_mul(out->lo,c->lo,current->lo,RD); mpfr_mul(out->hi,c->hi,current->hi,RU);
 } else if(mpfr_cmp_ui(current->hi,0)<=0) {
  mpfr_mul(out->lo,c->hi,current->lo,RD); mpfr_mul(out->hi,c->lo,current->hi,RU);
 } else {
  mpfr_mul(out->lo,c->hi,current->lo,RD); mpfr_mul(out->hi,c->hi,current->hi,RU);
 }
 mpfr_sub(out->lo,out->lo,previous->hi,RD);mpfr_sub(out->hi,out->hi,previous->lo,RU);
}
static void square_lower(F *out,const I *a) {
 if(mpfr_cmp_ui(a->lo,0)>0) mpfr_sqr(out,a->lo,RD);
 else if(mpfr_cmp_ui(a->hi,0)<0) mpfr_sqr(out,a->hi,RD);
 else mpfr_set_ui(out,0,RD);
}
static void omega_upper(F *out,const I *j,const I *y,const F *x,const F *pi,F *tmp1,F *tmp2) {
 square_lower(tmp1,j); square_lower(tmp2,y);mpfr_add(tmp1,tmp1,tmp2,RD);
 mpfr_mul(tmp1,tmp1,x,RD);mpfr_mul(tmp1,tmp1,pi,RD);
 if(mpfr_cmp_ui(tmp1,0)<=0) {fprintf(stderr,"nonpositive modulus lower bound\n");exit(2);}
 mpfr_ui_div(out,4,tmp1,RU);
}
/* Returns an upper enclosure for sum_{m>=1} omega_m(x), and omega_0(x).
 * The tail uses z_m=-Y_m: z_N/z_{N-1}>=N/x, N>=x+1.
 * Then z_{m+1}/z_m>=(m+1)/x by the exact Bessel recurrence.
 */
static void sum_omega(F *out,F *omega0,const F *x,unsigned long N,const F *pi) {
 I jp,jc,jn,yp,yc,yn,c;ini(&jp);ini(&jc);ini(&jn);ini(&yp);ini(&yc);ini(&yn);ini(&c);
 F_t w,a,b,zmin,zprevmax,rho,denom,tail;init(w);init(a);init(b);init(zmin);init(zprevmax);init(rho);init(denom);init(tail);
 base(&jp,x,0);base(&jc,x,1);base(&yp,x,2);base(&yc,x,3);
 omega_upper(omega0,&jp,&yp,x,pi,a,b);mpfr_set_ui(out,0,RD);
 for(unsigned long n=1;n<=N;n++) {
  omega_upper(w,&jc,&yc,x,pi,a,b);mpfr_add(out,out,w,RU);
  if(n==N) break;
  mpfr_ui_div(c.lo,2*n,x,RD);mpfr_ui_div(c.hi,2*n,x,RU);
  recurrence(&jn,&c,&jc,&jp);recurrence(&yn,&c,&yc,&yp);
  cpy(&jp,&jc);cpy(&jc,&jn);cpy(&yp,&yc);cpy(&yc,&yn);
 }
 if(mpfr_cmp_ui(yc.hi,0)>=0 || mpfr_cmp_ui(yp.hi,0)>=0) {fprintf(stderr,"Y tail signs not proved\n");exit(3);}
 mpfr_neg(zmin,yc.hi,RD);mpfr_neg(zprevmax,yp.lo,RU);
 mpfr_ui_div(a,N,x,RU);mpfr_mul(a,a,zprevmax,RU);
 if(mpfr_cmp(zmin,a)<0) {fprintf(stderr,"Y tail ratio not proved\n");exit(4);}
 mpfr_set_ui(a,N,RD);mpfr_sub(a,a,x,RD);
 if(mpfr_cmp_ui(a,1)<0) {fprintf(stderr,"tail threshold too low\n");exit(5);}
 /* rho = x^2/(N+1)^2, upward; tail <= 4/(pi*x*z_N^2) rho/(1-rho). */
 mpfr_sqr(rho,x,RU);mpfr_div_ui(rho,rho,(N+1)*(N+1),RU);
 mpfr_set_ui(denom,1,RD);mpfr_sub(denom,denom,rho,RD);
 if(mpfr_cmp_ui(denom,0)<=0) {fprintf(stderr,"tail ratio >=1\n");exit(6);}
 mpfr_sqr(a,zmin,RD);mpfr_mul(a,a,x,RD);mpfr_mul(a,a,pi,RD);
 mpfr_ui_div(tail,4,a,RU);mpfr_mul(tail,tail,rho,RU);mpfr_div(tail,tail,denom,RU);
 mpfr_add(out,out,tail,RU);
 clr(&jp);clr(&jc);clr(&jn);clr(&yp);clr(&yc);clr(&yn);clr(&c);
 mpfr_clear(w);mpfr_clear(a);mpfr_clear(b);mpfr_clear(zmin);mpfr_clear(zprevmax);mpfr_clear(rho);mpfr_clear(denom);mpfr_clear(tail);
}
int main(int argc,char **argv) {
 unsigned long last=1728*8, first=8;
 if(argc>1) last=strtoul(argv[1],0,10);
 if(argc>2) first=strtoul(argv[2],0,10);
 if(first<8 || last>1728*8 || last<=first) return 10;
 F_t a,b,pi,sum,w0a,w0b,upper,target,excess,maxexcess,tmp1,tmp2;init(a);init(b);init(pi);init(sum);init(w0a);init(w0b);init(upper);init(target);init(excess);init(maxexcess);init(tmp1);init(tmp2);
 I j0,y0;ini(&j0);ini(&y0);mpfr_const_pi(pi,RD);mpfr_set_ui(maxexcess,0,RD);
 unsigned long maxcell=0;
 printf("MPFR %s precision 512+2*ceil(b) domain [%lu/8,%lu/8]\n",mpfr_get_version(),first,last);fflush(stdout);
 for(unsigned long n=first;n<last;n++) {
  active_prec=512+2*((n+8)/8);
  F *resize[]={a,b,pi,sum,w0a,w0b,upper,target,excess,tmp1,tmp2,j0.lo,j0.hi,y0.lo,y0.hi};
  for(unsigned long i=0;i<sizeof(resize)/sizeof(resize[0]);i++) mpfr_set_prec(resize[i],active_prec);
  mpfr_const_pi(pi,RD);
  mpfr_set_ui(a,n,RN);mpfr_div_ui(a,a,8,RN);mpfr_set_ui(b,n+1,RN);mpfr_div_ui(b,b,8,RN);
  base(&j0,a,0);base(&y0,a,2);omega_upper(w0a,&j0,&y0,a,pi,tmp1,tmp2);
  unsigned long N=(n+8)/8+100;
  sum_omega(sum,w0b,b,N,pi);
  mpfr_mul_ui(upper,sum,2,RU);mpfr_add(upper,upper,w0a,RU);mpfr_div(upper,upper,pi,RU);mpfr_div_ui(upper,upper,2,RU);
  mpfr_div_ui(target,a,2,RD);mpfr_sub(excess,upper,target,RU);
  mpfr_set_ui(tmp1,3,RD);mpfr_div_ui(tmp1,tmp1,5,RD);mpfr_add(target,target,tmp1,RD);
  if(!mpfr_number_p(upper)||mpfr_cmp(upper,target)>=0) {printf("FAIL cell [%lu/8,%lu/8] excess %.17g\n",n,n+1,mpfr_get_d(excess,RU));return 1;}
  if(mpfr_cmp(excess,maxexcess)>0) {mpfr_set(maxexcess,excess,RU);maxcell=n;}
  if(n%1024==0) {printf("through %lu/8 max_excess_upper %.17g\n",n+1,mpfr_get_d(maxexcess,RU));fflush(stdout);}
 }
 printf("PASS cells %lu max_excess_upper %.17g max_cell [%lu/8,%lu/8]\n",last-first,mpfr_get_d(maxexcess,RU),maxcell,maxcell+1);
 return 0;
}
