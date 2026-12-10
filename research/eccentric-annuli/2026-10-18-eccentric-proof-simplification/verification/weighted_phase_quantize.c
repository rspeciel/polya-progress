/* Certified quantization of the circular scattering phases.
 * Uses the local MPFR ABI/utilities in the independently audited
 * root_bprime_verify.c, and a stable bulk recurrence with an explicit
 * energy-norm error bound. No hardware floating point is used here.
 */
#define PREC 512
#define main weighted_unused_bprime_driver
#include "root_bprime_verify.c"
#undef main
extern int mpfr_mul_2si(F*,const F*,long,int);
extern long mpfr_get_si(const F*,int);

static void phase_point(I *out,const F *x) {
 mpfr_set(out->lo,x,RN);mpfr_set(out->hi,x,RN);
}
static void phase_radius(I *out,const F *x,const F *rad) {
 mpfr_sub(out->lo,x,rad,RD);mpfr_add(out->hi,x,rad,RU);
}
static int phase_width(const I *a,const F *eps,F *tmp) {
 mpfr_sub(tmp,a->hi,a->lo,RU);
 return mpfr_number_p(tmp)&&mpfr_cmp_ui(tmp,0)>=0&&mpfr_cmp(tmp,eps)<=0;
}
static void square_interval(I *out,const I *a,F *tmp) {
 square_lower(out->lo,a);
 mpfr_sqr(out->hi,a->lo,RU);mpfr_sqr(tmp,a->hi,RU);
 if(mpfr_cmp(tmp,out->hi)>0)mpfr_set(out->hi,tmp,RU);
}
static void product_interval(I *out,const I *a,const I *b,F *tmp) {
 mpfr_mul(out->lo,a->lo,b->lo,RD);
 mpfr_mul(tmp,a->lo,b->hi,RD);if(mpfr_cmp(tmp,out->lo)<0)mpfr_set(out->lo,tmp,RD);
 mpfr_mul(tmp,a->hi,b->lo,RD);if(mpfr_cmp(tmp,out->lo)<0)mpfr_set(out->lo,tmp,RD);
 mpfr_mul(tmp,a->hi,b->hi,RD);if(mpfr_cmp(tmp,out->lo)<0)mpfr_set(out->lo,tmp,RD);
 mpfr_mul(out->hi,a->lo,b->lo,RU);
 mpfr_mul(tmp,a->lo,b->hi,RU);if(mpfr_cmp(tmp,out->hi)>0)mpfr_set(out->hi,tmp,RU);
 mpfr_mul(tmp,a->hi,b->lo,RU);if(mpfr_cmp(tmp,out->hi)>0)mpfr_set(out->hi,tmp,RU);
 mpfr_mul(tmp,a->hi,b->hi,RU);if(mpfr_cmp(tmp,out->hi)>0)mpfr_set(out->hi,tmp,RU);
}
static void divide_positive(I *out,const I *num,const I *den) {
 mpfr_div(out->lo,num->lo,mpfr_cmp_ui(num->lo,0)<0?den->lo:den->hi,RD);
 mpfr_div(out->hi,num->hi,mpfr_cmp_ui(num->hi,0)<0?den->hi:den->lo,RU);
}
static int quantize_coordinate(const I *a,long *out,long bits,F *tmp) {
 mpfr_mul_2si(tmp,a->lo,bits,RD);
 if(!mpfr_number_p(tmp))return 0;
 long lo=mpfr_get_si(tmp,RD);
 mpfr_mul_2si(tmp,a->hi,bits,RU);
 if(!mpfr_number_p(tmp))return 0;
 long hi=mpfr_get_si(tmp,RU);
 if(hi<lo||hi-lo>2)return 0;
 long mid=(lo+hi)/2,Q=1L<<bits;
 if(mid>Q)mid=Q;if(mid< -Q)mid= -Q;
 *out=mid;
 return 1;
}

/* At the exact dyadic t=numerator/denominator, returns integer coordinates
 * of c_m(t), 0<=m<=N. Each coordinate differs from its integer/Q by <=1/Q.
 * Returned error codes are certificate failures, never silently accepted.
 */
int circular_phase_quantized(unsigned long numerator,unsigned long denominator,
                             unsigned long N,long bits,long *real,long *imag) {
 if(!numerator||!denominator||(denominator&(denominator-1))||bits<16||bits>28)return 1;
 unsigned long floorx=numerator/denominator;
 if(floorx>500||N<floorx+100||N>floorx+101)return 2;
 active_prec=512;
 I jp,jc,jn,yp,yc,yn,c,j2,y2,den,num,prod,quot;
 I *iv[]={&jp,&jc,&jn,&yp,&yc,&yn,&c,&j2,&y2,&den,&num,&prod,&quot};
 for(unsigned long i=0;i<sizeof(iv)/sizeof(iv[0]);i++)ini(iv[i]);
 F_t x,tmp,eps,rad,jprev,jcur,jnext,yprev,ycur,ynext;
 F *fv[]={x,tmp,eps,rad,jprev,jcur,jnext,yprev,ycur,ynext};
 for(unsigned long i=0;i<sizeof(fv)/sizeof(fv[0]);i++)init(fv[i]);
 mpfr_set_ui(x,numerator,RN);mpfr_div_ui(x,x,denominator,RN);
 unsigned long M=floorx>=2?floorx-1:0;
 mpfr_set_ui(eps,1,RN);mpfr_mul_2si(eps,eps,-470,RN);
 mpfr_mul_ui(rad,x,2*(M+2),RU);mpfr_mul(rad,rad,eps,RU);
 base(&jp,x,0);base(&jc,x,1);base(&yp,x,2);base(&yc,x,3);
 int rc=0;
 if(!phase_width(&jp,eps,tmp)||!phase_width(&jc,eps,tmp)||
    !phase_width(&yp,eps,tmp)||!phase_width(&yc,eps,tmp)){rc=3;goto done;}
 mpfr_set(jprev,jp.lo,RN);mpfr_set(jcur,jc.lo,RN);
 mpfr_set(yprev,yp.lo,RN);mpfr_set(ycur,yc.lo,RN);
 for(unsigned long n=0;n<=N;n++) {
  if(n&&n<=M){phase_radius(&jc,jcur,rad);phase_radius(&yc,ycur,rad);}
  I *jj=n?&jc:&jp,*yy=n?&yc:&yp;
  square_interval(&j2,jj,tmp);square_interval(&y2,yy,tmp);
  mpfr_add(den.lo,j2.lo,y2.lo,RD);mpfr_add(den.hi,j2.hi,y2.hi,RU);
  if(mpfr_cmp_ui(den.lo,0)<=0){rc=4;goto done;}
  mpfr_sub(num.lo,y2.lo,j2.hi,RD);mpfr_sub(num.hi,y2.hi,j2.lo,RU);
  divide_positive(&quot,&num,&den);
  if(!quantize_coordinate(&quot,&real[n],bits,tmp)){rc=5;goto done;}
  product_interval(&prod,jj,yy,tmp);
  mpfr_neg(num.lo,prod.hi,RD);mpfr_mul_ui(num.lo,num.lo,2,RD);
  mpfr_neg(num.hi,prod.lo,RU);mpfr_mul_ui(num.hi,num.hi,2,RU);
  divide_positive(&quot,&num,&den);
  if(!quantize_coordinate(&quot,&imag[n],bits,tmp)){rc=6;goto done;}
  if(n==0)continue;
  if(n==N)break;
  mpfr_ui_div(c.lo,2*n,x,RD);mpfr_ui_div(c.hi,2*n,x,RU);
  if(n<M) {
   phase_point(&jc,jcur);phase_point(&jp,jprev);
   phase_point(&yc,ycur);phase_point(&yp,yprev);
   recurrence(&jn,&c,&jc,&jp);recurrence(&yn,&c,&yc,&yp);
   if(!phase_width(&jn,eps,tmp)||!phase_width(&yn,eps,tmp)){rc=7;goto done;}
   mpfr_set(jnext,jn.lo,RN);mpfr_set(ynext,yn.lo,RN);
   mpfr_set(jprev,jcur,RN);mpfr_set(jcur,jnext,RN);
   mpfr_set(yprev,ycur,RN);mpfr_set(ycur,ynext,RN);
  } else {
   if(n==M){phase_radius(&jp,jprev,rad);phase_radius(&yp,yprev,rad);}
   recurrence(&jn,&c,&jc,&jp);recurrence(&yn,&c,&yc,&yp);
   cpy(&jp,&jc);cpy(&jc,&jn);cpy(&yp,&yc);cpy(&yc,&yn);
  }
 }
 done:
 for(unsigned long i=0;i<sizeof(iv)/sizeof(iv[0]);i++)clr(iv[i]);
 for(unsigned long i=0;i<sizeof(fv)/sizeof(fv[0]);i++)mpfr_clear(fv[i]);
 return rc;
}
