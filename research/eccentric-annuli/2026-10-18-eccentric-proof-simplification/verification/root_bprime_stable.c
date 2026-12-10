/* Constant-precision variant of root_bprime_verify.c.
 * Bulk recurrence errors use an energy norm rather than rectangular
 * propagation.  For z[n+1]=(2n/t)z[n]-z[n-1], the homogeneous
 * propagator up to M=floor(t)-1 has Euclidean norm <=2t.
 * Each computed local residual is rigorously bounded by eps=2^-470;
 * the two initial component errors satisfy the same bound.  Thus
 * |z[n]-computed[n]| <=2t(M+2)eps for every n<=M.
 * The last ~102 orders use ordinary directed interval recurrence.
 */
#define main slow_main
#include "root_bprime_verify.c"
#undef main
extern int mpfr_mul_2si(F*,const F*,long,int);

static void point(I *out,const F *x) {
 mpfr_set(out->lo,x,RN);mpfr_set(out->hi,x,RN);
}
static void radius(I *out,const F *x,const F *rad) {
 mpfr_sub(out->lo,x,rad,RD);mpfr_add(out->hi,x,rad,RU);
}
static void width_check(const I *a,const F *eps,F *tmp) {
 mpfr_sub(tmp,a->hi,a->lo,RU);
 if(mpfr_cmp(tmp,eps)>0 || mpfr_cmp_ui(tmp,0)<0) {
  fprintf(stderr,"local recurrence/base residual too large\n");exit(20);
 }
}
static void fast_sum(F *out,F *omega0,const F *x,unsigned long floorx,
                     unsigned long N,const F *pi) {
 if(floorx<3) {sum_omega(out,omega0,x,N,pi);return;}
 unsigned long M=floorx-1;
 I jp,jc,jn,yp,yc,yn,c;ini(&jp);ini(&jc);ini(&jn);ini(&yp);ini(&yc);ini(&yn);ini(&c);
 F_t w,a,b,zmin,zprevmax,rho,denom,tail,eps,rad,jprev,jcur,jnext,yprev,ycur,ynext;
 F *buf[]={w,a,b,zmin,zprevmax,rho,denom,tail,eps,rad,jprev,jcur,jnext,yprev,ycur,ynext};
 for(unsigned long i=0;i<sizeof(buf)/sizeof(buf[0]);i++)init(buf[i]);
 mpfr_set_ui(eps,1,RN);mpfr_mul_2si(eps,eps,-470,RN);
 mpfr_mul_ui(rad,x,2*(M+2),RU);mpfr_mul(rad,rad,eps,RU);
 base(&jp,x,0);base(&jc,x,1);base(&yp,x,2);base(&yc,x,3);
 width_check(&jp,eps,a);width_check(&jc,eps,a);width_check(&yp,eps,a);width_check(&yc,eps,a);
 mpfr_set(jprev,jp.lo,RN);mpfr_set(jcur,jc.lo,RN);
 mpfr_set(yprev,yp.lo,RN);mpfr_set(ycur,yc.lo,RN);
 omega_upper(omega0,&jp,&yp,x,pi,a,b);mpfr_set_ui(out,0,RD);
 for(unsigned long n=1;n<=N;n++) {
  if(n<=M) {radius(&jc,jcur,rad);radius(&yc,ycur,rad);}
  omega_upper(w,&jc,&yc,x,pi,a,b);mpfr_add(out,out,w,RU);
  if(n==N)break;
  mpfr_ui_div(c.lo,2*n,x,RD);mpfr_ui_div(c.hi,2*n,x,RU);
  if(n<M) {
   point(&jc,jcur);point(&jp,jprev);point(&yc,ycur);point(&yp,yprev);
   recurrence(&jn,&c,&jc,&jp);recurrence(&yn,&c,&yc,&yp);
   width_check(&jn,eps,a);width_check(&yn,eps,a);
   mpfr_set(jnext,jn.lo,RN);mpfr_set(ynext,yn.lo,RN);
   mpfr_set(jprev,jcur,RN);mpfr_set(jcur,jnext,RN);
   mpfr_set(yprev,ycur,RN);mpfr_set(ycur,ynext,RN);
  } else {
   if(n==M) {radius(&jp,jprev,rad);radius(&yp,yprev,rad);}
   recurrence(&jn,&c,&jc,&jp);recurrence(&yn,&c,&yc,&yp);
   cpy(&jp,&jc);cpy(&jc,&jn);cpy(&yp,&yc);cpy(&yc,&yn);
  }
 }
 if(mpfr_cmp_ui(yc.hi,0)>=0||mpfr_cmp_ui(yp.hi,0)>=0) {fprintf(stderr,"Y tail signs not proved\n");exit(3);}
 mpfr_neg(zmin,yc.hi,RD);mpfr_neg(zprevmax,yp.lo,RU);
 mpfr_ui_div(a,N,x,RU);mpfr_mul(a,a,zprevmax,RU);
 if(mpfr_cmp(zmin,a)<0) {fprintf(stderr,"Y tail ratio not proved\n");exit(4);}
 mpfr_set_ui(a,N,RD);mpfr_sub(a,a,x,RD);
 if(mpfr_cmp_ui(a,1)<0) {fprintf(stderr,"tail threshold too low\n");exit(5);}
 mpfr_sqr(rho,x,RU);mpfr_div_ui(rho,rho,(N+1)*(N+1),RU);
 mpfr_set_ui(denom,1,RD);mpfr_sub(denom,denom,rho,RD);
 if(mpfr_cmp_ui(denom,0)<=0) {fprintf(stderr,"tail ratio >=1\n");exit(6);}
 mpfr_sqr(a,zmin,RD);mpfr_mul(a,a,x,RD);mpfr_mul(a,a,pi,RD);
 mpfr_ui_div(tail,4,a,RU);mpfr_mul(tail,tail,rho,RU);mpfr_div(tail,tail,denom,RU);mpfr_add(out,out,tail,RU);
 clr(&jp);clr(&jc);clr(&jn);clr(&yp);clr(&yc);clr(&yn);clr(&c);
 for(unsigned long i=0;i<sizeof(buf)/sizeof(buf[0]);i++)mpfr_clear(buf[i]);
}

#ifndef BPRIME_STABLE_NO_MAIN
int main(int argc,char **argv) {
 unsigned long last=1728*8,first=8;
 if(argc>1)last=strtoul(argv[1],0,10);
 if(argc>2)first=strtoul(argv[2],0,10);
 if(first<8||last>1728*8||last<=first)return 10;
 active_prec=512;
 F_t a,b,pi,sum,w0a,w0b,upper,target,excess,maxexcess,tmp1,tmp2;
 F *buf[]={a,b,pi,sum,w0a,w0b,upper,target,excess,maxexcess,tmp1,tmp2};
 for(unsigned long i=0;i<sizeof(buf)/sizeof(buf[0]);i++)init(buf[i]);
 I j0,y0;ini(&j0);ini(&y0);mpfr_const_pi(pi,RD);mpfr_set_ui(maxexcess,0,RD);
 unsigned long maxcell=0;
 printf("MPFR %s precision512 stable_bulk eps2^-470 domain [%lu/8,%lu/8]\n",mpfr_get_version(),first,last);fflush(stdout);
 for(unsigned long n=first;n<last;n++) {
  mpfr_set_ui(a,n,RN);mpfr_div_ui(a,a,8,RN);mpfr_set_ui(b,n+1,RN);mpfr_div_ui(b,b,8,RN);
  base(&j0,a,0);base(&y0,a,2);omega_upper(w0a,&j0,&y0,a,pi,tmp1,tmp2);
  unsigned long N=(n+8)/8+100;
  fast_sum(sum,w0b,b,(n+1)/8,N,pi);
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
#endif
