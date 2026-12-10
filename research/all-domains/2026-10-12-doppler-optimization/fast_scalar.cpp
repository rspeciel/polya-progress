// Floating-point discovery only: this is not a certificate verifier.
#include <cmath>
#include <algorithm>
static double interp(const double* a,int n,double h,double x,bool zero){
  if(x<0) return 0;
  double u=x/h;int i=(int)std::floor(u);
  if(i>=n-1) return zero?0:a[n-1];
  double f=u-i;return (1-f)*a[i]+f*a[i+1];
}
extern "C" double doppler_scalar(double q,double s,const double*x,const double*kap,int nk,int nv,int nm,double h,double hs,int gradient){
  double R=interp(x,nv,h,q,true);
  for(int k=0;k<nk;++k){
    const double*w=x+nv*(1+k);
    double a=std::hypot(kap[k],s);
    double B=a+kap[k],Bp=a-kap[k];
    if(kap[k]<0)B=s*s/Bp;else if(kap[k]>0)Bp=s*s/B;
    auto g=[&](double r){return r>0?r*r*r*interp(w,nv,h,r,true):0.;};
    R+=(g(q+B)+(q<B?g(B-q):0))/(2*q*a*B);
    if(q>Bp)R+=g(q-Bp)/(2*q*a*Bp);
  }
  const double*mu=x+nv*(nk+1);
  R+=interp(mu,nm,hs,s,false)*(q*q-s*s);
  if(gradient)R+=q*q/(s*s)*interp(mu+nm,nv,h,q,true);
  return R-1;
}
