// Independent C++ verifier for the Doppler-multishift scalar certificate.
// Proves  R(q,s) = V(q) + sum_k K_k(q,s) + mu(s)(q^2-s^2) - 1 >= -delta
// on (0,qbig] x (0,1] by depth-first bisection with outward-rounded
// double interval arithmetic (every operation followed by nextafter).
// Input: plain text file produced by dump_cert.py
//   SCALE HDEN HSDEN NK NKNOT NMU
//   V[NKNOT] (integers)
//   for each k: KNUM KDEN  W_k[NKNOT]
//   mu[NMU]
// Usage: verify2 cert.txt delta_num delta_den qbig_num qbig_den
#include <cstdio>
#include <numeric>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <algorithm>
#include <cstdint>
using namespace std;
static inline double dn(double x){ return nextafter(x, -INFINITY); }
static inline double up(double x){ return nextafter(x,  INFINITY); }

struct Spl { vector<double> v; double h; int n; bool zb; };

// lower / upper bounds of spline value at exact point x >= 0
static void spl_at(const Spl& S, double x, double& lo, double& hi){
    double t = x / S.h;                 // exact: h is a power of two
    double fl = floor(t);
    long l = (long)fl;
    if (l >= S.n-1){ if(S.zb){lo=0;hi=0;} else {lo=S.v[S.n-1];hi=S.v[S.n-1];} return; }
    double fr = t - fl;                 // exact
    double a = S.v[l], b = S.v[l+1];
    double om_lo = dn(1.0-fr), om_hi = up(1.0-fr);
    if (om_lo < 0) om_lo = 0;
    double p1 = min(dn(a*om_lo), dn(a*om_hi)), p2 = dn(b*fr);
    double q1 = max(up(a*om_lo), up(a*om_hi)), q2 = up(b*fr);
    lo = dn(p1+p2); hi = up(q1+q2);
}
static double spl_min(const Spl& S, double x0, double x1){
    double l0,h0,l1,h1; spl_at(S,x0,l0,h0); spl_at(S,x1,l1,h1);
    double m = min(l0,l1);
    long j1 = (long)floor(x0/S.h)+1, j2 = (long)ceil(x1/S.h)-1;
    if (j1 < 0) j1 = 0; if (j2 > S.n-1) j2 = S.n-1;
    for(long j=j1;j<=j2;j++) m = min(m, S.v[j]);
    if (S.zb && x1 >= (S.n-1)*S.h) m = min(m, 0.0);
    return m;
}
static double spl_max(const Spl& S, double x0, double x1){
    double l0,h0,l1,h1; spl_at(S,x0,l0,h0); spl_at(S,x1,l1,h1);
    double m = max(h0,h1);
    long j1 = (long)floor(x0/S.h)+1, j2 = (long)ceil(x1/S.h)-1;
    if (j1 < 0) j1 = 0; if (j2 > S.n-1) j2 = S.n-1;
    for(long j=j1;j<=j2;j++) m = max(m, S.v[j]);
    return m;
}
// lower bound of g(r)=r^3 W(r) on [r0,r1], r0>=0 ; log-concavity on segments => endpoints and knots
static double gmin(const Spl& W, const vector<double>& G, double r0, double r1){
    if (r0 < 0) r0 = 0;
    double w0l,w0h,w1l,w1h; spl_at(W,r0,w0l,w0h); spl_at(W,r1,w1l,w1h);
    if (w0l<0) w0l=0; if (w1l<0) w1l=0;
    double c0 = dn(dn(dn(r0*r0)*r0)); if (c0<0) c0=0;
    double c1 = dn(dn(dn(r1*r1)*r1)); if (c1<0) c1=0;
    double m = min(dn(c0*w0l), dn(c1*w1l));
    long j1 = (long)floor(r0/W.h)+1, j2 = (long)ceil(r1/W.h)-1;
    if (j1 < 0) j1 = 0; if (j2 > W.n-1) j2 = W.n-1;
    for(long j=j1;j<=j2;j++) m = min(m, G[j]);
    return m < 0 ? 0 : m;
}

int main(int argc, char** argv){
    if (argc < 6){ fprintf(stderr,"usage\n"); return 2; }
    FILE* f = fopen(argv[1],"r");
    long long dnum = atoll(argv[2]), dden = atoll(argv[3]);
    long long qbn = atoll(argv[4]), qbd = atoll(argv[5]);
    double delta_up = up((double)dnum/(double)dden);   // we test lb >= -delta with delta rounded UP? no: must test lb >= -delta exactly
    double delta = (double)dnum/(double)dden;          // exact if dyadic; checked below
    {   // delta must be a dyadic rational (exactly representable), so that the test lb >= -delta is exact
        long long g = std::gcd(dnum, dden), n = dnum/g, d = dden/g;
        if (dnum <= 0 || dden <= 0 || (d & (d-1)) != 0 || n > (1LL<<52)) { fprintf(stderr,"delta not exact (must be dyadic)\n"); return 2; }
        long long g2 = std::gcd(qbn, qbd), qd2 = qbd/g2;
        if (qbn <= 0 || qbd <= 0 || (qd2 & (qd2-1)) != 0) { fprintf(stderr,"qbig not dyadic\n"); return 2; }
    }
    if (!f) { fprintf(stderr,"cannot open certificate\n"); return 2; }
    int SC, HDEN, HSDEN, NK, NKN, NMU;
    if (fscanf(f,"%d %d %d %d %d %d",&SC,&HDEN,&HSDEN,&NK,&NKN,&NMU)!=6) return 3;
    double sc = ldexp(1.0, SC);
    Spl V; V.h = 1.0/HDEN; V.n = NKN; V.zb = true; V.v.resize(NKN);
    auto rd = [&](long long& x){ if (fscanf(f,"%lld",&x)!=1){ fprintf(stderr,"read error\n"); exit(3);} };
    for(int i=0;i<NKN;i++){ long long x; rd(x); if (x<0){fprintf(stderr,"V<0\n"); return 4;} V.v[i] = (double)x/sc; }
    if (V.v[NKN-1] != 0){ fprintf(stderr,"V last knot nonzero\n"); return 4; }
    vector<Spl> W(NK); vector<double> kap(NK); vector<vector<double>> G(NK);
    for(int k=0;k<NK;k++){
        long long a,b; rd(a); rd(b); kap[k] = (double)a/(double)b;
        if (b<=0 || kap[k]*(double)b != (double)a || (b & (b-1)) != 0){ fprintf(stderr,"kappa not dyadic\n"); return 4; }
        W[k].h = 1.0/HDEN; W[k].n = NKN; W[k].zb = true; W[k].v.resize(NKN);
        G[k].resize(NKN);
        for(int i=0;i<NKN;i++){ long long x; rd(x); if (x<0){fprintf(stderr,"W<0\n"); return 4;} W[k].v[i]=(double)x/sc; }
        if (W[k].v[NKN-1] != 0){ fprintf(stderr,"W last knot nonzero\n"); return 4; }
        for(int i=0;i<NKN;i++){ double r = i*W[k].h; double c = dn(dn(r*r)*r); if(c<0)c=0; double g = dn(c*W[k].v[i]); G[k][i] = g<0?0:g; }
    }
    Spl MU; MU.h = 1.0/HSDEN; MU.n = NMU; MU.zb = false; MU.v.resize(NMU);
    for(int i=0;i<NMU;i++){ long long x; rd(x); MU.v[i]=(double)x/sc; }
    { long long extra; if (fscanf(f,"%lld",&extra)==1){ fprintf(stderr,"trailing data\n"); return 3; } }
    fclose(f);
    if ((NMU-1) != HSDEN){ fprintf(stderr,"mu knots must cover [0,1]\n"); return 3; }
    // keep only kappas with nonzero W
    vector<int> act; for(int k=0;k<NK;k++){ double mx=0; for(double x:W[k].v) mx=max(mx,x); if(mx>0) act.push_back(k);}
    double qbig = (double)qbn/(double)qbd;
    // far field check: mu_min*(qbig^2-1) - 1 >= -delta  (V,K >= 0)
    double mumin = *min_element(MU.v.begin(), MU.v.end());
    double far = dn(dn(mumin*dn(dn(qbig*qbig)-1.0)) - 1.0);
    printf("mu_min %.10f qbig %.6f far-field lower bound %.6e\n", mumin, qbig, far);
    if (!(mumin > 0 && far >= -delta)) { printf("FAR FIELD FAIL\n"); return 1; }
    struct Box{ double q0,q1,s0,s1; int d; };
    vector<Box> st;
    int NQ0 = (int)llround(qbig*64), NS0 = 32;
    for(int i=0;i<NQ0;i++) for(int j=0;j<NS0;j++) st.push_back({i/64.0,(i+1)/64.0,j/32.0,(j+1)/32.0,0});
    long long inspected=0, accepted=0; int maxd=0; double worst=1e300;
    while(!st.empty()){
        Box b = st.back(); st.pop_back(); inspected++;
        double q0=b.q0,q1=b.q1,s0=b.s0,s1=b.s1;
        double tot = spl_min(V,q0,q1); if (tot<0) tot=0;
        double s2lo = dn(s0*s0); if (s2lo<0) s2lo=0; double s2hi = up(s1*s1);
        for(int k: act){
            double kp = kap[k], k2 = kp*kp;   // exact for dyadic kappa
            double t0 = dn(k2+s2lo); if (t0<0) t0=0;
            double alo = dn(sqrt(t0)); if (alo<0) alo=0;
            double ahi = up(sqrt(up(k2+s2hi)));
            double Blo = dn(alo+kp); if (Blo<0) Blo=0; double Bhi = up(ahi+kp);
            double Bplo = dn(alo-kp); if (Bplo<0) Bplo=0; double Bphi = up(ahi-kp);
            double den1 = up(up(up(q1*Bhi)*2.0)*ahi);
            double den2 = up(up(up(q1*Bphi)*2.0)*ahi);
            double t1 = dn(gmin(W[k],G[k],dn(q0+Blo),up(q1+Bhi))/den1);
            double t2 = 0, t3 = 0;
            if (q1 < Blo) t2 = dn(gmin(W[k],G[k],dn(Blo-q1),up(Bhi-q0))/den1);
            if (q0 > Bphi) t3 = dn(gmin(W[k],G[k],dn(q0-Bphi),up(q1-Bplo))/den2);
            tot = dn(dn(tot+t1)+dn(t2+t3));
        }
        double mlo = spl_min(MU,s0,s1), mhi = spl_max(MU,s0,s1);
        double dlo = dn(dn(q0*q0)-s2hi), dhi = up(up(q1*q1)-s2lo);
        double p = min(min(dn(mlo*dlo),dn(mlo*dhi)),min(dn(mhi*dlo),dn(mhi*dhi)));
        double lb = dn(dn(tot+p)-1.0);
        if (std::isnan(lb)) { printf("NaN at box %g %g %g %g\n",q0,q1,s0,s1); return 1; }
        if (lb >= -delta){ accepted++; worst = min(worst, lb); continue; }
        if (b.d >= 48){ printf("FAIL: box [%.17g,%.17g]x[%.17g,%.17g] lb %.6e\n",q0,q1,s0,s1,lb); return 1; }
        maxd = max(maxd, b.d+1);
        if (q1-q0 >= s1-s0){ double m=(q0+q1)/2; st.push_back({q0,m,s0,s1,b.d+1}); st.push_back({m,q1,s0,s1,b.d+1}); }
        else { double m=(s0+s1)/2; st.push_back({q0,q1,s0,m,b.d+1}); st.push_back({q0,q1,m,s1,b.d+1}); }
    }
    printf("VERIFIED delta=%lld/%lld: inspected %lld boxes, accepted leaves %lld, max depth %d, min accepted lb %.6e\n",
           dnum,dden,inspected,accepted,maxd,worst);
    return 0;
}
