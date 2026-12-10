// Independent rigorous verifier (audit), written from scratch.
// Proves R(q,s) = V(q) + sum_k K_k(q,s) + mu(s)(q^2-s^2) - 1 >= -delta on [0,QB] x [0,1] (closed boxes,
// bounds valid on (0,QB] x (0,1]) by longest-edge bisection with outward rounding (nextafter after each op).
// Differences from the authors' scheme (deliberate):
//  * B (kappa<0) and B' (kappa>0) are enclosed through B*B' = s^2 (no cancellation, separate a(s0), a(s1)).
//  * min of g(r) = r^3 W(r) on [r0,r1] is bounded by r0^3 * min_{[r0,r1]} W  (needs only W>=0 and r^3
//    increasing; does NOT use the log-concavity claim).
//  * mu term: mu>=0 is checked, then mu(s)(q^2-s^2) >= (d_lo>=0 ? mu_lo : mu_hi) * d_lo.
//  * initial grid 1/32 x 1/32.
// Usage: audit_verify cert_audit.txt delta_num delta_den qbig_num qbig_den [i_first i_last]
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <algorithm>
using namespace std;
static inline double RD(double x) { return nextafter(x, -INFINITY); }
static inline double RU(double x) { return nextafter(x, INFINITY); }
static const double SCALE = 1073741824.0;  // 2^30
static const double INVH = 32.0;            // knots i/32

struct PL {
    vector<double> v; int n; bool zb;
    double lo_at(double x) const {   // lower bound of the spline at the double x >= 0
        double t = x * INVH, fi = floor(t);
        if (fi >= n - 1) return zb ? 0.0 : v[n - 1];
        int i = (int)fi; double fr = t - fi;   // exact
        double om = RD(1.0 - fr); if (om < 0) om = 0;
        double w0 = v[i], w1 = v[i + 1];      // both >= 0 (checked at load)
        return RD(RD(w0 * om) + RD(w1 * fr));
    }
    double hi_at(double x) const {
        double t = x * INVH, fi = floor(t);
        if (fi >= n - 1) return zb ? 0.0 : v[n - 1];
        int i = (int)fi; double fr = t - fi;
        double om = RU(1.0 - fr);
        double w0 = v[i], w1 = v[i + 1];
        return RU(RU(w0 * om) + RU(w1 * fr));
    }
    double min_on(double x0, double x1) const {
        double m = min(lo_at(x0), lo_at(x1));
        long i0 = (long)floor(x0 * INVH) + 1, i1 = (long)ceil(x1 * INVH) - 1;
        if (i0 < 0) i0 = 0; if (i1 > n - 1) i1 = n - 1;
        for (long i = i0; i <= i1; i++) m = min(m, v[i]);
        return m;
    }
    double max_on(double x0, double x1) const {
        double m = max(hi_at(x0), hi_at(x1));
        long i0 = (long)floor(x0 * INVH) + 1, i1 = (long)ceil(x1 * INVH) - 1;
        if (i0 < 0) i0 = 0; if (i1 > n - 1) i1 = n - 1;
        for (long i = i0; i <= i1; i++) m = max(m, v[i]);
        return m;
    }
};

static PL V, MU; static vector<PL> W; static vector<double> KAP;
static vector<int> ACT;

static inline double gmin(const PL& w, double r0, double r1) {
    if (std::isnan(r0) || std::isnan(r1)) { fprintf(stderr, "NaN argument\n"); exit(9); }
    if (r0 < 0) r0 = 0;
    if (r1 < r0) { fprintf(stderr, "internal: empty interval\n"); exit(9); }
    double wm = w.min_on(r0, r1); if (wm < 0) wm = 0;     // W >= 0 everywhere (checked)
    double c = RD(RD(r0 * r0) * r0); if (c < 0) c = 0;
    return RD(c * wm);
}

static double box_lb(double q0, double q1, double s0, double s1) {
    double lb = V.min_on(q0, q1); if (lb < 0) lb = 0;
    double s0l = RD(s0 * s0), s0h = RU(s0 * s0), s1l = RD(s1 * s1), s1h = RU(s1 * s1);
    if (s0l < 0) s0l = 0; if (s1l < 0) s1l = 0;
    double q2 = 2.0 * q1;  // exact
    for (int k : ACT) {
        double kp = KAP[k], ak = fabs(kp), k2 = kp * kp;  // exact (kappa = j/8)
        double u0 = RD(k2 + s0l), u1 = RD(k2 + s1l);
        if (u0 < 0) u0 = 0; if (u1 < 0) u1 = 0;           // true values are >= 0
        double a0l = RD(sqrt(u0)), a0h = RU(sqrt(RU(k2 + s0h)));
        double a1l = RD(sqrt(u1)), a1h = RU(sqrt(RU(k2 + s1h)));
        if (a0l < 0) a0l = 0; if (a1l < 0) a1l = 0;
        double Bl, Bh, Pl, Ph;   // B in [Bl,Bh], B' in [Pl,Ph] over s in [s0,s1]
        if (kp > 0) {
            Bl = RD(a0l + kp); Bh = RU(a1h + kp);
            Pl = RD(s0l / RU(a0h + kp)); Ph = RU(s1h / RD(a1l + kp));
        } else if (kp < 0) {
            Bl = RD(s0l / RU(a0h + ak)); Bh = RU(s1h / RD(a1l + ak));
            Pl = RD(a0l + ak); Ph = RU(a1h + ak);
        } else {
            Bl = a0l; Bh = a1h; Pl = a0l; Ph = a1h;
        }
        if (Bl < 0) Bl = 0; if (Pl < 0) Pl = 0;
        double d1 = RU(RU(q2 * a1h) * Bh), d2 = RU(RU(q2 * a1h) * Ph);
        if (!(d1 > 0) || !(d2 > 0)) { fprintf(stderr, "nonpositive denominator\n"); exit(9); }
        const PL& w = W[k];
        // each of the three terms is >= 0 exactly (g >= 0, denominators > 0), so clamping at 0 is valid
        double t1 = RD(gmin(w, RD(q0 + Bl), RU(q1 + Bh)) / d1); if (t1 < 0) t1 = 0;
        double t2 = 0, t3 = 0;
        if (q1 < Bl) { t2 = RD(gmin(w, RD(Bl - q1), RU(Bh - q0)) / d1); if (t2 < 0) t2 = 0; }
        if (q0 > Ph) { t3 = RD(gmin(w, RD(q0 - Ph), RU(q1 - Pl)) / d2); if (t3 < 0) t3 = 0; }
        if (std::isnan(t1) || std::isnan(t2) || std::isnan(t3) || std::isinf(t1) || std::isinf(t2) || std::isinf(t3)) { fprintf(stderr, "NaN/inf kernel bound\n"); exit(9); }
        lb = RD(RD(lb + t1) + RD(t2 + t3));
    }
    double ml = MU.min_on(s0, s1), mh = MU.max_on(s0, s1);
    double dl = RD(RD(q0 * q0) - s1h);
    double mt = (dl >= 0) ? RD(ml * dl) : RD(mh * dl);
    double r = RD(RD(lb + mt) - 1.0);
    if (std::isnan(r)) { fprintf(stderr, "NaN\n"); exit(9); }
    return r;
}

int main(int argc, char** argv) {
    if (argc < 6) { fprintf(stderr, "usage\n"); return 2; }
    FILE* f = fopen(argv[1], "r"); if (!f) return 2;
    long long dn = atoll(argv[2]), dd = atoll(argv[3]), qn = atoll(argv[4]), qd = atoll(argv[5]);
    double delta = (double)dn / (double)dd;
    // require delta and qbig exactly representable: check by exact integer back-multiplication
    if ((long long)(delta * dd) != dn || fabs(delta * dd - dn) != 0) { fprintf(stderr, "delta not exact\n"); return 2; }
    double QB = (double)qn / (double)qd;
    if (QB * qd != (double)qn) { fprintf(stderr, "qbig not exact\n"); return 2; }
    int nkn, nk, nmu;
    if (fscanf(f, "%d %d %d", &nkn, &nk, &nmu) != 3) return 3;
    auto rd = [&](long long& x) { if (fscanf(f, "%lld", &x) != 1) { fprintf(stderr, "read error\n"); exit(3); } };
    V.n = nkn; V.zb = true; V.v.resize(nkn);
    for (int i = 0; i < nkn; i++) { long long x; rd(x); V.v[i] = (double)x / SCALE; }
    W.resize(nk); KAP.resize(nk);
    for (int k = 0; k < nk; k++) {
        long long j; rd(j); KAP[k] = (double)j / 8.0;
        W[k].n = nkn; W[k].zb = true; W[k].v.resize(nkn);
        for (int i = 0; i < nkn; i++) { long long x; rd(x); W[k].v[i] = (double)x / SCALE; }
    }
    MU.n = nmu; MU.zb = false; MU.v.resize(nmu);
    for (int i = 0; i < nmu; i++) { long long x; rd(x); MU.v[i] = (double)x / SCALE; }
    { long long extra; if (fscanf(f, "%lld", &extra) == 1) { fprintf(stderr, "trailing data\n"); return 3; } }
    fclose(f);
    if (nmu != 33) { fprintf(stderr, "mu must have 33 knots on [0,1]\n"); return 3; }
    // hypotheses used by the bounds
    for (double x : V.v) if (x < 0) { fprintf(stderr, "V<0\n"); return 4; }
    if (V.v[nkn - 1] != 0) { fprintf(stderr, "V last knot nonzero\n"); return 4; }
    for (int k = 0; k < nk; k++) {
        bool nz = false;
        for (double x : W[k].v) { if (x < 0) { fprintf(stderr, "W<0\n"); return 4; } if (x > 0) nz = true; }
        if (W[k].v[nkn - 1] != 0) { fprintf(stderr, "W last knot nonzero\n"); return 4; }
        if (nz) ACT.push_back(k);
    }
    double mumin = *min_element(MU.v.begin(), MU.v.end());
    if (!(mumin > 0)) { fprintf(stderr, "mu not positive\n"); return 4; }
    // far field: q >= QB, s <= 1 : R >= mumin*(QB^2-1) - 1
    double far = RD(RD(mumin * RD(RD(QB * QB) - 1.0)) - 1.0);
    printf("active kappas %zu, mu_min %.12f, far-field lower bound %.9e (need >= %.9e)\n", ACT.size(), mumin, far, -delta);
    if (!(QB >= 1.0 && far >= -delta)) { printf("FAR FIELD FAIL\n"); return 1; }
    if (argc == 7 && argv[6][0] == 'p') {   // probe mode: boxes from stdin -> lower bounds
        double a, b, c, d;
        while (scanf("%lf %lf %lf %lf", &a, &b, &c, &d) == 4) printf("%.17g\n", box_lb(a, b, c, d));
        return 0;
    }
    long NQ = lround(QB * 32.0);
    if (NQ / 32.0 != QB) { fprintf(stderr, "qbig must be a multiple of 1/32\n"); return 2; }
    long i_first = 0, i_last = NQ - 1;
    if (argc >= 8) { i_first = atol(argv[6]); i_last = atol(argv[7]); }
    struct Bx { double q0, q1, s0, s1; int d; };
    vector<Bx> st;
    for (long i = i_last; i >= i_first; i--) for (int j = 31; j >= 0; j--) st.push_back({i / 32.0, (i + 1) / 32.0, j / 32.0, (j + 1) / 32.0, 0});
    long long nins = 0, nacc = 0; int maxd = 0; double worst = 1e300; double wq = 0, ws = 0;
    vector<long long> hist(80, 0);
    while (!st.empty()) {
        Bx b = st.back(); st.pop_back(); nins++;
        double lb = box_lb(b.q0, b.q1, b.s0, b.s1);
        if (lb >= -delta) {
            nacc++; hist[b.d]++;
            if (lb < worst) { worst = lb; wq = 0.5 * (b.q0 + b.q1); ws = 0.5 * (b.s0 + b.s1); }
            continue;
        }
        if (b.d >= 70) { printf("FAIL box [%.17g,%.17g]x[%.17g,%.17g] lb=%.6e\n", b.q0, b.q1, b.s0, b.s1, lb); return 1; }
        maxd = max(maxd, b.d + 1);
        if (b.s1 - b.s0 > b.q1 - b.q0) {
            double m = 0.5 * (b.s0 + b.s1);
            st.push_back({b.q0, b.q1, m, b.s1, b.d + 1}); st.push_back({b.q0, b.q1, b.s0, m, b.d + 1});
        } else {
            double m = 0.5 * (b.q0 + b.q1);
            st.push_back({m, b.q1, b.s0, b.s1, b.d + 1}); st.push_back({b.q0, m, b.s0, b.s1, b.d + 1});
        }
    }
    printf("VERIFIED delta=%lld/%lld on q-columns [%ld,%ld]/32: boxes %lld, leaves %lld, max depth %d, min leaf lb %.6e near (%.6f,%.6f)\n",
           dn, dd, i_first, i_last, nins, nacc, maxd, worst, wq, ws);
    printf("depth histogram:"); for (int d = 0; d <= maxd; d++) if (hist[d]) printf(" %d:%lld", d, hist[d]); printf("\n");
    return 0;
}
