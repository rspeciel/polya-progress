// Continuum verifier for a Doppler dual with an additional gradient cap.
// New implementation for the 12 October 2026 investigation.  The interval
// argument follows the independently audited October 2 Doppler verifier:
// stable B*B'=s^2 enclosures and r0^3*min(W) bounds, without log-concavity.
// The new term is (q^2/s^2)G(q), justified by gradient Bessel occupancy.
//
// Proves, for the supplied finite splines,
// V(q)+(q^2/s^2)G(q)+sum K_{kappa,W}(q,s)+mu(s)(q^2-s^2)-1 >= -delta
// throughout q>0, 0<s<=1.  A run with column arguments proves only those
// columns and the common far field.  Column unions must cover 0..NQ-1.
//
// Format: nkn nk nmu; V[nkn]; G[nkn];
//         for each k: kappa_num kappa_den W_k[nkn]; mu[nmu].
// All spline numerators use denominator 2^30 and knots i/32.  V,G,W
// vanish after the last knot; mu has exactly 33 knots on [0,1].
// Usage: verify_gradient input delta_num delta_den qbig_num qbig_den
//                       [i_first i_last]
// Compile without fast math or contraction, e.g.
// c++ -std=c++17 -O2 -fno-fast-math -ffp-contract=off -frounding-math ...
// IEEE binary64, rounding to nearest, and correctly rounded sqrt are assumed.
// nextafter rounds each arithmetic enclosure outward after every operation.
// The input restrictions below ensure every deliberately exact operation
// (kappa square, power-of-two rescaling, spline fractional part, midpoint)
// is indeed exact.  Reaching the depth cap returns UNRESOLVED, not refutation.

#include <algorithm>
#include <cerrno>
#include <cfenv>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <numeric>
#include <vector>

#ifdef __FAST_MATH__
#error "This proof checker must not be compiled with fast math."
#endif

using std::vector;
static_assert(std::numeric_limits<double>::is_iec559,
              "IEEE floating-point arithmetic is required.");
static_assert(std::numeric_limits<double>::digits == 53,
              "IEEE binary64 precision is required.");

static constexpr double SCALE = 1073741824.0; // 2^30
static constexpr long long EXACT_LIMIT = 1LL << 52;
static constexpr int MAX_DEPTH = 70;
static inline double RD(double x) { return std::nextafter(x, -INFINITY); }
static inline double RU(double x) { return std::nextafter(x, INFINITY); }

[[noreturn]] static void invalid(const char* message) {
    std::fprintf(stderr, "INVALID INPUT OR ARITHMETIC: %s\n", message);
    std::exit(2);
}

static long long integer_argument(const char* text) {
    errno = 0;
    char* end = nullptr;
    long long result = std::strtoll(text, &end, 10);
    if (errno || !end || end == text || *end != '\0')
        invalid("command-line argument is not a representable integer");
    if (result <= -EXACT_LIMIT || result >= EXACT_LIMIT)
        invalid("command-line integers must have absolute value below 2^52");
    return result;
}

static bool power_of_two(long long n) {
    return n > 0 && (n & (n - 1)) == 0;
}

static double positive_dyadic(long long numerator, long long denominator) {
    if (numerator <= 0 || denominator <= 0)
        invalid("positive rational argument required");
    const long long common = std::gcd(numerator, denominator);
    const long long n = numerator / common;
    const long long d = denominator / common;
    if (!power_of_two(d)) invalid("argument must be an exact dyadic rational");
    // Both conversions and division by a power of two are exact, given the
    // strict 2^52 input bound.  No rounded back-multiplication test is used.
    return static_cast<double>(n) / static_cast<double>(d);
}

struct Spline {
    vector<double> values;
    bool zero_after_last = true;
    bool nonzero = false;

    double lower_at(double x) const {
        if (!(x >= 0) || !std::isfinite(x)) invalid("invalid spline argument");
        const double t = x * 32.0; // exact power-of-two scaling
        const double fi = std::floor(t);
        if (fi >= static_cast<double>(values.size() - 1))
            return zero_after_last ? 0.0 : values.back();
        const size_t i = static_cast<size_t>(fi);
        const double fraction = t - fi; // exact by Sterbenz (or fi=0)
        double remaining = RD(1.0 - fraction);
        if (remaining < 0) remaining = 0;
        return RD(RD(values[i] * remaining) + RD(values[i + 1] * fraction));
    }

    double upper_at(double x) const {
        if (!(x >= 0) || !std::isfinite(x)) invalid("invalid spline argument");
        const double t = x * 32.0;
        const double fi = std::floor(t);
        if (fi >= static_cast<double>(values.size() - 1))
            return zero_after_last ? 0.0 : values.back();
        const size_t i = static_cast<size_t>(fi);
        const double fraction = t - fi;
        const double remaining = RU(1.0 - fraction);
        return RU(RU(values[i] * remaining) + RU(values[i + 1] * fraction));
    }

    double minimum(double x0, double x1) const {
        if (!(x0 >= 0 && x1 >= x0)) invalid("invalid spline interval");
        double answer = std::min(lower_at(x0), lower_at(x1));
        const long first = std::max(0L, static_cast<long>(std::floor(x0 * 32.0)) + 1);
        const long last = std::min(static_cast<long>(values.size()) - 1,
                                  static_cast<long>(std::ceil(x1 * 32.0)) - 1);
        for (long i = first; i <= last; ++i)
            answer = std::min(answer, values[static_cast<size_t>(i)]);
        return answer;
    }

    double maximum(double x0, double x1) const {
        if (!(x0 >= 0 && x1 >= x0)) invalid("invalid spline interval");
        double answer = std::max(upper_at(x0), upper_at(x1));
        const long first = std::max(0L, static_cast<long>(std::floor(x0 * 32.0)) + 1);
        const long last = std::min(static_cast<long>(values.size()) - 1,
                                  static_cast<long>(std::ceil(x1 * 32.0)) - 1);
        for (long i = first; i <= last; ++i)
            answer = std::max(answer, values[static_cast<size_t>(i)]);
        return answer;
    }
};

static Spline V, G, MU;
static vector<Spline> W;
static vector<double> KAPPA;
static vector<int> ACTIVE;

static double g_minimum(const Spline& spline, double r0, double r1) {
    if (!std::isfinite(r0) || !std::isfinite(r1)) invalid("nonfinite g interval");
    r0 = std::max(0.0, r0);
    if (r1 < r0) invalid("empty g interval");
    double wmin = spline.minimum(r0, r1);
    wmin = std::max(0.0, wmin); // nonnegativity is an input invariant
    double cube = RD(RD(r0 * r0) * r0);
    cube = std::max(0.0, cube);
    return RD(cube * wmin);
}

static double nonnegative_quotient_lower(double numerator, double denominator) {
    if (!(denominator > 0) || !std::isfinite(denominator))
        invalid("invalid positive denominator upper bound");
    double lower = RD(numerator / denominator);
    if (!std::isfinite(lower)) invalid("nonfinite kernel lower bound");
    return std::max(0.0, lower);
}

static double box_lower(double q0, double q1, double s0, double s1) {
    if (!(0 <= q0 && q0 < q1 && 0 <= s0 && s0 < s1 && s1 <= 1))
        invalid("invalid parameter box");
    double lower = std::max(0.0, V.minimum(q0, q1));
    double s0lo = std::max(0.0, RD(s0 * s0));
    const double s0hi = RU(s0 * s0);
    double s1lo = std::max(0.0, RD(s1 * s1));
    const double s1hi = RU(s1 * s1);

    // For q in [q0,q1], s in (0,1] intersect [s0,s1],
    // (q^2/s^2)G(q) >= q0^2*min(G)/s1^2.  This remains valid when
    // the box touches either coordinate axis; no positive cutoff is used.
    if (G.nonzero) {
        const double q0sqlo = std::max(0.0, RD(q0 * q0));
        const double gmin = std::max(0.0, G.minimum(q0, q1));
        const double numerator = std::max(0.0, RD(q0sqlo * gmin));
        lower = RD(lower + nonnegative_quotient_lower(numerator, s1hi));
    }

    const double two_q1 = 2.0 * q1; // exact power-of-two scaling
    for (int index : ACTIVE) {
        const double kappa = KAPPA[static_cast<size_t>(index)];
        const double ak = std::fabs(kappa);
        const double k2 = kappa * kappa; // exact under the checked input limits
        const double t0 = std::max(0.0, RD(k2 + s0lo));
        const double t1 = std::max(0.0, RD(k2 + s1lo));
        const double a0lo = std::max(0.0, RD(std::sqrt(t0)));
        const double a0hi = RU(std::sqrt(RU(k2 + s0hi)));
        const double a1lo = std::max(0.0, RD(std::sqrt(t1)));
        const double a1hi = RU(std::sqrt(RU(k2 + s1hi)));
        double blo, bhi, plo, phi;
        if (kappa > 0) {
            blo = RD(a0lo + kappa);
            bhi = RU(a1hi + kappa);
            plo = RD(s0lo / RU(a0hi + kappa));
            phi = RU(s1hi / RD(a1lo + kappa));
        } else if (kappa < 0) {
            blo = RD(s0lo / RU(a0hi + ak));
            bhi = RU(s1hi / RD(a1lo + ak));
            plo = RD(a0lo + ak);
            phi = RU(a1hi + ak);
        } else {
            blo = plo = a0lo;
            bhi = phi = a1hi;
        }
        blo = std::max(0.0, blo);
        plo = std::max(0.0, plo);
        const double denominator1 = RU(RU(two_q1 * a1hi) * bhi);
        const double denominator2 = RU(RU(two_q1 * a1hi) * phi);
        const Spline& weight = W[static_cast<size_t>(index)];
        const double term1 = nonnegative_quotient_lower(
            g_minimum(weight, RD(q0 + blo), RU(q1 + bhi)), denominator1);
        double term2 = 0.0, term3 = 0.0;
        // Dropping an indicator term is safe because every kernel term is
        // nonnegative.  Retain it only when its indicator holds everywhere.
        if (q1 < blo)
            term2 = nonnegative_quotient_lower(
                g_minimum(weight, RD(blo - q1), RU(bhi - q0)), denominator1);
        if (q0 > phi)
            term3 = nonnegative_quotient_lower(
                g_minimum(weight, RD(q0 - phi), RU(q1 - plo)), denominator2);
        lower = RD(RD(lower + term1) + RD(term2 + term3));
    }
    const double mu_lo = MU.minimum(s0, s1);
    const double mu_hi = MU.maximum(s0, s1);
    const double difference_lo = RD(RD(q0 * q0) - s1hi);
    // mu>=0, so its product with the difference is bounded using the lower
    // difference endpoint and the appropriate endpoint of the mu interval.
    const double multiplier_lower = RD((difference_lo >= 0 ? mu_lo : mu_hi)
                                       * difference_lo);
    const double residual_lower = RD(RD(lower + multiplier_lower) - 1.0);
    if (!std::isfinite(residual_lower)) invalid("nonfinite residual lower bound");
    return residual_lower;
}

int main(int argc, char** argv) {
    if (argc != 6 && argc != 8) {
        std::fprintf(stderr, "usage: verify_gradient input delta_num delta_den "
                             "qbig_num qbig_den [i_first i_last]\n");
        return 2;
    }
    if (std::fegetround() != FE_TONEAREST)
        invalid("rounding mode must be FE_TONEAREST");
    const long long delta_num = integer_argument(argv[2]);
    const long long delta_den = integer_argument(argv[3]);
    const long long qbig_num = integer_argument(argv[4]);
    const long long qbig_den = integer_argument(argv[5]);
    const double delta = positive_dyadic(delta_num, delta_den);
    const double qbig = positive_dyadic(qbig_num, qbig_den);
    if (!(0 < delta && delta < 1)) invalid("delta must lie strictly between zero and one");
    if (!(1 <= qbig && qbig <= 64)) invalid("qbig must lie in [1,64]");
    const double column_count = qbig * 32.0;
    if (std::floor(column_count) != column_count)
        invalid("qbig must be a multiple of 1/32");
    const long nq = static_cast<long>(column_count);
    long first_column = 0, last_column = nq - 1;
    if (argc == 8) {
        first_column = static_cast<long>(integer_argument(argv[6]));
        last_column = static_cast<long>(integer_argument(argv[7]));
    }
    if (!(0 <= first_column && first_column <= last_column && last_column < nq))
        invalid("column range must be nonempty and contained in 0..NQ-1");

    FILE* file = std::fopen(argv[1], "r");
    if (!file) invalid("cannot open input file");
    int nkn, nk, nmu;
    if (std::fscanf(file, "%d %d %d", &nkn, &nk, &nmu) != 3)
        invalid("missing input dimensions");
    if (!(2 <= nkn && nkn <= 16385 && 0 <= nk && nk <= 4096 && nmu == 33))
        invalid("invalid input dimensions (mu must have exactly 33 knots)");
    auto read_integer = [&]() {
        long long value;
        if (std::fscanf(file, "%lld", &value) != 1) invalid("missing integer data");
        if (value <= -EXACT_LIMIT || value >= EXACT_LIMIT)
            invalid("input integers must have absolute value below 2^52");
        return value;
    };
    auto read_spline = [&](Spline& spline, int size, bool zero_after_last) {
        spline.zero_after_last = zero_after_last;
        spline.values.resize(static_cast<size_t>(size));
        for (int i = 0; i < size; ++i) {
            const long long value = read_integer();
            if (value < 0) invalid("all spline knot numerators must be nonnegative");
            spline.values[static_cast<size_t>(i)] = static_cast<double>(value) / SCALE;
            if (value > 0) spline.nonzero = true;
        }
        if (zero_after_last && spline.values.back() != 0)
            invalid("compact spline last knot must be zero");
    };
    read_spline(V, nkn, true);
    read_spline(G, nkn, true);
    W.resize(static_cast<size_t>(nk));
    KAPPA.resize(static_cast<size_t>(nk));
    for (int k = 0; k < nk; ++k) {
        const long long numerator = read_integer();
        const long long denominator = read_integer();
        if (!power_of_two(denominator) || denominator > 256)
            invalid("kappa denominator must be a power of two at most 256");
        if (numerator < -16*denominator || numerator > 16*denominator)
            invalid("absolute kappa must be at most 16");
        // |numerator|<=4096; its square has <=25 bits, and division is dyadic.
        // Therefore kappa and kappa*kappa are exactly representable binary64.
        KAPPA[static_cast<size_t>(k)] = static_cast<double>(numerator)
                                      / static_cast<double>(denominator);
        read_spline(W[static_cast<size_t>(k)], nkn, true);
        if (W[static_cast<size_t>(k)].nonzero) ACTIVE.push_back(k);
    }
    read_spline(MU, nmu, false);
    char trailing;
    if (std::fscanf(file, " %c", &trailing) == 1) invalid("trailing input data");
    std::fclose(file);
    const double mu_min = *std::min_element(MU.values.begin(), MU.values.end());
    if (!(mu_min > 0)) invalid("mu must be strictly positive for the far-field proof");
    const double far_lower = RD(RD(mu_min * RD(RD(qbig*qbig) - 1.0)) - 1.0);
    std::printf("format=gradient-v1 knots=%d kappas=%d active=%zu G_nonzero=%d "
                "mu_min=%.17g\n", nkn, nk, ACTIVE.size(), G.nonzero, mu_min);
    std::printf("delta=%lld/%lld qbig=%lld/%lld total_columns=%ld "
                "requested_columns=[%ld,%ld] far_lower=%.17g\n",
                delta_num, delta_den, qbig_num, qbig_den, nq,
                first_column, last_column, far_lower);
    std::fflush(stdout);
    if (!(far_lower >= -delta)) {
        std::printf("UNRESOLVED: elementary far-field lower bound insufficient; "
                    "this does not refute the proposed certificate.\n");
        return 1;
    }

    struct Box { double q0, q1, s0, s1; int depth; };
    vector<Box> stack;
    for (long i = last_column; i >= first_column; --i)
        for (int j = 31; j >= 0; --j)
            stack.push_back({i/32.0, (i+1)/32.0, j/32.0, (j+1)/32.0, 0});
    long long inspected = 0, accepted = 0;
    int maximum_depth = 0;
    double worst = INFINITY;
    vector<long long> histogram(MAX_DEPTH + 1, 0);
    while (!stack.empty()) {
        const Box box = stack.back();
        stack.pop_back();
        ++inspected;
        const double lower = box_lower(box.q0, box.q1, box.s0, box.s1);
        if (inspected % 1000000 == 0) {
            std::fprintf(stderr,
                         "progress boxes=%lld leaves=%lld pending=%zu depth=%d "
                         "q=[%.9g,%.9g] s=[%.9g,%.9g]\n",
                         inspected, accepted, stack.size(), box.depth,
                         box.q0, box.q1, box.s0, box.s1);
            std::fflush(stderr);
        }
        if (lower >= -delta) {
            ++accepted;
            ++histogram[static_cast<size_t>(box.depth)];
            worst = std::min(worst, lower);
            continue;
        }
        if (box.depth >= MAX_DEPTH) {
            std::printf("UNRESOLVED: depth cap reached on [%.17g,%.17g]x"
                        "[%.17g,%.17g], lower=%.17g, inspected=%lld, accepted=%lld; "
                        "an insufficient interval lower bound is not refutation.\n",
                        box.q0, box.q1, box.s0, box.s1, lower, inspected, accepted);
            std::printf("unresolved_box_center q=%.17g s=%.17g\n",
                        0.5*(box.q0+box.q1), 0.5*(box.s0+box.s1));
            return 1;
        }
        maximum_depth = std::max(maximum_depth, box.depth + 1);
        // Initial boxes are dyadic squares of side 1/32.  Longest-edge
        // bisection through depth 70 adds at most 35 bits per coordinate.
        // With q<=64, every endpoint and midpoint has fewer than 53 bits.
        if (box.s1 - box.s0 > box.q1 - box.q0) {
            const double middle = 0.5*(box.s0 + box.s1);
            if (!(box.s0 < middle && middle < box.s1)) invalid("midpoint stagnation");
            stack.push_back({box.q0, box.q1, middle, box.s1, box.depth + 1});
            stack.push_back({box.q0, box.q1, box.s0, middle, box.depth + 1});
        } else {
            const double middle = 0.5*(box.q0 + box.q1);
            if (!(box.q0 < middle && middle < box.q1)) invalid("midpoint stagnation");
            stack.push_back({middle, box.q1, box.s0, box.s1, box.depth + 1});
            stack.push_back({box.q0, middle, box.s0, box.s1, box.depth + 1});
        }
    }
    const long long initial_boxes = (last_column - first_column + 1)*32;
    if (inspected != 2*accepted - initial_boxes)
        invalid("binary-tree coverage accounting failed");
    std::printf("VERIFIED delta=%lld/%lld q_columns=[%ld,%ld]/32 "
                "s_range=(0,1] boxes=%lld leaves=%lld max_depth=%d "
                "min_leaf_lower=%.17g full_compact_coverage=%d\n",
                delta_num, delta_den, first_column, last_column,
                inspected, accepted, maximum_depth, worst,
                first_column == 0 && last_column == nq - 1);
    std::printf("depth_histogram:");
    for (int depth = 0; depth <= maximum_depth; ++depth)
        if (histogram[static_cast<size_t>(depth)])
            std::printf(" %d:%lld", depth, histogram[static_cast<size_t>(depth)]);
    std::printf("\n");
    return 0;
}
