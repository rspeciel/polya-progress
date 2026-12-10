// Sharp matrix area of two opposite pairs, paired omitted weights.
// Build with a C++17 compiler and run without arguments.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>

using Int = std::int64_t;
constexpr Int scale = 1 << 20;
constexpr int angles = 256;
constexpr int shells = 128;

struct Range {
    Int lo, hi;
};
struct Counts {
    Int visited = 0, leaves = 0, largest = 0;
};
Range value(Int n) { return {n * scale, n * scale}; }
Range add(Range a, Range b) { return {a.lo + b.lo, a.hi + b.hi}; }
Range neg(Range a) { return {-a.hi, -a.lo}; }
Range sub(Range a, Range b) { return add(a, neg(b)); }
Range twice(Range a) { return add(a, a); }
Int round_down(Int a) { return a / scale - (a < 0 && a % scale != 0); }
Int round_up(Int a) { return -round_down(-a); }

Range mul(Range a, Range b) {
    const auto bounds = std::minmax({a.lo * b.lo, a.lo * b.hi,
                                     a.hi * b.lo, a.hi * b.hi});
    return {round_down(bounds.first), round_up(bounds.second)};
}
Range positive_div(Range a, Range b) {
    if (a.lo < 0 || b.lo <= 0) std::abort();
    return {a.lo * scale / b.hi, (a.hi * scale + b.lo - 1) / b.lo};
}
Range square(Range a) {
    Int x = a.lo * a.lo, y = a.hi * a.hi;
    Int low = (a.lo <= 0 && a.hi >= 0) ? 0 : round_down(std::min(x, y));
    return {low, round_up(std::max(x, y))};
}
Range absolute(Range a) {
    if (a.lo >= 0) return a;
    if (a.hi <= 0) return neg(a);
    return {0, std::max(-a.lo, a.hi)};
}
Int integer_root(Int n) {
    if (n < 0) std::abort();
    Int k = static_cast<Int>(std::sqrt(static_cast<double>(n)));
    while (k * k > n) --k;
    while ((k + 1) * (k + 1) <= n) ++k;
    return k;
}
Range root(Range a) {
    Int low = integer_root(a.lo * scale), high = integer_root(a.hi * scale);
    return {low, high + (high * high < a.hi * scale)};
}
Range nonnegative_half(Range a) {
    if (a.lo < 0) std::abort();
    return {a.lo / 2, (a.hi + 1) / 2};
}

std::array<Range, angles + 1> cosine;
Range cos_at(int j) {
    if (j == 0) return value(1);
    if (j == angles) return value(-1);
    if (j > angles / 2) return neg(cos_at(angles - j));
    if (j == angles / 2) return value(0);
    auto& cached = cosine[j];
    if (!cached.hi) cached = root(nonnegative_half(add(value(1), cos_at(2 * j))));
    return cached;
}

// Check the second geometric cut throughout a parameter box.
bool inner_cut(Range A, Range outer_center, Range w) {
    Range distance = sub(outer_center, add(value(1), root(A)));
    const Range max_A_one = {std::max(scale, A.lo), std::max(scale, A.hi)};
    return distance.lo > scale &&
           sub(square(distance), value(1)).lo >= mul(mul(value(4), w), max_A_one).hi;
}

struct RadialBox {
    Range A, B, c;
};
struct RadialPencil {
    Range A, B, c, w, C, offset_A, offset_B, radius_A, radius_B;
    explicit RadialPencil(RadialBox p)
        : A(p.A), B(p.B), c(p.c), w(sub(value(1), c)), C(add(mul(w,A),mul(c,B))),
          offset_A(mul(A,sub(A,value(2)))), offset_B(mul(B,sub(B,value(2)))),
          radius_A(root(A)), radius_B(root(B)) {}

    bool outer_cut() const {
        Range gap = sub(sub(radius_B, radius_A), value(1));
        return gap.lo > 0 && mul(square(gap), w).lo >= 2 * scale;
    }

    // Number of angular bins that could have negative Schur complement.
    int possible_bins(Range x) const {
        Range x1 = sub(x, value(1)), d1 = add(x1, A), d2 = add(x1, B);
        if (d1.lo <= 0 && d1.hi >= 0) return angles;
        Range base = square(x1);
        Range T = add(mul(mul(w,add(base,offset_A)),d2),
                      mul(mul(c,add(base,offset_B)),d1));
        if (d1.hi < 0) T = neg(T);
        Range u = mul(mul(w, A), d2), v = mul(mul(c, B), absolute(d1));
        Int amplitude = T.lo >= 0 ? mul(twice(x),add(u,v)).hi
                                  : mul(twice(x),absolute(sub(u,v))).lo;
        if (amplitude == 0) return T.lo < 0 ? angles : 0;
        Int threshold = T.lo * scale;
        if (threshold >= amplitude * scale) return 0;
        if (threshold < -amplitude * scale) return angles;
        int lo = 0, hi = angles;
        while (lo < hi) {
            int mid = (lo + hi) / 2;
            if (cosine[mid].hi * amplitude > threshold) lo = mid + 1;
            else hi = mid;
        }
        return lo;
    }
};

Range radial_band(Range radius) {
    return square({std::max<Int>(0, radius.lo - scale), radius.hi + scale});
}
bool disjoint_interiors(Range a, Range b) {
    return a.hi <= b.lo || a.lo >= b.hi;
}
bool radial_bound(RadialBox p, int bins, Counts& counts) {
    RadialPencil pencil(p);
    if (p.B.hi < p.A.lo || pencil.C.hi <= scale || pencil.outer_cut()) return true;
    if (add(p.A, mul(pencil.w, p.B)).hi <= scale / 16) return true;
    if (inner_cut(p.A, root(mul(p.c,p.B)), pencil.w)) return true;

    Int xmax = square(add(value(1), pencil.radius_B)).hi;
    Range inner = radial_band(pencil.radius_A), outer = radial_band(pencil.radius_B);
    Int sum = std::max<Int>(0, scale - p.A.lo) * angles;
    for (int j = 0; j < bins; ++j) {
        Range x = {xmax * j / bins, xmax * (j + 1) / bins};
        if (disjoint_interiors(x, inner) && disjoint_interiors(x, outer)) continue;
        sum += (x.hi - x.lo) * pencil.possible_bins(x);
        if (sum > 3 * scale * angles) return false;
    }
    counts.largest = std::max(counts.largest, sum);
    return true;
}
int radial_resolution(int depth) {
    if (depth < 5) return 128;
    if (depth < 12) return 256;
    if (depth < 20) return 512;
    if (depth < 26) return 1024;
    if (depth < 32) return 2048;
    return 8192;
}
void bisect(Range& left, Range& right) {
    Int mid = (left.lo + left.hi) / 2;
    if (mid == left.lo || mid == left.hi) std::abort();
    left.hi = mid;
    right.lo = mid;
}
void verify_radial(RadialBox p, Counts& counts, int depth = 0) {
    ++counts.visited;
    if (radial_bound(p, radial_resolution(depth), counts)) {
        ++counts.leaves;
        return;
    }
    if (depth > 41) std::abort();
    auto q = p;
    const std::array<Int,3> widths = {p.A.hi - p.A.lo, (p.B.hi-p.B.lo)/3,
                                      5*(p.c.hi-p.c.lo)};
    const int axis = static_cast<int>(std::max_element(widths.begin(),widths.end())-
                                      widths.begin());
    if (axis == 0) bisect(p.A,q.A);
    if (axis == 1) bisect(p.B,q.B);
    if (axis == 2) bisect(p.c,q.c);
    verify_radial(p,counts,depth+1);
    verify_radial(q,counts,depth+1);
}

struct Arc { int lo, hi; };
// Outer interval of bin labels admitting a+b cos(theta)>=0.
// With b>=0, feasibility is an initial interval of the bin labels.
Arc positive_arc(Range a, Range b) {
    if (b.lo < 0 && b.hi > 0) {
        if (a.hi + std::max(-b.lo, b.hi) < 0) return {0,0};
        return {0,angles};
    }
    bool reflect = b.lo < 0;
    if (reflect) b = neg(b);
    int lo = 0, hi = angles;
    while (lo < hi) {
        int mid = (lo + hi) / 2;
        Int y = cosine[mid].hi;
        Int product = (y < 0 ? b.lo : b.hi) * y;
        if (a.hi * scale + product >= 0) lo = mid + 1;
        else hi = mid;
    }
    return reflect ? Arc{angles-lo,angles} : Arc{0,lo};
}
struct CornerBox {
    Range d, s, B;
};
bool corner_bound(CornerBox p, Counts& counts) {
    Range d=p.d, s=p.s, B=p.B, one=value(1), rest=sub(one,s);
    Range A=mul(s,d), A_over_B=positive_div(A,B), wB=mul(rest,d);
    Range v=nonnegative_half(mul(wB,add(one,A_over_B)));
    Range b2=sub(B,wB), b=root(b2);
    Range coeff=positive_div(mul(value(8),mul(s,rest)),B);
    Range outer_h4=square(mul(rest,sub(one,A_over_B)));
    Int sum=0;
    // Type 0 = center to outer, 1 = outer to center, 2 = outer to outer.
    for (int type=0; type<3; ++type) {
        Range vi=type==0?A:v, vj=type==1?A:v;
        Range length=type==2?twice(b):b, length2=type==2?mul(value(4),b2):b2;
        Range g=add(length2,sub(vj,vi));
        for (int j=0; j<shells; ++j) {
            Range t={4*scale*j/shells,4*scale*(j+1)/shells}, dt=mul(d,t);
            Range r2=add(sub(one,vi),dt), r=root(r2), slope=twice(mul(length,r));
            Range h0=outer_h4, h1=value(0);
            if (type==0) h0=mul(coeff,r2);
            if (type==1) {
                h0=mul(coeff,add(b2,r2));
                h1=mul(coeff,slope);
            }
            Arc first=positive_arc(g,slope), second={0,angles};
            if (j>0) {
                Range factor=positive_div(d,t);
                second=positive_arc(sub(mul(factor,h0),add(g,dt)),
                                    sub(mul(factor,h1),slope));
            }
            sum += std::max(0,std::min(first.hi,second.hi)-std::max(first.lo,second.lo));
            if (8*sum > shells*angles) return false;
        }
    }
    counts.largest=std::max(counts.largest,8*sum*(scale/(shells*angles)));
    return true;
}
void verify_corner(CornerBox p, Counts& counts, int depth = 0) {
    ++counts.visited;
    if (corner_bound(p, counts)) {
        ++counts.leaves;
        return;
    }
    if (depth > 35) std::abort();
    auto q=p;
    const std::array<Int,3> widths={8*(p.d.hi-p.d.lo),p.s.hi-p.s.lo,
                                    (p.B.hi-p.B.lo)/3};
    const int axis=static_cast<int>(std::max_element(widths.begin(),widths.end())-
                                    widths.begin());
    if (axis==0) bisect(p.d,q.d);
    if (axis==1) bisect(p.s,q.s);
    if (axis==2) bisect(p.B,q.B);
    verify_corner(p,counts,depth+1);
    verify_corner(q,counts,depth+1);
}
void print_result(const char* name, Counts counts, Int denominator) {
    std::printf("%s: boxes=%lld leaves=%lld upper=%lld/%lld\n",name,
                static_cast<long long>(counts.visited),static_cast<long long>(counts.leaves),
                static_cast<long long>(counts.largest),static_cast<long long>(denominator));
}
int main() {
    for (int j=0; j<=angles; ++j) cosine[j]=cos_at(j);
    Counts radial, corner;
    verify_radial({{0,2*scale},{scale,36*scale},{0,scale}},radial);
    print_result("radial",radial,scale*angles);
    verify_corner({{0,scale/16},{0,scale},{scale,36*scale}},corner);
    print_result("corner",corner,scale);
}
