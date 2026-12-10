// Exact enclosure of lost free states, for e=E/(4*pi^2) and h=obstacle area.
// Compile with a C++17 compiler. No floating-point arithmetic enters the test.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

using Integer = std::int64_t;
using Wide = __int128_t;
constexpr Integer energy_scale = 10000;
constexpr Integer coefficient_scale = 1000000;
constexpr int area_scale = 600;
constexpr int first_area = 30;
constexpr int last_area = 200;
constexpr int cutoff = 5;

Integer ceil_ratio(Integer numerator, Integer denominator) {
    if (!denominator) throw std::logic_error("zero denominator");
    const Integer result = numerator / denominator;
    return result + (numerator % denominator && ((numerator > 0) == (denominator > 0)));
}

struct Interval { Integer low, high; };
Interval square_interval(Integer low, Integer high) {
    const Integer left = low * low, right = high * high;
    return {(low <= 0 && high >= 0) ? 0 : std::min(left, right), std::max(left, right)};
}

struct Pair {
    int x, y;
    Integer plus, minus;
    bool plus_valid, minus_valid;
};

// Exactly one representative of every pair {n,-n} with 0 < |n| < 5.
const std::vector<std::pair<int,int>> lattice = [] {
    std::vector<std::pair<int,int>> result;
    for (int x=0; x<cutoff; ++x)
        for (int y=1-cutoff; y<cutoff; ++y)
            if ((x || y>0) && x*x+y*y<cutoff*cutoff) result.emplace_back(x,y);
    return result;
}();

// eta in units of 1/4, with signs then chosen according to the marked wave.
constexpr std::array<std::pair<int,int>,13> slopes = {{
    {0,0},{4,0},{0,4},{2,2},{4,1},{4,2},{1,4},{2,4},{3,1},{1,3},
    {2,0},{0,2},{3,2}
}};

int least_area(int ix, int iy, int mesh, int el, int eu, int best) {
    // The square tested is [ix,ix+1] x [iy,iy+1], divided by 2*mesh.
    const int q = 2*mesh;
    const Integer q2 = Integer(q)*q, den = q2*energy_scale;
    const auto kinetic = [&](int dx, int dy) {
        const auto x = square_interval(ix+q*dx, ix+q*dx+1);
        const auto y = square_interval(iy+q*dy, iy+q*dy+1);
        return Interval{(x.low+y.low)*energy_scale,(x.high+y.high)*energy_scale};
    };
    const auto central = kinetic(0,0);
    if (central.high >= el*q2) return best;
    const Integer depth = eu*q2-central.low;
    std::vector<Pair> pairs;
    pairs.reserve(lattice.size());
    for (const auto& n : lattice) {
        auto positive = kinetic(n.first,n.second), negative = kinetic(-n.first,-n.second);
        const auto reciprocal = [&](Interval d) -> std::pair<bool,Integer> {
            d.low -= eu*q2;
            d.high -= el*q2;
            if (d.low<=0 && d.high>=0) return {false,0};
            return {true,ceil_ratio(coefficient_scale*den,d.low)};
        };
        auto a=reciprocal(positive), b=reciprocal(negative);
        pairs.push_back({n.first,n.second,a.second,b.second,a.first,b.first});
    }
    for (const auto& unsigned_slope : slopes) {
        int v=unsigned_slope.first*(ix<0?-1:1), w=unsigned_slope.second*(iy<0?-1:1);
        // norm100 is an upper bound on 100*|eta|, from an integer square.
        int norm100=0;
        while (norm100*norm100 < 625*(v*v+w*w)) ++norm100;
        // |n|>=5, 2|p|<=1.415, delta<=1/2. Denominator >=0.697 |n|^2.
        const Integer tail=ceil_ratio(coefficient_scale*Integer(norm100+20)*(norm100+20),
                                     6970);
        std::vector<Integer> excess;
        bool valid=true;
        for (const Pair& n : pairs) {
            const int projection=v*n.x+w*n.y;
            const int pos=4+projection, neg=4-projection;
            if ((pos && !n.plus_valid) || (neg && !n.minus_valid)) {valid=false; break;}
            const Integer coeff=ceil_ratio(Integer(pos)*pos*n.plus+Integer(neg)*neg*n.minus,32);
            if (coeff>tail) excess.push_back(coeff-tail);
        }
        if (!valid) continue;
        std::sort(excess.begin(),excess.end(),std::greater<Integer>());
        // No more than 19 units of mass are available for h>=1/20.
        if (excess.size()>10) excess.resize(10);
        std::array<Integer,11> prefix{};
        for (unsigned i=0;i<excess.size();++i) prefix[i+1]=prefix[i]+excess[i];
        const auto passes=[&](int k) {
            const int total=area_scale-k;
            const int full=std::min<int>(excess.size(), total/(2*k));
            const Integer partial = full<int(excess.size()) ? excess[full]*(total-2*k*full) : 0;
            const Integer cost = tail*total+2*k*prefix[full]+partial;
            return Wide(depth)*cost < Wide(den)*coefficient_scale*k;
        };
        if (best==first_area || !passes(best-1)) continue;
        int lower=first_area, upper=best-1;
        while (lower<upper) {
            const int mid=(lower+upper)/2;
            if (passes(mid)) upper=mid; else lower=mid+1;
        }
        best=lower;
        if (best==first_area) break;
    }
    return best;
}

bool band(int el, int eu, int mesh) {
    std::array<int,last_area+2> histogram{};
    for (int x=0; x<mesh; ++x) {
        for (int y=0; y<=x; ++y) {
            int best=last_area+1;
            best=least_area(x,y,mesh,el,eu,best);
            if (best>first_area)
                best=least_area(x-2*mesh,y,mesh,el,eu,best);
            histogram[best] += x==y ? 1 : 2;
        }
    }
    int covered=0;
    for (int k=first_area; k<last_area; ++k) {
        covered+=histogram[k];
        // pi < 355/113. On this parameter box h <= (k+1)/600, e <= eu/10000.
        if (Integer(covered)*113*area_scale*energy_scale <
            Integer(mesh)*mesh*355*(k+1)*eu) return false;
    }
    return true;
}

std::array<int,3> accepted{};
void verify(int el, int eu) {
    constexpr int resolutions[]={40,80,160};
    for (int j=0;j<3;++j) {
        if (band(el,eu,resolutions[j])) {++accepted[j]; return;}
        if (j==0 && eu-el>50) break;
        if (j==1 && eu-el>12) break;
    }
    if (eu-el<2) throw std::runtime_error("unverified energy bin "+std::to_string(el));
    int mid=(el+eu)/2;
    verify(el,mid);
    verify(mid,eu);
}

int main() {
    verify(3200,5000);
    std::cout << "Verified 8/25 <= e <= 1/2, 1/20 <= h <= 1/3.\n";
    std::cout << "Energy boxes at meshes 40, 80, 160: "
              << accepted[0] << ", " << accepted[1] << ", " << accepted[2] << ".\n";
}
