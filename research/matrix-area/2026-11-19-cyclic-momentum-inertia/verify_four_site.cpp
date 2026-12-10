// Finite certificate for the triangle and center compression.
// Build with a C++17 compiler and run without arguments. All enclosures
// and decisions use integers. There is no input file or external library.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <limits>
#include <vector>

using Int = std::int64_t;
constexpr Int S = 1 << 20;       // fixed point scale
constexpr int M = 2048;          // equal angular intervals on [0,pi]
constexpr int energies = 256;    // energy mesh size is 1/energies
constexpr int weights = 64;      // parameter mesh size is 1/weights
struct Bin { Int lo, hi; };

Int isqrt(Int v) {
    if (v==0) return 0;
    Int r=1;
    while (r*r<v) r*=2;
    for (;;) {
        Int next=(r+v/r)/2;
        if (next>=r) break;
        r=next;
    }
    return r;
}

Bin product(Bin a, Bin b) {
    Int p[] = {a.lo*b.lo, a.lo*b.hi, a.hi*b.lo, a.hi*b.hi};
    // C++ integer division truncates toward zero.
    return {*std::min_element(p,p+4)/S - 1, *std::max_element(p,p+4)/S + 1};
}

Bin clipped_ratio(Bin a, Bin b) {
    // Only the quotient clipped to [-1,1] enters the angular integral.
    if (b.lo <= 0) return {-S,S};
    Int lo = a.lo*S/(a.lo < 0 ? b.lo : b.hi) - 1;
    Int hi = a.hi*S/(a.hi < 0 ? b.hi : b.lo) + 1;
    return {std::clamp(lo,-S,S), std::clamp(hi,-S,S)};
}

std::vector<Bin> cosine_grid() {
    std::vector<Bin> grid = {{S,S},{-S,-S}};
    for (int n=1; n<M; n*=2) {
        std::vector<Bin> next(2*n+1);
        for (int j=0; j<=2*n; j+=2) next[j]=grid[j/2];
        next[n]={0,0};
        for (int j=1; j<n; j+=2) {
            // cos(j*pi/(2n)) = sqrt((1+cos(j*pi/n))/2).
            Int lo=isqrt((S+grid[j].lo)*S/2);
            Int hi=std::min(S,isqrt((S+grid[j].hi)*S/2)+1);
            next[j]={lo,hi};
            next[2*n-j]={-hi,-lo};
        }
        grid=std::move(next);
    }
    // Use that the exact sequence is decreasing.
    for (int j=1; j<=M; ++j) grid[j].hi=std::min(grid[j].hi,grid[j-1].hi);
    for (int j=M-1; j>=0; --j) grid[j].lo=std::max(grid[j].lo,grid[j+1].lo);
    return grid;
}

int angular_mass(const std::vector<Bin>& grid, Int t, bool lower) {
    // For T=cos(theta), return a lower or upper bound on M*Pr(T<=t/S).
    if (t<=-S) return 0;
    if (t>= S) return M;
    int first=0, last=M;
    while (first<last) {
        int mid=(first+last)/2;
        Int endpoint=lower ? grid[mid].hi : grid[mid+1].lo;
        if (endpoint<=t) last=mid; else first=mid+1;
    }
    return M-first;
}

Int surplus_numerator(int N, int weight_low, int energy_high,
                      const std::vector<Bin>& grid) {
    // All areas are divided by pi. The normalized area element is dx
    // times uniform angular probability for x=|p|^2. On each radial
    // side the angular difference |G(B)-G(A)| increases with (1-s)/s.
    Int E=energy_high*(S/energies), total=0;
    for (int i=0; i<4*N; ++i) {
        Bin x={i*(S/N),(i+1)*(S/N)}, z={x.lo-E,x.hi-E};
        bool outside=z.lo>=0; // E is a boundary of these radial bins
        int w=outside ? weight_low+1 : weight_low;
        Bin y={S+z.lo,S+z.hi}, yy=product(y,y), cube=product(yy,y);
        Bin xy=product(x,y), p={cube.lo-3*xy.hi,cube.hi-3*xy.lo};
        Bin d=product(x,{isqrt(x.lo*S),isqrt(x.hi*S)+1});
        d={2*d.lo,2*d.hi};
        Bin a=clipped_ratio(p,d);
        Bin u=product(z,{yy.lo-x.hi,yy.hi-x.lo});
        Bin b=clipped_ratio({w*p.lo+(weights-w)*u.lo,
                             w*p.hi+(weights-w)*u.hi}, {w*d.lo,w*d.hi});
        if (a.lo==a.hi && a.lo==b.lo && a.lo==b.hi) continue;
        int al=angular_mass(grid,a.lo,true), ah=angular_mass(grid,a.hi,false);
        int bl=angular_mass(grid,b.lo,true), bh=angular_mass(grid,b.hi,false);
        if (outside) total+=std::max({0,al-bh,bl-ah});
        else total-=std::max({0,ah-bl,bh-al});
    }
    // Account for using V(E)<=V(E_high) over a full energy box.
    return total - 3LL*(N/energies)*M;
}

int main() {
    auto grid=cosine_grid();
    int boxes=0,max_N=0;
    Int min_scaled=std::numeric_limits<Int>::max();
    // [7/64,61/64] contains [sqrt(17)-4,19/20]. The elementary
    // low-energy bound covers E<=1/4. The mixed-threshold estimate
    // covers E>=(1+s)/2. All remaining boxes are included here.
    for (int w=7; w<61; ++w) {
        for (int e=energies/4+1; e<=energies; ++e) {
            if (2*weights*(e-1)>=energies*(weights+w+1)) continue;
            bool pass=false;
            for (int N=256; N<=32768; N*=2) {
                Int n=surplus_numerator(N,w,e,grid);
                if (n>0) {
                    ++boxes;
                    max_N=std::max(max_N,N);
                    min_scaled=std::min(min_scaled,n*(32768/N));
                    pass=true;
                    break;
                }
            }
            if (!pass) {
                std::cerr<<"Uncertified box "<<w<<' '<<e<<'\n';
                return 1;
            }
        }
    }
    std::cout<<"Certified boxes "<<boxes<<", largest radial denominator "<<max_N
             <<", minimum residual numerator over "<<32768LL*M<<" = "<<min_scaled<<'\n';
}
