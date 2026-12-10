// Integer interval enclosure for the maximum retained area of a two-plane.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>

using Int = std::int64_t;
constexpr Int scale = Int(1) << 25;
constexpr int divisions = 4096;
constexpr int angular_bins = 128;
struct Interval { Int lo, hi; };
using ParameterBox = std::array<std::array<int,2>,3>;
std::array<Interval,divisions+1> cosine;
Int nodes=0, leaves=0, max_upper=0;

Int isqrt(Int n) {
    if(n<0) std::abort();
    Int r=static_cast<Int>(std::sqrt(static_cast<double>(n)));
    while(r*r>n) --r;
    while((r+1)*(r+1)<=n) ++r;
    return r;
}
Int upper_root(Int n) { Int r=isqrt(n); return r+(r*r<n); }
Interval multiply(Interval a, Interval b) {
    if(a.lo<0 || b.lo<0) std::abort();
    return {a.lo*b.lo/scale,(a.hi*b.hi+scale-1)/scale};
}
Interval times_half(Interval a) { return {a.lo/2,(a.hi+1)/2}; }
Interval cos_at(int j) {
    if(j==0) return {scale,scale};
    if(j==divisions) return {0,0};
    auto& saved=cosine[j];
    if(saved.hi) return saved;
    int twice=2*j;
    auto twice_cos=cos_at(std::min(twice,2*divisions-twice));
    if(twice>divisions) twice_cos={-twice_cos.hi,-twice_cos.lo};
    saved={isqrt((scale+twice_cos.lo)*scale/2),
           upper_root((scale+twice_cos.hi)*scale/2)};
    return saved;
}
Interval cos_range(int lo, int hi) { return {cos_at(hi).lo,cos_at(lo).hi}; }
Interval sin_range(int lo, int hi) { return cos_range(divisions-hi,divisions-lo); }
Interval sin_twice(int lo,int hi) {
    auto reflect=[](int t){ return std::min(2*t,2*divisions-2*t); };
    int left=reflect(lo),right=reflect(hi);
    return sin_range(std::min(left,right),
                     2*lo<=divisions && divisions<=2*hi ? divisions:std::max(left,right));
}
Int cos_twice_lower(int j) {
    return j*2<=divisions?cos_at(j*2).lo:-cos_at(2*divisions-2*j).hi;
}
struct Angle { Interval c,s; Int cos2lo; };
std::array<Angle,angular_bins> angles;
Int radial_upper(Int t,Int det4) {
    // x = t + sqrt(t^2 + det4) is increasing in both arguments.
    Int x=t+upper_root(t*t+det4*scale);
    x=std::min(x,upper_root(2*scale*scale));
    Int y=x*x-6*scale*scale/5;
    if(y<=0) return 0;
    return (x*upper_root(y)+scale-1)/scale;
}
Int area_upper(const ParameterBox& box) {
    auto [bl,br]=box[0]; auto [al,ar]=box[1]; auto [pl,pr]=box[2];
    Interval uv=times_half(sin_twice(bl,br));
    Interval sqrt2={isqrt(2*scale*scale),upper_root(2*scale*scale)};
    Interval plus=multiply(sqrt2,cos_range(divisions/2-ar,divisions/2-al));
    Interval minus=multiply(sqrt2,cos_range(divisions/2+al,divisions/2+ar));
    auto A=multiply(multiply(uv,plus),cos_range(pl,pr));
    auto B=multiply(multiply(uv,minus),sin_range(pl,pr));
    auto H=sin_twice(al,ar);
    auto d=cos_range(bl,br);
    Int K=multiply(d,d).hi;
    Int sum=0;
    for(const auto& angle: angles) {
        auto a=multiply(A,angle.c), b=multiply(B,angle.s);
        // Round the signed product downward to get an upper bound on 1-H cos(2 theta).
        Int n=angle.cos2lo*(angle.cos2lo<0?H.hi:H.lo);
        Int low_product=n>=0?n/scale:-((-n+scale-1)/scale);
        Int det4=(K*(scale-low_product)+scale-1)/scale;
        sum+=radial_upper(a.hi+b.hi,det4)+radial_upper(a.hi-b.lo,det4)
            +radial_upper(-a.lo+b.hi,det4)+radial_upper(-a.lo-b.lo,det4);
    }
    return (sum+4*angular_bins-1)/(4*angular_bins);
}
void verify(ParameterBox box) {
    ++nodes;
    Int upper=area_upper(box);
    if(upper*1000<=564*scale) {
        ++leaves; max_upper=std::max(upper,max_upper); return;
    }
    int split=-1,width=0;
    for(int j=0;j<3;++j) {
        int w=box[j][1]-box[j][0];
        if(w>width) {width=w; split=j;}
    }
    if(width<2) {
        std::fprintf(stderr,"unresolved %d %d %d upper %.9f\n",box[0][0],box[1][0],
                     box[2][0],double(upper)/scale); std::exit(1);
    }
    int mid=(box[split][0]+box[split][1])/2;
    auto right=box; right[split][0]=mid; box[split][1]=mid;
    verify(box); verify(right);
}
int main() {
    for(int i=0;i<angular_bins;++i) {
        int l=i*divisions/angular_bins,r=(i+1)*divisions/angular_bins;
        angles[i]={cos_range(l,r),sin_range(l,r),cos_twice_lower(r)};
    }
    verify({{{0,divisions},{0,divisions/2},{0,divisions}}});
    std::printf("nodes=%lld leaves=%lld max_upper=%lld scale=%lld\n",
        (long long)nodes,(long long)leaves,(long long)max_upper,(long long)scale);
}
