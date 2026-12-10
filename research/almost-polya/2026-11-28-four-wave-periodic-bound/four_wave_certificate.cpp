// Exact integer certificate for the four-wave inequality.
// Build: g++ -O3 -std=c++17 four_wave_certificate.cpp -o four_wave_certificate && ./four_wave_certificate
#include <algorithm>
#include <array>
#include <cassert>
#include <climits>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
using namespace std;
using L=int64_t; using W=__int128_t;
constexpr L Q=1LL<<40;
constexpr int M=192,A=4096,P=4096,DEP=8,HDEP=11;
L floorq(W x,W y){assert(y>0);W z=x/y;if(x<0&&x%y)--z;assert(z>=LLONG_MIN&&z<=LLONG_MAX);return (L)z;}
L ceilq(W x,W y){return -floorq(-x,y);}
// Intervals with endpoints on the Q^{-1} lattice, exact outward arithmetic.
struct I{L l,h; static I n(L x){return {x*Q,x*Q};} static I f(L x,L y){return {floorq(W(x)*Q,y),ceilq(W(x)*Q,y)};} static I pt(L x){return {x,x};}};
I operator+(I a,I b){return {a.l+b.l,a.h+b.h};}
I operator-(I a,I b){return {a.l-b.h,a.h-b.l};}
I operator-(I a){return {-a.h,-a.l};}
I operator*(I a,I b){W z1=W(a.l)*b.l,z2=W(a.l)*b.h,z3=W(a.h)*b.l,z4=W(a.h)*b.h;return {floorq(min({z1,z2,z3,z4}),Q),ceilq(max({z1,z2,z3,z4}),Q)};}
I operator*(I a,L b){return b>=0?I{a.l*b,a.h*b}:I{a.h*b,a.l*b};}
I operator/(I a,L b){assert(b>0);return {floorq(a.l,b),ceilq(a.h,b)};}
I sq(I a){W x=W(a.l)*a.l,y=W(a.h)*a.h;return {a.l<=0&&a.h>=0?0:floorq(min(x,y),Q),ceilq(max(x,y),Q)};}
const I zero=I::n(0),one=I::n(1),T=I::f(12,5),t=I::f(7,5);
const I pi={I::f(3141592653589793LL,1000000000000000LL).l,I::f(3141592653589794LL,1000000000000000LL).h};
const I g2=sq(pi/2);
L ceil_sqrt(W n){assert(n>=0);L lo=0,hi=1;while(W(hi)*hi<n)hi*=2;while(lo<hi){L m=lo+(hi-lo)/2;if(W(m)*m>=n)hi=m;else lo=m+1;}return lo;}
I trig(I x,bool sine){I term=sine?x:one,s=term,xx=sq(x);for(int j=1;j<=24;j++){int k=2*j+(sine?1:0);term=-(term*xx)/(k*(k-1));s=s+term;} // |remainder| < 7^49/49! < 1/Q
 return {s.l-1,s.h+1};}
struct Dir{int x,y;};
const vector<Dir> dirs={{4,0},{4,1},{4,2},{4,4},{2,4},{1,4},{0,4},{-1,4},{-2,4},{-4,4},{-4,2},{-4,1},{-4,0}};
const vector<int> alpha={0,2,4,8,12,16,24,32,48,80};
struct Sup{int p,q,peak;vector<L> F;};
vector<vector<Sup>> tab;vector<Sup> ax;
vector<I> cx,sx;vector<I> cxy,sxy;
Sup support(int u,int v,int p,int q){
 vector<L> z;z.reserve(M*M);
 for(int i=0;i<M;i++)for(int j=0;j<M;j++)z.push_back((cx[i]*p+cx[j]*q+cxy[i*M+j]*u+sxy[i*M+j]*v).h);
 sort(z.begin(),z.end(),greater<L>());vector<W> pref(z.size()+1);for(int i=0;i<(int)z.size();i++)pref[i+1]=pref[i]+z[i];
 int peak=lower_bound(z.begin(),z.end(),L(0),greater<L>())-z.begin();
 // E <= pi*(p+q+2*sqrt(u*u+v*v))/M^2, bound pi by 22/7.
 L r=ceil_sqrt(W(u*u+v*v)*1024*1024);
 L e=ceilq(W(Q)*22*((p+q)*1024+2*r),W(7)*1024*M*M);
 vector<L> F(A+1);for(int k=0;k<=A;k++){L num=L(k)*M*M;int l=num/A;W v=pref[l]*A+(l<(int)z.size()?W(num%A)*z[l]:0);F[k]=ceilq(v,W(A)*M*M)+e;}
 int kp=peak*A/(M*M);F[kp]=max(F[kp],ceilq(pref[peak],M*M)+e);F[min(A,kp+1)]=max(F[min(A,kp+1)],F[kp]);
 return {p,q,kp,move(F)};
}
void init(){for(int i=0;i<M;i++){I x=(pi*(2*i+1))/M;cx.push_back(trig(x,false));sx.push_back(trig(x,true));}
 for(int i=0;i<M;i++)for(int j=0;j<M;j++){cxy.push_back(cx[i]*cx[j]-sx[i]*sx[j]);sxy.push_back(sx[i]*cx[j]+cx[i]*sx[j]);}
 for(auto d:dirs){vector<Sup> v;for(int p:alpha)for(int q:alpha)v.push_back(support(d.x,d.y,p,q));tab.push_back(move(v));}
 for(int q:alpha)ax.push_back(support(0,0,4,q));for(int p:alpha)ax.push_back(support(0,0,p,4));fprintf(stderr,"support ready\n");}
struct Box{int a0,a1,p0,p1,q0,q1;};
L upper(const Sup&s,const Box&b){int k=clamp(s.peak,b.a0,b.a1);return max({s.F[b.a0],s.F[b.a1],s.F[k]})-L(s.p)*b.p0*(Q/P)-L(s.q)*b.q0*(Q/P);}
struct Half{int x,y;L b;};struct Vert{L x,r2;};
struct Param{I a,p0,p1,q0,q1,r2;vector<Vert> v;};
bool polygon(const Box&b,Param&par){
 if(b.q0>b.p1||b.p0>A-b.a0||b.q0>A-b.a0||b.p0>b.a1||b.q0>b.a1)return false;
 int aa=clamp(A/2,b.a0,b.a1);L budget=L(aa)*(A-aa)-2*L(b.p0)*b.p0-2*L(b.q0)*b.q0;
 if(budget<0)return false;for(auto&s:ax)if(upper(s,b)<0)return false;
 I cap=I::pt(min({I::f(A-b.a0,A).h,I::f(b.a1,A).h,I::f(319,1000).h}));
 L cap2=min(sq(cap).h,ceilq(W(budget)*Q,W(2)*A*A));
 vector<Half> hs;for(int i=0;i<(int)dirs.size();i++){L h=LLONG_MAX;for(auto&s:tab[i])h=min(h,upper(s,b));auto d=dirs[i];h=min(h,ceil_sqrt(W(d.x*d.x+d.y*d.y)*cap2*Q));hs.push_back({d.x,d.y,h});if(d.y)hs.push_back({d.x,-d.y,h});}
 vector<Vert> vv;L maxr2=0;
 for(int i=0;i<(int)hs.size();i++)for(int j=0;j<i;j++){auto u=hs[i],v=hs[j];L det=u.x*v.y-u.y*v.x;if(!det)continue;L x=u.b*v.y-u.y*v.b,y=u.x*v.b-u.b*v.x;if(det<0){det=-det;x=-x;y=-y;}bool ok=true;for(auto w:hs)if(W(w.x)*x+W(w.y)*y>W(w.b)*det){ok=false;break;}if(!ok)continue;
 L xx=ceilq(x,det),r2=ceilq(W(x)*x+W(y)*y,W(det)*det*Q);maxr2=max(maxr2,r2);vv.push_back({xx,r2});}
 if(vv.empty())return false;
 sort(vv.begin(),vv.end(),[](auto x,auto y){return x.x>y.x||(x.x==y.x&&x.r2>y.r2);});vector<Vert> out;L rr=-1;for(auto v:vv)if(v.r2>rr){out.push_back(v);rr=v.r2;}
 par={I::f(b.a1,A),I::f(b.p0,P),I::f(b.p1,P),I::f(b.q0,P),I::f(b.q1,P),I::pt(maxr2),move(out)};return true;
}
using Weights=array<L,4>;struct Cell{Weights hi,lo;};vector<vector<Cell>> cells;
Weights weights(int dep,int i,int j,bool hi){int n=1<<dep;I x0=I::f(i,2*n),x1=I::f(i+1,2*n),y0=I::f(j,2*n),y1=I::f(j+1,2*n);if(!hi){swap(x0,x1);swap(y0,y1);}auto f=[&](I x,I y){I z=T-g2*(sq(x)+sq(y));return max(L(0),hi?z.h:z.l);};return {f(x0,y0),f(one-x1,y0),f(x0,one-y1),f(one-x1,one-y1)};}
void initcells(){for(int dep=0;dep<=DEP;dep++){int n=1<<dep;vector<Cell> cc(n*n);for(int i=0;i<n;i++)for(int j=0;j<n;j++)cc[i*n+j]={weights(dep,i,j,true),weights(dep,i,j,false)};cells.push_back(move(cc));}}
L mod2(const Param&p,I b,I c){I b2=sq(b),c2=sq(c),bc=b*c*2;L z=0;for(auto v:p.v)z=max(z,(b2+c2*I::pt(v.r2)+bc*I::pt(v.x)).h);return z;}
bool maybe(const Param&p,const Weights&w){
 I d0=I::pt(w[0]),d1=I::pt(w[1]),d2=I::pt(w[2]),d3=I::pt(w[3]),a=p.a;L dn=max({w[1],w[2],w[3]});
 if(max(w[0],dn)<t.l)return false;
 if(w[0]>=dn&&(a*d0+(one-a)*I::pt(dn)).h<t.l)return false;
 if((a*(d0+d1+d2+d3)).h<t.l)return false;
 I k=t-a*d0;if(k.l<=0)return true;
 I A1=I::pt((k*(t-a*d1)-d0*d1*sq(p.p1)).l),A2=I::pt((k*(t-a*d2)-d0*d2*sq(p.q1)).l),A3=I::pt((k*(t-a*d3)-d0*d3*p.r2).l);
 if(min({A1.l,A2.l,A3.l})<=0)return true;
 I B12=I::pt((d1*d2*I::pt(max(mod2(p,d0*p.p0*p.q0,k),mod2(p,d0*p.p1*p.q1,k)))).h);
 if((A1*A2).l<=B12.h)return true;
 L b13=0,b23=0;if(w[3]>0){for(I pp:{p.p0,p.p1})for(I qq:{p.q0,p.q1}){b13=max(b13,mod2(p,k*qq,d0*pp));b23=max(b23,mod2(p,k*pp,d0*qq));}}
 I B13=I::pt((d1*d3*I::pt(b13)).h),B23=I::pt((d2*d3*I::pt(b23)).h);
 I det=A1*A2*A3-A1*B23-A2*B13-A3*B12;
 return det.l<=0||sq(I::pt(det.l)).l<=(B12*B13*B23*4).h;
}
L calls=0;int count(const Param&p,int dep,int i,int j,int lim){int n=1<<dep;auto &c=cells[dep][i*n+j];++calls;if(!maybe(p,c.hi))return 0;int weight=1<<(2*(DEP-dep));if(dep==DEP||(dep>=4&&maybe(p,c.lo)))return weight;int sum=0;for(int di=0;di<2;di++)for(int dj=0;dj<2;dj++){sum+=count(p,dep+1,2*i+di,2*j+dj,lim-sum);if(sum>lim)return sum;}return sum;}
int limit(int a0,int dep){return floorq(W(1003)*4*a0*(1LL<<(2*dep))*Q,W(1000)*A*pi.h);}
L boxes=0,passed=0,empties=0;int maxdepth=0;vector<Box> failed;
void solve(Box b,int depth){++boxes;maxdepth=max(maxdepth,depth);Param p;if(!polygon(b,p)){++empties;return;}int lim=limit(b.a0,DEP),num=count(p,0,0,0,lim);if(num<=lim){++passed;return;}int wa=b.a1-b.a0,wp=b.p1-b.p0,wq=b.q1-b.q0;if(max({wa,wp,wq})<=1){failed.push_back(b);if(failed.size()<10)fprintf(stderr,"FAIL %d %d %d %d %d %d (%d/%d)\n",b.a0,b.a1,b.p0,b.p1,b.q0,b.q1,num,lim);return;}if(wa>=wp&&wa>=wq){int m=(b.a0+b.a1)/2;Box x=b;x.a1=m;b.a0=m;solve(x,depth+1);solve(b,depth+1);}else if(wp>=wq){int m=(b.p0+b.p1)/2;Box x=b;x.p1=m;b.p0=m;solve(x,depth+1);solve(b,depth+1);}else{int m=(b.q0+b.q1)/2;Box x=b;x.q1=m;b.q0=m;solve(x,depth+1);solve(b,depth+1);}}
// For high area: necessary tests after deleting k largest free weights (k=0,1).
// Use complement Schur bound with |m|<=1-a, and multiply positive denominators.
bool highmaybe(int a0,int a1,Weights w,int k){sort(w.begin(),w.end(),greater<L>());I a=I::f(a1,A),h=I::f(A-a0,A),d=I::pt(w[k]);if(w[k]<t.l)return false;if((a*d+(one-a)*I::pt(w[k+1])).h<t.l)return false;if(w[k+1]>=t.l)return true;I K=t-a*d;if(K.l<=0)return true;I C=d*h-K;if(C.h<=0)return false;
 I prod=one,sum=zero;for(int i=k+1;i<4;i++){I e=I::pt(w[i]);prod=prod*(t-e);I term=e;for(int j=k+1;j<4;j++)if(j!=i)term=term*(t-I::pt(w[j]));sum=sum+term;}return (K*prod).l<=(C*h*sum).h;}
L hcalls=0;int highcount(int a0,int a1,int dep,int i,int j,int k,int lim){++hcalls;if(!highmaybe(a0,a1,weights(dep,i,j,true),k))return 0;int weight=1<<(2*(HDEP-dep));if(dep==HDEP||(dep>=5&&highmaybe(a0,a1,weights(dep,i,j,false),k)))return weight;int sum=0;for(int di=0;di<2;di++)for(int dj=0;dj<2;dj++){sum+=highcount(a0,a1,dep+1,2*i+di,2*j+dj,k,lim-sum);if(sum>lim)return sum;}return sum;}
L hboxes=0,hpassed=0,hfailed=0;void highsolve(int a0,int a1){++hboxes;int lim=limit(a0,HDEP);int n=highcount(a0,a1,0,0,0,0,lim);if(n<=lim)n+=highcount(a0,a1,0,0,0,1,lim-n);if(n<=lim){++hpassed;return;}if(a1-a0<=1){++hfailed;if(hfailed<20)fprintf(stderr,"HIGH FAIL %d %d (%d/%d)\n",a0,a1,n,lim);return;}int m=(a0+a1)/2;highsolve(a0,m);highsolve(m,a1);}
int main(){init();initcells();solve({1024,3200,0,1310,0,1310},0);fprintf(stderr,"MID boxes=%lld pass=%lld empty=%lld fail=%zu depth=%d calls=%lld\n",(long long)boxes,(long long)passed,(long long)empties,failed.size(),maxdepth,(long long)calls);highsolve(3200,4084);fprintf(stderr,"HIGH boxes=%lld pass=%lld fail=%lld calls=%lld\n",(long long)hboxes,(long long)hpassed,(long long)hfailed,(long long)hcalls);if(!failed.empty()||hfailed)return 1;puts("CERTIFIED");}
