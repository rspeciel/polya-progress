/*
Exact certificate for a planar Dirichlet eigenvalue coefficient greater than 3*pi.

This file is self-contained. All accepted decisions use integer arithmetic.
Compile with a compiler supporting __int128, without defining NDEBUG, e.g.:
  g++ -O3 -std=c++17 polya_multishift_certificate.cpp -o certificate
  ./certificate
The optional argument --endpoint selects the second, log-concavity based
interval lower bound. The default uses only monotonicity of positive factors.
The mathematical reduction and interval enclosure proof are in
polya_research_synthesis.tex, Sections 2--6 and Appendix A. No optimizer or numerical spectral solver is
called by this verifier.
*/
#ifdef NDEBUG
#error This verifier requires assertions; do not define NDEBUG.
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <vector>
#include <string>
constexpr int NGRID = 40, NN = 121, NSHIFT = 8;
constexpr long long INPUT_SCALE = 1073741824LL;
const int SHIFT16[NSHIFT] = {0,4,9,16,25,36,49,64};
const long long INPUT[NSHIFT+1][NN] = {
{2147483648LL,1044318457LL,1131191063LL,1175111668LL,1168392825LL,1145195348LL,1117947023LL,1084342563LL,1042053862LL,987613687LL,934284439LL,878650021LL,822034829LL,764430779LL,701543341LL,632832291LL,562293904LL,488876854LL,415513692LL,342363851LL,271702406LL,201370457LL,143360648LL,96773148LL,55494874LL,26222587LL,4638188LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL},
{0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,2LL,0LL,2LL,1LL,1LL,1LL,1LL,1LL,1LL,0LL,0LL,0LL,213128LL,355802LL,470185LL,525999LL,726082LL,825357LL,995648LL,1242220LL,1228468LL,607575LL,539402LL,169233LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,57355LL,552861LL,1441931LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,1112481LL,13051648LL,36520107LL,71464253LL,125104394LL,227113280LL,311994646LL,371944573LL,364052415LL,350666909LL,337150122LL,323539261LL,309821701LL,296059795LL,282253706LL,268434950LL,254616254LL,240812334LL,227034803LL,213304616LL,199617705LL,186003288LL,172446494LL,158982133LL,145586689LL,132299323LL,119089693LL,106000298LL,92995369LL,80119906LL,67334021LL,54684532LL,42128232LL,29713183LL,17394000LL,5219547LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL},
{0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,588944LL,650519LL,417611LL,0LL,0LL,0LL,48044LL,695150LL,498712LL,0LL,0LL,403351LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,50173LL,378785LL,0LL,0LL,0LL,0LL,486175LL,0LL,5009723LL,13644583LL,22786175LL,38931876LL,53123482LL,68613933LL,52821806LL,27546097LL,3704691LL,0LL,0LL,7781LL,0LL,2409LL,0LL,1811LL,0LL,0LL,2005LL,0LL,1605LL,0LL,1281LL,0LL,1003LL,0LL,789LL,0LL,584LL,0LL,464LL,0LL,276LL,0LL,279LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL},
{0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,253026LL,788380LL,422296LL,0LL,0LL,406402LL,860059LL,1927533LL,2816609LL,2224313LL,1042262LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,163836LL,1550426LL,1112886LL,902654LL,0LL,0LL,7730519LL,25070040LL,54526538LL,86904745LL,120982595LL,143524677LL,134993883LL,85718968LL,35967368LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL},
{0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,449467LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,852106LL,1983126LL,3479179LL,4959010LL,6520854LL,6570970LL,6114977LL,3991491LL,1045709LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,2537LL,0LL,0LL,0LL,0LL,1550115LL,8398505LL,24766772LL,44315377LL,65371384LL,79675019LL,83059552LL,76001656LL,51279961LL,22659671LL,8080488LL,0LL,0LL,0LL,13946LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL},
{0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,424269LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,20744LL,0LL,877675LL,2127451LL,2996693LL,1779281LL,1010398LL,377607LL,0LL,0LL,0LL,0LL,0LL,426796LL,421437LL,451303LL,197667LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,1999832LL,6105836LL,13733124LL,31570631LL,63293000LL,98787049LL,126401083LL,141913615LL,139506933LL,123734324LL,87775515LL,52104988LL,27081366LL,5989093LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL},
{0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,215439LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,59415LL,0LL,9922LL,0LL,334387LL,1295841LL,630719LL,0LL,0LL,0LL,80690LL,0LL,0LL,463887LL,219520LL,189217LL,234667LL,66410LL,0LL,0LL,0LL,783553LL,3124792LL,6642573LL,12103911LL,21014602LL,32098860LL,39321375LL,36992836LL,27219350LL,16897928LL,9226315LL,4258957LL,0LL,670946LL,421807LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL},
{0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,24135LL,0LL,0LL,190878LL,392498LL,314011LL,0LL,0LL,546398LL,0LL,0LL,347901LL,0LL,0LL,0LL,183537LL,467905LL,183937LL,0LL,25756LL,133009LL,0LL,0LL,212199LL,1970244LL,5849661LL,13794362LL,23861654LL,33822459LL,45537006LL,59305701LL,68321429LL,69022542LL,64761512LL,51357446LL,37122954LL,24279708LL,8453871LL,3361831LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL},
{0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,0LL,33123LL,593156LL,1180141LL,1441398LL,912739LL,1000070LL,615289LL,0LL,0LL,0LL,801545LL,5307591LL,11027712LL,17375869LL,24845199LL,32782147LL,41878484LL,51872322LL,62422586LL,73769233LL,85573137LL,97470873LL,109496001LL,121603992LL,133611095LL,143775030LL,151267816LL,153086943LL,148871655LL,142015394LL,127178796LL,105549928LL,85024926LL,64110037LL,44394856LL,27611623LL,13940605LL,4818403LL,626089LL,0LL,0LL,0LL},
};
const long long INPUT_MU[NGRID+1] = {1073741824LL,1073741824LL,1073741824LL,1073741824LL,1073741824LL,1073741824LL,1073741824LL,1073741824LL,884687902LL,710353470LL,711965071LL,708285187LL,699418209LL,677478873LL,664861795LL,646192742LL,632575128LL,615886679LL,592367437LL,574889820LL,563080741LL,552018590LL,548023607LL,546030258LL,529760642LL,523883177LL,518874232LL,521398091LL,531727363LL,526465447LL,535150194LL,532860937LL,528422523LL,518082043LL,519702727LL,555069553LL,595524758LL,642110115LL,696375998LL,760446189LL,837245350LL};

using I = __int128_t;
using U = __uint128_t;
using L = long long;
constexpr L SCALE = 1LL << 40;
constexpr L UP = SCALE / INPUT_SCALE;
struct Box { L q0,q1,s0,s1; unsigned depth; };
bool product_mode=false;
L values[NSHIFT+1][NN], mu[NGRID+1], shifts[NSHIFT], hknots[NSHIFT][NN];

L fldiv(I a, I b) { assert(b>0); I q=a/b,r=a%b; if(r<0)--q; assert(q>=std::numeric_limits<L>::min()&&q<=std::numeric_limits<L>::max()); return (L)q; }
L cldiv(I a,I b) { return -fldiv(-a,b); }
L mullo(L a,L b){return fldiv((I)a*b,SCALE);}
L mulhi(L a,L b){return cldiv((I)a*b,SCALE);}
L isqrt(U n){
 if(n==0)return 0;
 unsigned bits=0;for(U v=n;v;v>>=1)++bits;
 U x=U(1)<<((bits+1)/2);
 for(;;){U y=(x+n/x)/2;if(y>=x)break;x=y;}
 assert(x*x<=n&&(x+1)*(x+1)>n);
 assert(x<=(U)std::numeric_limits<L>::max());return (L)x;
}
L sqrtlo(L s,L t){return isqrt((U)s*s+(U)t*SCALE);}
L sqrthi(L s,L t){U n=(U)s*s+(U)t*SCALE;L a=isqrt(n);return a+((U)a*a<n);}

L eval(const L* a,int n,L x,bool upper=false){
 // All splines have knots i/NGRID. For mu, n=NGRID, with a valid last endpoint.
 if(x<=0)return a[0];
 if((I)NGRID*x>=(I)n*SCALE)return a[n];
 int j=(int)(((I)NGRID*x)/SCALE);L f=(L)((I)NGRID*x-(I)j*SCALE);
 I v=(I)a[j]*(SCALE-f)+(I)a[j+1]*f;
 return upper?cldiv(v,SCALE):fldiv(v,SCALE);
}
L minrange(const L* a,int n,L lo,L hi){
 L out=std::min(eval(a,n,lo),eval(a,n,hi));
 int first=(int)cldiv((I)NGRID*lo,SCALE);int last=(int)fldiv((I)NGRID*hi,SCALE);
 for(int j=std::max(0,first);j<=std::min(n,last);++j)out=std::min(out,a[j]);return out;
}
L maxrange(const L* a,int n,L lo,L hi){
 L out=std::max(eval(a,n,lo,true),eval(a,n,hi,true));
 int first=(int)cldiv((I)NGRID*lo,SCALE);int last=(int)fldiv((I)NGRID*hi,SCALE);
 for(int j=std::max(0,first);j<=std::min(n,last);++j)out=std::max(out,a[j]);return out;
}
L hvalue(int j,L r){
 L w=eval(values[j+1],NN-1,r);
 return mullo(mullo(r,mullo(r,r)+shifts[j]),w);
}
L hminimum(int j,L lo,L hi){
 if(product_mode)return mullo(mullo(lo,mullo(lo,lo)+shifts[j]),minrange(values[j+1],NN-1,lo,hi));
 // On every nonnegative linear spline segment, r(r^2+t)W(r) is
 // log-concave wherever positive. Therefore its minimum is at an endpoint.
 L out=std::min(hvalue(j,lo),hvalue(j,hi));
 int first=(int)cldiv((I)NGRID*lo,SCALE);int last=(int)fldiv((I)NGRID*hi,SCALE);
 for(int k=std::max(0,first);k<=std::min(NN-1,last);++k)out=std::min(out,hknots[j][k]);
 return out;
}
L lower_bound(const Box& b){
 L v=minrange(values[0],NN-1,b.q0,b.q1);
 L ml=minrange(mu,NGRID,b.s0,b.s1),mh=maxrange(mu,NGRID,b.s0,b.s1);
 L diff=mullo(b.q0,b.q0)-mulhi(b.s1,b.s1);
 L ans=v+mullo(diff,diff>=0?ml:mh)-SCALE;
 for(int j=0;j<NSHIFT;++j){
  L al,ah;
  if(shifts[j]==0){al=b.s0;ah=b.s1;}else{al=sqrtlo(b.s0,shifts[j]);ah=sqrthi(b.s1,shifts[j]);}
  L pl=b.q0+al,ph=b.q1+ah;
  L ul=b.q0-ah,uh=b.q1-al;
  L rl=(ul<=0&&uh>=0)?0:std::min(std::abs(ul),std::abs(uh));
  L rh=std::max(std::abs(ul),std::abs(uh));
  L h=hminimum(j,pl,ph)+hminimum(j,rl,rh);
  L denominator=2*mulhi(b.q1,mulhi(b.s1,b.s1)+shifts[j]);
  assert(denominator>0&&h>=0);
  ans+=fldiv((I)h*SCALE,denominator);
 }
 return ans;
}
void init(){
 static_assert(SCALE%INPUT_SCALE==0,"Scale mismatch");
 for(int j=0;j<=NSHIFT;++j){
  for(int k=0;k<NN;++k){assert(INPUT[j][k]>=0 && INPUT[j][k]<=4*INPUT_SCALE); values[j][k]=INPUT[j][k]*UP;}
  assert(values[j][NN-1]==0);
 }
 assert(INPUT[0][0]>0);
 for(int k=0;k<=NGRID;++k){mu[k]=INPUT_MU[k]*UP;assert(3*mu[k]>=SCALE);}
 for(int j=0;j<NSHIFT;++j){
  assert(SHIFT16[j]>=0 && SHIFT16[j]<=64);shifts[j]=(SCALE/16)*SHIFT16[j];
  for(int k=0;k<NN;++k){
   I numer=(I)values[j+1][k]*k*((I)k*k*SCALE+(I)shifts[j]*NGRID*NGRID);
   I denom=(I)NGRID*NGRID*NGRID*SCALE;
   hknots[j][k]=fldiv(numer,denom);
  }
 }
 // Exact cost and comparison after division by rho=499/500.
 I weighted=0;
 for(int j=0;j<=NSHIFT;++j)for(int k=0;k<NN-1;++k)
  weighted+=(I)(3*k+1)*INPUT[j][k]+(I)(3*k+2)*INPUT[j][k+1];
 I den=(I)3*NGRID*NGRID*INPUT_SCALE;
 assert(weighted*500*3 < den*499*4);
 assert(weighted*(I)3214783021056LL*500 == den*499*(I)4276707746615LL);
}
int main(int argc,char**argv){
 product_mode=!(argc>1 && std::string(argv[1])=="--endpoint");init();std::vector<Box> stack;stack.push_back({0,2*SCALE,0,SCALE,0});
 unsigned long long inspected=0,accepted=0;unsigned maxdepth=0;
 while(!stack.empty()){
  Box b=stack.back();stack.pop_back();++inspected;
  L bound=lower_bound(b);
  // R >= -1/500 is equivalent to the dual constant rho=499/500.
  if((I)500*bound+SCALE>=0){++accepted;maxdepth=std::max(maxdepth,b.depth);continue;}
  L qw=b.q1-b.q0,sw=b.s1-b.s0;
  if(qw<=2&&sw<=2){
   std::cerr<<"FAILED at "<<b.q0<<" "<<b.q1<<" "<<b.s0<<" "<<b.s1<<" / "<<SCALE<<"; bound="<<bound<<"\n";return 1;
  }
  if(qw>=sw){L mid=(b.q0+b.q1)/2;assert(mid>b.q0&&mid<b.q1);stack.push_back({mid,b.q1,b.s0,b.s1,b.depth+1});stack.push_back({b.q0,mid,b.s0,b.s1,b.depth+1});}
  else{L mid=(b.s0+b.s1)/2;assert(mid>b.s0&&mid<b.s1);stack.push_back({b.q0,b.q1,mid,b.s1,b.depth+1});stack.push_back({b.q0,b.q1,b.s0,mid,b.depth+1});}
  if(inspected%1000000==0)std::cerr<<"Checked "<<inspected<<" boxes; stack="<<stack.size()<<"\n";
  if(inspected>100000000ULL){std::cerr<<"Budget exceeded\n";return 2;}
 }
 std::cout<<"EXACT CERTIFICATE PASSED ("<<(product_mode?"product lower bound":"endpoint lower bound")<<")\n";
 std::cout<<"rho=499/500; C=4276707746615/3214783021056 < 4/3\n";
 std::cout<<"Inspected boxes: "<<inspected<<"; accepted leaves: "<<accepted<<"; maximum depth: "<<maxdepth<<"\n";
 std::cout<<"All decisions use integer arithmetic. All q>=2 handled by mu>=1/3.\n";
}
