#!/usr/bin/env python3
"""Floating long-double diagnostics for the unchanged rational witness.

Not a certificate: finite samples and local searches cannot give a global lower
bound. Uses standard Python/C++ only; compiles in automatically removed scratch.
"""
from pathlib import Path
import hashlib
import json
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[4]
DATA = ROOT / "research/all-domains/2026-09-11-proof-synthesis/data/polya_multishift_data.json"
data_bytes = DATA.read_bytes()
data = json.loads(data_bytes)
matrix = ",\n".join("{" + ",".join(map(str, row)) + "}" for row in data["values"])
mu = ",".join(map(str, data["mu"]))
code = r'''
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <vector>
using L=long double;
static const L D=1073741824.L;
static const L W[9][121]={MATRIX};
static const L MU[41]={MULTIPLIER};
static const L T[8]={0,.25L,.5625L,1,1.5625L,2.25L,3.0625L,4};
L spline(const L* row,L r,int n=120){
  if(r>=L(n)/40) return row[n]/D;
  if(r<=0) return row[0]/D;
  L x=40*r; int j=int(x); L t=x-j;
  return (row[j]*(1-t)+row[j+1]*t)/D;
}
L h(const L*row,L r,L t){return r*(r*r+t)*spline(row,r);}
L residual(L q,L s){
  if(!(q>0 && q<=2 && s>0 && s<=1))return 1e100L;
  L r=spline(W[0],q)+spline(MU,s,40)*(q*q-s*s)-1;
  for(int j=0;j<8;++j){L a=sqrtl(s*s+T[j]);r+=(h(W[j+1],q+a,T[j])+h(W[j+1],fabsl(q-a),T[j]))/(2*q*(s*s+T[j]));}
  return r;
}
struct P{L q,s,r;};
P point(L q,L s){return {q,s,residual(q,s)};}
P best={0,0,1e100L}; long long calls=0;
std::vector<P> seeds;
void offer(L q,L s,bool seed=false){P p=point(q,s);++calls;if(p.r<best.r)best=p;if(seed)seeds.push_back(p);}
void output(const char*label,P p){std::cout<<label<<" "<<p.q<<" "<<p.s<<" "<<p.r<<" rho="<<1+p.r<<"\n";}
P refine(P p){
  L step=.001L;
  for(int round=0;round<80;++round){bool improve=false;
    for(int dq=-1;dq<=1;++dq)for(int ds=-1;ds<=1;++ds){if(!dq&&!ds)continue;P a=point(p.q+dq*step,p.s+ds*step);++calls;if(a.r<p.r){p=a;improve=true;}}
    // Exact ordinary/multiplier and translated-weight knot surfaces nearby.
    for(int j=-1;j<8;++j){
      if(j<0){L q=roundl(40*p.q)/40;P a=point(q,p.s);++calls;if(a.r<p.r){p=a;improve=true;}continue;}
      L a=sqrtl(p.s*p.s+T[j]);
      L z[3]={roundl(40*(p.q+a))/40-a, roundl(40*(p.q-a))/40+a, a-roundl(40*(a-p.q))/40};
      for(L q:z){P b=point(q,p.s);++calls;if(b.r<p.r){p=b;improve=true;}}
    }
    P a=point(p.q,roundl(40*p.s)/40);++calls;if(a.r<p.r){p=a;improve=true;}
    if(!improve)step/=2;
    if(step<1e-17L)break;
  }return p;
}
int main(){
 std::cout<<std::setprecision(22);
 std::cout<<"floating_mantissa_bits "<<std::numeric_limits<L>::digits<<"\n";
 // Dense rectangular grid and local minimum seeds in each 1/40 square.
 for(int a=0;a<80;++a)for(int b=0;b<40;++b){P local={0,0,1e100L};
   for(int i=0;i<=50;++i)for(int j=0;j<=50;++j){L q=(a+L(i)/50)/40,s=(b+L(j)/50)/40;
     P p=point(q,s);++calls;if(p.r<local.r)local=p;if(p.r<best.r)best=p;}
   seeds.push_back(local);
 }
 output("regular_grid",best);
 // Positive neighborhoods of both singular axes at logarithmic scales.
 P axes={0,0,1e100L};
 for(int exponent=1;exponent<=16;++exponent)for(int m=1;m<=9;++m){L eps=m*powl(10.L,-exponent);
   for(int k=1;k<=4000;++k){for(P p:{point(L(k)/2000,eps),point(eps,L(k)/4000)}){++calls;if(p.r<axes.r)axes=p;if(p.r<best.r)best=p;}}
 }
 output("axis_scan",axes);
 // Scan every translated-weight knot at 1/8000 s spacing, including s=1.
 for(int k=1;k<=8000;++k){L s=L(k)/8000;
   for(int j=0;j<8;++j){L a=sqrtl(s*s+T[j]);for(int i=0;i<=120;++i){L z=L(i)/40;offer(z-a,s);offer(z+a,s);offer(a-z,s);}}
 }
 output("with_weight_knots",best);
 std::sort(seeds.begin(),seeds.end(),[](P a,P b){return a.r<b.r;});
 for(int i=0;i<100;++i){P p=refine(seeds[i]);if(p.r<best.r)best=p;}
 best=refine(best);output("refined_best",best);
 std::cout<<"calls "<<calls<<"\n";
 std::cout<<"at best ordinary knot coordinate "<<40*best.q<<" mu knot coordinate "<<40*best.s<<"\n";
 for(int j=0;j<8;++j){L a=sqrtl(best.s*best.s+T[j]);std::cout<<"shift "<<j<<" plus knot coordinate "<<40*(best.q+a)<<" minus knot coordinate "<<40*fabsl(best.q-a)<<"\n";}
}
'''.replace("MATRIX", matrix).replace("MULTIPLIER", mu)
with tempfile.TemporaryDirectory(prefix="polya-residual-diagnostic-") as tmp:
    source, binary = Path(tmp)/"scan.cpp", Path(tmp)/"scan"
    source.write_text(code)
    subprocess.run(["c++", "-O3", "-std=c++17", str(source), "-o", str(binary)], check=True)
    result = subprocess.run([str(binary)], check=True, text=True, capture_output=True)
text = "input_sha256 " + hashlib.sha256(data_bytes).hexdigest() + "\n" + result.stdout
print(text, end="")
(Path(__file__).resolve().parent/"scan_result.txt").write_text(text)
