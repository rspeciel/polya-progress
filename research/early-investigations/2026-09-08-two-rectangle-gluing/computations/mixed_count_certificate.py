#!/usr/bin/env python3
"""Exact integer/Fraction verification of the mixed count, not a Ritz calculation.
The analytic interface patch at e=5 is proved in the companion RESULT.md.
Writes the complete retained jump table and certificate to stdout.
"""
import json
from fractions import Fraction as F
from math import isqrt

LIMIT=100000
# Machin's identity and alternating-series remainders give pi > PI_LOWER.
# atan(1/5)>1/5-(1/5)^3/3 and atan(1/239)<1/239.
PI_LOWER=16*(F(1,5)-F(1,375))-F(4,239)
assert PI_LOWER>F(157,50)
events={}
# The two complete mixed spectra, in units of pi^2:
# 4(2p+1)^2+q^2 and (2p+1)^2+4q^2, p>=0,q>=1.
for family in (1,2):
 p=0
 while True:
  odd=2*p+1
  base=4*odd*odd if family==1 else odd*odd
  scale=1 if family==1 else 4
  if base+scale>LIMIT:break
  for q in range(1,isqrt((LIMIT-base)//scale)+1):
   e=base+scale*q*q
   events[e]=events.get(e,0)+1
  p+=1
rows=[];count=0;failed=[]
for e,multiplicity in sorted(events.items()):
 count+=multiplicity
 slack=PI_LOWER.numerator*e-8*PI_LOWER.denominator*count
 rows.append([e,multiplicity,count,slack])
 if slack<0:failed.append([e,count])
assert failed==[[5,2]]
assert 2<=PI_LOWER*F(21,4)/8
# The analytic patch covers [5,21/4]; thereafter count 2 until the next jump 8.
assert rows[0][:3]==[5,2,2] and rows[1][:3]==[8,1,3]
assert sum(r[1] for r in rows)==count
print(json.dumps({'evidence':'exact integer and rational arithmetic certificate for complete mixed comparison spectra',
 'energy_units':'E=pi^2 e','limit_e':LIMIT,'pi_lower':[PI_LOWER.numerator,PI_LOWER.denominator],
 'pi_lower_proof':'Machin: pi=16 atan(1/5)-4 atan(1/239); use alternating-series lower/upper truncations as in source.',
 'spectra':['4(2p+1)^2+q^2','(2p+1)^2+4q^2'],'indices':'p>=0, q>=1; multiplicities add',
 'uncertified_mixed_jumps':failed,'analytic_patch_e':[5,'21/4'],'certified_range_with_analytic_patch':[0,LIMIT],
 'number_of_distinct_jumps':len(rows),'total_mixed_modes':count,
 'row_columns':['e','multiplicity','inclusive_count','pi_lower_numerator*e-8*pi_lower_denominator*count'],
 'jump_table':rows},indent=2))
