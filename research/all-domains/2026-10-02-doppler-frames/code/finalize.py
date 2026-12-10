"""
Fill exact numbers into the write-up.
Usage: python3 finalize.py cert.json delta_num delta_den qbig_num qbig_den  py_receipt cpp_receipt
"""
import sys, json, re, hashlib
from fractions import Fraction
from verify import exact_cost

cert = sys.argv[1]
delta = Fraction(int(sys.argv[2]), int(sys.argv[3]))
qbig = Fraction(int(sys.argv[4]), int(sys.argv[5]))
pyrec = open(sys.argv[6]).read(); cpprec = open(sys.argv[7]).read()
d = json.load(open(cert))
C = exact_cost(cert)
rho = 1 - delta
coef = 4*rho/C
old = Fraction(64405182087168, 21383538733075)
n = len(d['V']); rmax = Fraction(n-1, d['h_den'])
mumin = Fraction(min(d['mu']), 2**d['scale'])
kap = d['kappas']; kmin = Fraction(*kap[0]); kmax = Fraction(*kap[-1])
sha = hashlib.sha256(open(cert,'rb').read()).hexdigest()

def dec(fr, k=12):
    return ('%.'+str(k)+'f') % (fr.numerator/fr.denominator)

# parse receipts
mpy = re.search(r'VERIFIED: inspected (\d+), accepted leaves (\d+), max depth (\d+).*time (\d+)s', pyrec)
mcp = re.search(r'VERIFIED delta=\S+: inspected (\d+) boxes, accepted leaves (\d+), max depth (\d+)', cpprec)
vals = {
 'CSTAR': dec(coef, 9)[:-0] if False else dec(coef, 9),
 'CSTARFRAC': '%d/%d' % (coef.numerator, coef.denominator),
 'GAIN': dec(coef - old, 9),
 'RMAX': str(rmax),
 'MUMIN': dec(mumin, 6),
 'CEXACT': '%d/%d' % (C.numerator, C.denominator),
 'CDEC': dec(C, 12),
 'DELTA': '%d/%d' % (delta.numerator, delta.denominator),
 'QBIG': str(qbig),
 'CERTFILE': 'certificate/doppler_certificate.json',
 'SHA': sha,
 'KMIN': str(kmin), 'KMAX': str(kmax), 'NK': str(len(kap)),
}
if mpy: vals.update(PYBOX=mpy.group(1), PYLEAF=mpy.group(2), PYDEPTH=mpy.group(3), PYTIME=mpy.group(4)+' s')
if mcp: vals.update(CBOX=mcp.group(1), CLEAF=mcp.group(2), CDEPTH=mcp.group(3))
print(json.dumps(vals, indent=1))
print('coef exact', coef, float(coef))
json.dump(vals, open('final_values.json','w'), indent=1)
