# Audit converter: JSON certificate -> plain integers for audit_verify.cpp
# Usage: python3 audit_to_txt.py cert.json out.txt
import json, sys
d = json.load(open(sys.argv[1]))
assert d['scale'] == 30 and d['h_num'] == 1 and d['h_den'] == 32 and d['hs_num'] == 1 and d['hs_den'] == 32
with open(sys.argv[2], 'w') as o:
    o.write('%d %d %d\n' % (len(d['V']), len(d['kappas']), len(d['mu'])))
    o.write(' '.join(map(str, d['V'])) + '\n')
    for (a, b), w in zip(d['kappas'], d['W']):
        assert (8 * a) % b == 0
        o.write('%d ' % (8 * a // b) + ' '.join(map(str, w)) + '\n')   # kappa stored as integer j with kappa=j/8
    o.write(' '.join(map(str, d['mu'])) + '\n')
