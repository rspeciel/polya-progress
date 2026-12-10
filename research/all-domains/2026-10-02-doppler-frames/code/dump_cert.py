import json, sys
d = json.load(open(sys.argv[1]))
out = open(sys.argv[2], 'w')
n = len(d['V']); nk = len(d['W'])
assert d['h_num'] == 1 and d['hs_num'] == 1
out.write('%d %d %d %d %d %d\n' % (d['scale'], d['h_den'], d['hs_den'], nk, n, len(d['mu'])))
out.write(' '.join(str(x) for x in d['V']) + '\n')
for (k, w) in zip(d['kappas'], d['W']):
    assert len(w) == n
    out.write('%d %d ' % (k[0], k[1]) + ' '.join(str(x) for x in w) + '\n')
out.write(' '.join(str(x) for x in d['mu']) + '\n')
out.close()
