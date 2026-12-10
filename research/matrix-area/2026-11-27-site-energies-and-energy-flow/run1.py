# Driver: python3 run1.py m N1,N2,... restarts seed  -> exact grid ratio I/(pi m E) at E=1.
import numpy as np, time, sys
from ma import *
m = int(sys.argv[1]); Ns = [int(x) for x in sys.argv[2].split(',')]; R = int(sys.argv[3]); seed=int(sys.argv[4])
rng = np.random.default_rng(seed)
best = []
t0=time.time()
for N in Ns:
    for r in range(R):
        sc = rng.choice([0.3,0.6,1.0,1.5])
        th = optimize(N, m, rng, scale=sc, taus=(0.08,0.04,0.02), h=0.025, iters=120)
        c = count(th, N, m, h=0.006)
        best.append((c, N, r))
        np.save(f'th_m{m}_N{N}_r{r}_s{seed}.npy', th)
        print(f'm={m} N={N} r={r} sc={sc} exact_ratio={c:.5f}  t={time.time()-t0:.0f}s', flush=True)
best.sort(reverse=True); print('TOP', best[:5])
