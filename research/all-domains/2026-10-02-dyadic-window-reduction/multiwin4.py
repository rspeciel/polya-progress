from multiwin3 import run, th
import sys
for sub in [[0.5],[0.5,0.7],[0.5,0.9],[0.5,0.75]]:
    run([(s,th[s]+0.04) for s in sub], 'windows %s slack 0.04'%sub)
for t in [0.80,0.85,0.90]:
    run([(0.5,t)], 'single window [E/4,E] theta %.2f'%t)
