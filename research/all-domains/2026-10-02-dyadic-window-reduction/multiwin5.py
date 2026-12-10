from multiwin3 import run
for t in [0.8173,0.85,0.87,0.88,0.90,0.95,1.0,1.1]:
    run([(0.5,t)], 'single window [E/4,E] theta %.4f'%t)
