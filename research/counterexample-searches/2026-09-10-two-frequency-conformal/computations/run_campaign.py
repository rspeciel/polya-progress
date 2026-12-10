"""Reproduce the bounded campaign, keeping supplied data unchanged by default."""
import argparse
from pathlib import Path
from solver import run


def specifications():
    rows=[]
    for P,m,target,kmax,parameters in [
        (80,12,625,800,[('two','9/20','9/20'),('disk','0','0'),
            ('single50','1/2','0'),('single90','9/10','0'),
            ('split31','27/40','9/40'),('split13','9/40','27/40'),
            ('two95','19/40','19/40')]),
        (140,24,2500,3000,[('two','9/20','9/20'),('disk','0','0'),
            ('single50','1/2','0'),('single90','9/10','0'),
            ('split31','27/40','9/40'),('split13','9/40','27/40')])]:
        for name,a,b in parameters:
            rows.append(dict(name=f'{name}_m{m}_P{P}',P=P,m=m,a=a,b=b,
                             target=target,kmax=kmax,Q=None))
    for P,m,target,kmax in [(100,12,625,800),(120,12,625,800),
                             (160,24,2500,3000),(180,24,2500,3000)]:
        rows.append(dict(name=f'two_m{m}_P{P}',P=P,m=m,a='9/20',b='9/20',
                         target=target,kmax=kmax,Q=None))
    rows.append(dict(name='two_m24_P140_Q280',P=140,m=24,a='9/20',b='9/20',
                     target=2500,kmax=3000,Q=280))
    return rows


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--output-dir',type=Path,default=Path(__file__).parent/'replay')
    parser.add_argument('--case',help='Run only this named specification.')
    args=parser.parse_args()
    rows=[r for r in specifications() if args.case is None or r['name']==args.case]
    if not rows: raise ValueError('Unknown case name.')
    for r in rows:
        run(r['P'],r['m'],r['a'],r['b'],r['kmax'],r['target'],r['Q'],args.output_dir/r['name'])
