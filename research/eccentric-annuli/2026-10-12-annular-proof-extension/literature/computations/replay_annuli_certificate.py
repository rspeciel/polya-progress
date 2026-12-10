#!/usr/bin/env python3
"""Independently check the published FLPS annuli rectangle certificate.

Requires python-flint==0.6.0. No Mathematica code is executed or translated.
The source certificate is used only as proposed rational boxes and integer
upper counts. Every count is re-enclosed with Arb, and all box containment,
strict Weyl margins, cap updates, and coverage endpoints use Fraction.

This checks the finite numerical part, assuming the analytic Bessel phase
majorant in FLPS Lemma 5.2. It does not reprove that analytic lemma.
"""
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
import re
import sys
import time

import flint
from flint import arb, ctx, fmpq

HERE = Path(__file__).resolve().parent
ctx.prec = 128


def ball(q):
    q = Q(q)
    return arb(fmpq(q.numerator, q.denominator))


def upper_floor(x):
    """Exact integer floor of an outward-rounded upper endpoint."""
    y = x.upper().floor()
    if not y.is_exact():
        raise ArithmeticError("Non-exact floor of Arb upper endpoint")
    return int(y.fmpz())


def g(t, m, pi):
    """Ball enclosure of G_t(m); t is an exact nonnegative rational."""
    if m >= t:
        return arb(0)
    tb = ball(t)
    # Exact rational radicand prevents avoidable interval cancellation.
    return (ball(t*t-m*m).sqrt() - m*(ball(Q(m)/t)).acos()) / pi


def upper_count(lam, mu, gs, pi):
    """Certified upper bound on 2 T(G_lam-F_mu,0,floor(lam)+1)."""
    total = 0
    for m, gm in enumerate(gs):
        p = upper_floor(gm + arb(1)/4)
        if m < mu:
            d = ball(mu*mu-m*m)
            h = ball(3*mu*mu+2*m*m)/(24*pi*d*d.sqrt())
            p = min(p, upper_floor(gm-g(mu,m,pi)+h))
        if p < 0:
            raise ArithmeticError("Negative majorant floor")
        total += p if m == 0 else 2*p
    return total


def parse():
    raw = (HERE/'allcolumns.txt').read_text()
    parts = re.split(r'(?m)^COLUMN (\d+)\s*$', raw)
    columns = []
    for i in range(1,len(parts),2):
        k, body = int(parts[i]), parts[i+1]
        lam = Q(re.search(r'(?m)^λ.*?=\s*(\S+)',body).group(1))
        cap = Q(re.search(r'(?m)^ζ.*?=\s*(\S+)',body).group(1))
        last = int(re.search(r'(?m)^X_k =\s*(\d+)',body).group(1))
        rows = []
        for line in body.splitlines():
            if re.match(r'^\d+\s',line):
                fields = line.split()
                row = {'j':int(fields[0]), 'mu':Q(fields[1])}
                if fields[2]=='above':
                    row.update(p=None)
                else:
                    row.update(p=int(fields[2]),temp=Q(fields[3]),left=Q(fields[4]))
                rows.append(row)
        assert len(rows)==last+1
        assert [r['j'] for r in rows]==list(range(last+1))
        columns.append({'k':k,'lambda':lam,'cap':cap,'rows':rows})
    assert [c['k'] for c in columns]==list(range(len(columns)))
    summary=[]
    for line in (HERE/'columnsummary.txt').read_text().splitlines():
        if re.match(r'^\d+\s',line):
            fields=[s.strip() for s in line.split('\t')]
            summary.append(fields)
    assert len(summary)==len(columns)+1
    for c,fields in zip(columns,summary):
        assert int(fields[0])==c['k']
        assert Q(fields[1])==c['lambda']
        assert Q(fields[2])==c['cap']
        assert int(fields[3])==len(c['rows'])-1
        assert fields[4]==('above ΛM_{comp}' if c['rows'][-1]['p'] is None else 'zero count')
    assert int(summary[-1][0])==227 and Q(summary[-1][1])==Q(179,82)
    return columns


def verify_analytic_constants(pi):
    """Arithmetic constants for the report's unbounded-region coverage."""
    plo, phi = Q(333,106), Q(22,7)
    assert ball(plo)<pi<ball(phi)
    r=Q(22,25)
    weights=[[Q(1)], [Q(3,8),Q(5,8)], [Q(1,4),Q(1,4),Q(1,2)],
             [Q(1,6),Q(1,6),Q(1,5),Q(7,15)]]
    cylinder_lower_bounds=[]
    for tau in weights:
        j=len(tau)
        assert sum(tau)==1
        lower=sum((n+1)**2*t for n,t in enumerate(tau))*plo**2*r*(1+r)**2 \
              -16*sum(1/t for t in tau)-4*j*(1-r*r)
        assert lower>0
        cylinder_lower_bounds.append(str(lower))
    assert Q(1331,1250)>1  # Squared ratio of the two thin-annulus cutoffs.
    assert Q(952,75)>4*phi and Q(396,25)>4*phi
    assert arb(3).sqrt()/(2*pi)-arb(1)/6>arb(1)/10
    thick_margin=2*pi/5-(1/(3*pi)+arb(1)/4+1/(15*pi.sqrt()))
    thin_margin=(3-2*arb(2).sqrt())*pi/2 \
                -(1/(3*pi)+(2-arb(2).sqrt())/8+1/(15*pi.sqrt()))
    assert thick_margin>0 and thin_margin>0
    return {'pi_bounds':[str(plo),str(phi)],
            'cylinder_Sj_r_22_over_25_rational_lower_bounds':cylinder_lower_bounds,
            'high_frequency_thick_margin_ball':str(thick_margin),
            'high_frequency_thin_margin_ball':str(thin_margin),
            'coverage_endpoint_q_values':['952/75','396/25']}


def main():
    start = time.monotonic()
    columns = parse()
    assert len(columns)==227
    assert columns[0]['lambda']==150
    mu_cap = None
    count_checks = boxes = zero_triangles = overestimates = 0
    maximum_overestimate = 0
    minmargin = None
    margin_location = None
    pi = arb.pi()
    analytic_constants=verify_analytic_constants(pi)
    column_results=[]
    for c in columns:
        k,lam,rows=c['k'],c['lambda'],c['rows']
        cap = Q(22,25)*lam
        if mu_cap is not None:
            cap=min(cap,mu_cap)
        assert cap==c['cap'], (k,'incorrect cap')
        assert rows[0]['mu']==0
        assert all(a['mu']<b['mu'] for a,b in zip(rows,rows[1:]))
        left = max(r['left'] for r in rows if r['p'] is not None)
        assert 0<left<lam
        if k+1<len(columns):
            assert columns[k+1]['lambda']==left
        gs=[g(lam,m,pi) for m in range(lam.numerator//lam.denominator+1)]
        local_checks=0
        for j,row in enumerate(rows):
            if row['p'] is None:
                assert j==len(rows)-1
                assert row['mu']>cap
                continue
            assert 0<=row['mu']<lam
            p=upper_count(lam,row['mu'],gs,pi)
            assert p<=row['p'], (k,j,'count exceeds source claim',p,row['p'])
            count_checks+=1
            local_checks+=1
            if p<row['p']:
                overestimates+=1
                maximum_overestimate=max(maximum_overestimate,row['p']-p)
            if row['p']==0:
                assert j==len(rows)-1
                mu_cap = row['mu'] if mu_cap is None else min(mu_cap,row['mu'])
                zero_triangles+=1
            else:
                assert j+1<len(rows)
                # This is the *whole final rectangle's* minimum Weyl margin.
                margin=(left*left-rows[j+1]['mu']**2)/4-row['p']
                assert margin>0,(k,j,'nonpositive box margin',str(margin))
                boxes+=1
                if minmargin is None or margin<minmargin:
                    minmargin,margin_location=margin,[k,j]
        assert rows[-1]['p'] is None or rows[-1]['p']==0
        column_results.append({'column':k,'right':str(lam),'left':str(left),
                               'cap_at_right':str(cap),'count_checks':local_checks,
                               'terminal':'above' if rows[-1]['p'] is None else 'zero'})
        if k%25==0:
            print(f'checked column {k}: {count_checks} counts, {boxes} strict boxes',flush=True)
    assert left==Q(179,82)<Q(5,2)
    assert count_checks==8473
    result={
        'status':'PASS',
        'scope':'Independent Arb replay of published finite certificate; analytic Bessel majorant assumed',
        'python':sys.version.split()[0], 'python_flint':flint.__version__,
        'arb_precision_bits':ctx.prec,
        'analytic_arithmetic_checks':analytic_constants,
        'columns':len(columns),'count_enclosures':count_checks,
        'strict_rectangles':boxes,'zero_triangles':zero_triangles,
        'source_counts_larger_than_replayed_upper_count':overestimates,
        'maximum_source_overestimate':maximum_overestimate,
        'minimum_exact_rectangle_margin':str(minmargin),
        'minimum_margin_approximate':float(minmargin),
        'minimum_margin_location_column_row':margin_location,
        'initial_lambda':'150','final_lambda':str(left),'target_lower_lambda':'5/2',
        'target_region':'5/2 <= lambda <= 150; 0 <= mu <= 22*lambda/25',
        'data_sha256':sha256((HERE/'allcolumns.txt').read_bytes()).hexdigest(),
        'summary_data_sha256':sha256((HERE/'columnsummary.txt').read_bytes()).hexdigest(),
        'script_sha256':sha256(Path(__file__).read_bytes()).hexdigest(),
        'elapsed_seconds':round(time.monotonic()-start,3),
        'column_results':column_results,
    }
    (HERE/'replay_receipt.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='column_results'},indent=2))


if __name__=='__main__':
    main()
