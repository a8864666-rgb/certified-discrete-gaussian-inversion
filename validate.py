"""Correctness checks and regression grid; deliberately no timing claims."""
from pathlib import Path
from fractions import Fraction as Q
import json
from flint import arb,ctx
from solver import solve,seed,normalized_H,tail_bounds,a

HERE=Path(__file__).resolve().parent


def exact_formula_checks():
    count=0
    ctx.prec=512
    for r in (Q(1,4),Q(1,3),Q(3,4)):
        for d in (Q(1,8192),Q(1,2**32)):
            for u,v in ((Q(0),Q(0)),(Q(-31),Q(255)),(Q(7,3),Q(-128))):
                t0,s0,_=seed(r)
                t,s=t0+d*u,s0+d*v
                H=normalized_H(r,d,u,v,3,tail_bounds(3))
                ns=list(range(-3,5))
                w={n:t**n*(d*s)**(n*(n-1)//2) for n in ns}
                exact=[sum((n-r)*w[n] for n in ns)/d,
                       (sum(n*(n-1)*w[n] for n in ns)/d-sum(w.values()))/d]
                assert all(H[i].contains(a(exact[i])) for i in range(2))
                count+=1
    return count


def forward_check(row):
    ctx.prec=max(1024,row['working_bits']+64)
    t,s=[arb(row['enclosures'][k]) for k in ('t','s')]
    assert t > a(Q(1,4)) and t < 4 and s > a(Q(1,8)) and s < 1
    r,d=Q(row['r']),Q(row['delta'])
    K=row['pairs']+2
    k=K+1;T=k*(k+1)//2;dm=a(Q(1,8192))
    M=[5*4**k*(k+1)**j*dm**T/(1-4*2**j*dm**(k+1)) for j in range(3)]
    ns=range(-K,K+2)
    w={n:t**n*(a(d)*s)**(n*(n-1)//2) for n in ns}
    Z=sum(w.values())+arb(0,M[0].abs_upper())
    mu=(sum(n*w[n] for n in ns)+arb(0,M[1].abs_upper()))/Z
    second=(sum(n*n*w[n] for n in ns)+arb(0,M[2].abs_upper()))/Z
    var=second-mu*mu
    assert mu.contains(a(r)), 'forward mean inconsistent'
    assert var.contains(a(r*(1-r)+d)), 'forward variance inconsistent'


def main():
    ref_path=HERE/'reference_enclosures.json'
    refs=json.load(open(ref_path))
    rows=[]
    for ref in refs:
        row=solve(ref['r'],Q(1,2**ref['h']),ref['bits'])
        ctx.prec=max(1024,row['working_bits']+64)
        for key,value in row['enclosures'].items():
            assert arb(value).rad() <= a(Q(1,2**row['bits']))
            assert arb(value).overlaps(arb(ref['enclosures'][key])), 'reference mismatch'
        forward_check(row)
        row['reference_overlap']=True
        row['forward_moment_consistency']=True
        rows.append(row)
    regressions=len(rows)
    for r in (Q(1,4),Q(123456789,345678901),Q(3,4)):
        for d in (Q(1,8192),Q(1,2**8192),Q(1,8192)*Q(1000002,1000003)):
            for b in (64,512):
                row=solve(r,d,b)
                forward_check(row)
                row['forward_moment_consistency']=True
                rows.append(row)
    row=solve(Q(1,3),Q(1,8192),1024)
    forward_check(row)
    row['forward_moment_consistency']=True
    rows.append(row)
    checks=exact_formula_checks()
    summary=dict(all_pass=True,cases=len(rows),regression_cases=regressions,
                 stress_cases=len(rows)-regressions,reference_overlaps=regressions,
                 exact_rational_formula_checks=checks,
                 forward_moment_consistency_checks=len(rows),
                 zero_step_cases=sum(x['accepted_steps']==0 for x in rows),
                 max_accepted_steps=max(x['accepted_steps'] for x in rows),
                 all_within_step_cap=all(x['accepted_steps']<=x['step_cap'] for x in rows),
                 working_bits=sorted(set(x['working_bits'] for x in rows)),
                 max_map_precision_doublings=max(x['map_precision_doublings'] for x in rows),
                 max_output_precision_doublings=max(x['output_precision_doublings'] for x in rows),
                 pairs=sorted(set(x['pairs'] for x in rows)))
    json.dump(dict(summary=summary,results=rows),open(HERE/'results.json','w'),indent=2)
    print(json.dumps(summary,indent=2))


if __name__=='__main__':main()
