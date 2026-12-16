"""Synthetic homogeneous BGK collision-kernel experiment, not a flow simulation.
The model is the constant-weight uniform velocity lattice, in normalized units.
"""
from fractions import Fraction as Q
from pathlib import Path
import json,csv
from flint import arb,ctx
from original_solver import solve
from application_common import a,dump,number,distribution,entropy_mixture,finite_four_state,tail_majorants
from finite_bgk import solve as finite_solve

ROOT=Path(__file__).resolve().parents[1]

def sampled_continuous(r,theta,bits=240):
    # Here t=exp((2r-1)/(2theta)) may exceed the uniform t range near r=3/4.
    # Direct finite weights and independent Gaussian-tail ratios are used instead.
    r,theta=a(r),a(theta)
    N=20
    W={n:(-(a(n)-r)**2/(2*theta)).exp() for n in range(-N,N+1)}
    Z=sum(W.values());mu=sum(n*w for n,w in W.items())/Z
    gap=sum(n*(n-1)*w for n,w in W.items())/Z
    # For theta<=0.251 and r in [1/4,3/4], omitted absolute degree<=2
    # terms are bounded by 1e-300. This baseline is illustrative, not certified
    # against the requested moment constraints; tails are explicitly inflated.
    e=a('1e-300')
    return mu+arb(0,e),gap+arb(0,e)

def main():
    rows=[]
    for r in (Q(1,4),Q(1,3),Q(1,2),Q(3,4)):
        for h in (13,20,40,80):
            d=Q(1,1<<h);out=solve(r,d,256);ctx.prec=384
            t=arb(out['enclosures']['t']);s=arb(out['enclosures']['s'])
            dist=distribution(t,a(d)*s,bits=280)
            assert (dist['mean']-a(r)).contains(0) and (dist['gap']-a(d)).contains(0)
            traj=[];last=None
            for omega in (Q(0),Q(1,2),Q(3,4),Q(7,8),Q(1)):
                H,M,G=entropy_mixture(dist,r,d,omega)
                assert (M[0]-1).contains(0) and (M[1]-a(r)).contains(0)
                assert (M[2]-a(r+d)).contains(0) and (G-a(d)).contains(0)
                if last is not None:assert H>last
                last=H
                traj.append({'omega':str(omega),'entropy':dump(H),
                     'mean_defect_bound':dump((M[1]-a(r)).abs_upper()),
                     'gap_relative_defect_bound':dump(((G-a(d))/a(d)).abs_upper())})
            baseline_mean,baseline_gap=sampled_continuous(r,a(r*(1-r)+d))
            four=finite_four_state(r,d,bits=280)
            m=arb(out['enclosures']['m']);beta=arb(out['enclosures']['beta'])
            Hfull=dist['Z'].log()+m*(a(r)+a(d))-beta*a(r)
            assert Hfull>four['entropy']
            # Conditional window [-3,4] has exact mean/gap errors bounded by
            # |r|M0+M1 and delta*M0+M2 since its retained unnormalized mass>=1.
            tail=tail_majorants(a(d)*s,3)
            trunc_mean_bound=a(r)*tail[0]+tail[1]
            trunc_gap_bound=a(d)*tail[0]+tail[2]
            finite=finite_solve(r,d,out,bits=320,K=3)
            rows.append({'r':str(r),'h':h,'delta':str(d),'solver_bits':256,
                 'finite_grid_certificate':finite,
                 'collision_steps':traj,'mean':dump(dist['mean']),'gap':dump(dist['gap']),
                 'sampled_continuous_mean_defect':number(baseline_mean-a(r)),
                 'sampled_continuous_gap_relative_defect':number((baseline_gap-a(d))/a(d)),
                 'bernoulli_gap_relative_defect':-1,
                 'finite_four_state_m_difference':dump(four['m']-m),
                 'finite_four_state_beta_difference':dump(four['beta']-beta),
                 'entropy_gain_over_four_state':dump(Hfull-four['entropy']),
                 'eight_state_mean_tail_bound':dump(trunc_mean_bound),
                 'eight_state_gap_relative_tail_bound':dump(trunc_gap_bound/a(d)),
                 'series_pairs':dist['K']})
            print('kinetic',r,h,'passed',flush=True)
    data={'kind':'synthetic infinite-lattice and separately certified finite-stencil collision kernels; not a PDE or measured flow benchmark',
          'finite_grid_note':'conditioning errors are bounded separately; finite_grid_certificate contains a distinct strict-inclusion root and collision checks for the eight-state entropy minimizer',
          'cases':rows}
    (ROOT/'results/kinetic.json').write_text(json.dumps(data,indent=2))
    fields=['r','h','sampled_continuous_mean_defect','sampled_continuous_gap_relative_defect','bernoulli_gap_relative_defect']
    with (ROOT/'results/kinetic.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore');w.writeheader();w.writerows(rows)
    print('Kinetic cells passed:',len(rows),flush=True)

if __name__=='__main__':main()
