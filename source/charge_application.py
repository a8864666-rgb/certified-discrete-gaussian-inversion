"""Model-based single-electron charge calibration; all data are synthetic.
Orthodox equilibrium charging energy Ec*(n-ng)^2, constant temperature,
known Ec, and negligible quantum/environmental corrections are assumed.
"""
from fractions import Fraction as Q
from pathlib import Path
import json,csv
from flint import arb,ctx
from application_common import a,dump,ends,number,distribution,inflate
from uncertain_inputs import enclose

ROOT=Path(__file__).resolve().parents[1]

def physical_intervals(result,m,eta):
    ctx.prec=400
    mm=arb(result['enclosures']['m']);bb=arb(result['enclosures']['beta'])
    theta=1/mm;ng=bb/(2*mm)
    assert mm.contains(a(m)) and theta.contains(a(1/Q(m)))
    assert ng.contains(a((Q(m)+Q(eta))/(2*Q(m))))
    return {'m':dump(mm),'temperature_over_Ec_kelvin_scale':dump(theta),
            'gate_charge':dump(ng),'temperature_relative_radius':number(theta.rad()/a(1/Q(m))),
            'gate_charge_radius':number(ng.rad())}

def main():
    rows=[]
    e=Q('1.602176634e-19');kb=Q('1.380649e-23');C=Q('955.9e-18')
    EcK=e*e/(2*C*kb)
    configurations=[(Q(m),eta,'dimensionless sweep') for m in (6,10,18,30) for eta in (Q(-1,2),Q(0),Q(1,2))]
    configurations.extend((EcK/T,Q(0),'published model scale, T='+str(T)+' K') for T in (Q(1,5),Q(1,20)))
    for m,eta,scenario in configurations:
            ctx.prec=448
            t=a(eta).exp();eps=a(-2*m).exp()
            dist=distribution(t,eps,bits=360)
            r,d=dist['mean'],dist['gap'];rlo,rhi=ends(r);dlo,dhi=ends(d)
            assert Q(1,4)<rlo<rhi<Q(3,4) and 0<dlo<dhi<Q(1,8192)
            exact=enclose(rlo,rhi,dlo,dhi,bits=160)
            precise=physical_intervals(exact,m,eta)
            # Explicit deterministic input-error experiment, not measured errors.
            dr=Q(1,1<<30);dd=(dlo+dhi)/2*Q(1,1<<20)
            noisy=enclose(rlo-dr,rhi+dr,dlo-dd,dhi+dd,bits=128)
            noisy_phys=physical_intervals(noisy,m,eta)
            ctx.prec=448
            pout=(dist['Z']-dist['weights'][0]-dist['weights'][1])/dist['Z']
            # Avoid cancellation in the rare-state probability as well.
            pout=inflate(sum(w for n,w in dist['weights'].items() if n not in (0,1)),dist['tails'][0])/dist['Z']
            N95=a(Q(1,20)).log()/(-pout).log1p()
            # A sufficient, conservative i.i.d. sample-size plan for a joint
            # mean/gap error event. Union-Chebyshev needs no independence
            # between the two statistics, only independent charge draws.
            varN=dist['second']-r*r
            EG2=inflate(sum((n*(n-1))**2*w for n,w in dist['weights'].items()),dist['tails'][4])/dist['Z']
            varG=EG2-d*d;practical_dr=Q(1,1000);practical_eps=Q(1,10)
            Nr=41*varN/a(practical_dr)**2
            Nd=41*varG/(a(practical_eps)*d)**2
            nplan=max(ends(Nr)[1],ends(Nd)[1]).__ceil__()+1
            fail_bound=varN/(a(nplan)*a(practical_dr)**2)+varG/(a(nplan)*(a(practical_eps)*d)**2)
            assert fail_bound<a(Q(1,20))
            try:
                practical=enclose(rlo-practical_dr,rhi+practical_dr,
                    dlo/(1+practical_eps),dhi/(1-practical_eps),bits=128)
            except ValueError:
                practical_result={'status':'uncertainty rectangle leaves certified domain'}
            else:
                practical_result={'status':'certified','physical_enclosures':physical_intervals(practical,m,eta)}
            # A two-state fit cannot identify both m and ng: all m>0 with
            # ng=(1+logit(r)/m)/2 have the same two-state mean and variance.
            rc=(rlo+rhi)/2
            logit=(a(rc)/(1-a(rc))).log()
            alternatives=[{'m':v,'two_state_gate':dump((1+logit/v)/2)} for v in (6,10,18,30)]
            rows.append({'true_m':str(m),'true_eta':str(eta),'true_gate':str((Q(m)+eta)/(2*m)),
                'scenario':scenario,
                'true_normalized_temperature':str(Q(1,m)),'r':dump(r),'delta':dump(d),
                'precise_recovery':precise,'noisy_recovery':noisy_phys,
                'mean_error_halfwidth':str(dr),'gap_relative_error_halfwidth':'1/1048576',
                'rare_charge_probability':dump(pout),'iid_N95_at_least_one_rare_charge':dump(N95),
                'iid_N95_midpoint':number(N95),'two_state_ambiguity_examples':alternatives})
            rows[-1].update({'iid_joint_95_sufficient_sample_plan':str(nplan),
                'joint_failure_probability_bound':dump(fail_bound),
                'practical_mean_error_halfwidth':str(practical_dr),
                'practical_gap_relative_error':'1/10','practical_uncertainty_result':practical_result})
            print('charge',m,eta,'passed',flush=True)
    # Published device capacitances provide a scale only, not raw data for fitting.
    ctx.prec=200
    provenance={'capacitance_scale_F':str(C),'Ec_over_kB_kelvin':str(EcK),
        'Ec_over_kB_kelvin_approx':float(EcK),'published_fit_temperature_K':20,
        'published_fit_m_approx':float(EcK/20),
        'paper_simulation_temperatures_K':['0.2','0.05'],
        'interpretation':'Koenig et al. 2008 fitted capacitances and two temperatures from their model simulations define two synthetic parameter cases here. Their ~20K transport data are outside this near-boundary regime; no empirical refit or new charge-variance measurement was performed.'}
    (ROOT/'results/charge.json').write_text(json.dumps({'kind':'synthetic forward-inverse calibration under stated equilibrium model',
        'physical_limitations':['known charging energy','resolved charge-state moments','thermal equilibrium','negligible quantum and environmental corrections','effective independent sample count differs from time-correlated event count'],
        'published_scale_check':provenance,'cases':rows},indent=2))
    with (ROOT/'results/charge.csv').open('w',newline='') as f:
        fields=['true_m','true_eta','true_gate','true_normalized_temperature','iid_N95_midpoint']
        w=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore');w.writeheader();w.writerows(rows)
    print('Charge calibration cases passed:',len(rows),flush=True)

if __name__=='__main__':main()
