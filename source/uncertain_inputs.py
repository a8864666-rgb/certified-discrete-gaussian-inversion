"""Certified interval-input propagation and a constructive data-width lower bound."""
from fractions import Fraction as Q
from pathlib import Path
import json
from flint import arb,ctx
from original_solver import solve,a

def enclose(rlo,rhi,dlo,dhi,bits=128):
    if not isinstance(bits,int) or isinstance(bits,bool) or bits<1:
        raise ValueError('bits must be a positive integer')
    rlo,rhi,dlo,dhi=map(Q,(rlo,rhi,dlo,dhi))
    if not(Q(1,4)<=rlo<=rhi<=Q(3,4) and 0<dlo<=dhi<=Q(1,8192)):
        raise ValueError('uncertainty rectangle leaves the certified domain')
    rc,dc=(rlo+rhi)/2,(dlo+dhi)/2;dr,dd=(rhi-rlo)/2,(dhi-dlo)/2
    base=solve(rc,dc,bits+16)
    ctx.prec=max(base['working_bits'],bits+80)
    # Bound the larger endpoint logarithmic displacement from the central delta.
    lograd=max((a(dc)/a(dlo)).log().abs_upper(),(a(dhi)/a(dc)).log().abs_upper())/2
    widening={'t':a(17*dr+12*dd),'s':a(2*dr+2*dd),'eta':a(6*dr+4*dd),
              'm':lograd+a(5*dr+4*dd),'beta':lograd+a(11*dr+8*dd)}
    balls={k:arb(v)+arb(0,widening[k].abs_upper()) for k,v in base['enclosures'].items()}
    # Choose two admissible inputs at the same r. Any interval for the whole
    # input rectangle has diameter at least their m separation.
    lower=(a(dhi)/a(dlo)).log()/2-a(4*(dhi-dlo))
    target=a(Q(1,1<<bits))
    impossible=lower>2*target
    digit=(ctx.prec*30103)//100000+20
    out={k:v.str(digit,more=True) for k,v in balls.items()}
    assert all(arb(out[k]).contains(v) for k,v in balls.items())
    return {'inputs':list(map(str,(rlo,rhi,dlo,dhi))),'requested_radius_bits':bits,
            'enclosures':out,'all_output_radii_meet_target':all(arb(v).rad()<=target for v in out.values()),
            'm_radius_target_provably_impossible':bool(impossible),
            'm_diameter_lower_bound':lower.str(digit,more=True),
            'basis':'uniform sensitivity certificate; anchor certified by original solver'}

def main():
    d=Q(1,1<<128)
    cases=[('exact',Q(1,3),Q(1,3),d,d),
           ('narrow',Q(1,3)-Q(1,1<<220),Q(1,3)+Q(1,1<<220),d*(1-Q(1,1<<200)),d*(1+Q(1,1<<200))),
           ('data_limited',Q(1,3),Q(1,3),d*(1-Q(1,1<<40)),d*(1+Q(1,1<<40)))]
    rows=[dict(name=name,**enclose(*args,bits=128)) for name,*args in cases]
    assert rows[0]['all_output_radii_meet_target'] and rows[1]['all_output_radii_meet_target']
    assert rows[2]['m_radius_target_provably_impossible']
    path=Path(__file__).resolve().parents[1]/'results/uncertain_inputs.json'
    path.write_text(json.dumps(rows,indent=2))
    print(json.dumps([{k:r[k] for k in ('name','all_output_radii_meet_target','m_radius_target_provably_impossible')} for r in rows]),flush=True)

if __name__=='__main__':main()
