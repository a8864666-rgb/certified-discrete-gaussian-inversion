"""Meaningful boundary and domain checks for the preset solver (stdlib only)."""
from pathlib import Path
from fractions import Fraction as Q
import json
from preset_solver import solve

def main():
    rows=[]
    for r in ('1/4','1/2','3/4'):
        for h in (13,2048):
            out=solve(r,Q(1,1<<h),1)
            assert all(Q(hi)-Q(lo)<=1 for lo,hi in out['enclosures'].values())
            rows.append({'r':r,'h':h,'bits':1,'radius_target_pass':True})
    bad=[('0','1/8192',128),('1/2','0',128),('1/2','1/4096',128),
         ('1/2','1/8192',0),('1/2','1/8192',1025),('1/2','1/8192',1.5)]
    for args in bad:
        try:solve(*args)
        except ValueError:pass
        else:raise AssertionError(args)
    result={'stdlib_only_solver':True,'low_bit_boundary_cases':rows,'invalid_inputs_rejected':len(bad)}
    (Path(__file__).resolve().parents[1]/'results/boundary_tests.json').write_text(json.dumps(result,indent=2))
    print('Boundary cases and invalid-input rejections:',len(rows),len(bad),flush=True)
if __name__=='__main__':main()
