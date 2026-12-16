"""Certificate-summary rejection and public-interface regression checks."""
from pathlib import Path
from copy import deepcopy
import json,subprocess,sys
from audit_extensions import verify_saved_cover
from uncertain_inputs import enclose

ROOT=Path(__file__).resolve().parents[1]
def main():
    cert=json.loads((ROOT/'results/recomputed_cover.json').read_text())
    canonical=deepcopy(cert['cover']);assert verify_saved_cover(cert,canonical)
    checks=[]
    for field,value in [('A_upper','10'),('B_upper','1/16')]:
        bad=deepcopy(cert);bad[field]=value
        try:verify_saved_cover(bad,canonical)
        except ValueError as e:
            assert str(e)=='global threshold';checks.append({'field':field,'rejected':True})
        else:raise AssertionError('invalid summary threshold accepted')
    for b in (0,-1,1.5,True):
        try:enclose('1/3','1/3','1/16384','1/16384',b)
        except ValueError:pass
        else:raise AssertionError('invalid bit target accepted')
    run=subprocess.run([sys.executable,'-O',str(ROOT/'source/run_all.py')],capture_output=True,text=True)
    assert run.returncode!=0 and 'assertions enabled' in run.stderr
    out={'global_summary_threshold_cases':checks,'uncertain_input_invalid_bits_rejected':4,
         'optimized_python_verification_refused':True}
    (ROOT/'audit_results/interface_checks.json').write_text(json.dumps(out,indent=2))
    print(json.dumps(out),flush=True)
if __name__=='__main__':main()
