"""Separate data-encoding loss from arithmetic certification near the boundary."""
from fractions import Fraction as Q
from pathlib import Path
import json

def main():
    rows=[]
    for r in (Q(1,4),Q(1,3),Q(1,2),Q(3,4)):
        for h in (13,20,40,60,80):
            d=Q(1,1<<h);theta=r*(1-r)+d
            # Same moments, two storage/accumulation choices. No recovery of
            # information discarded by rounded ordinary moments is claimed.
            naive=float(theta)-float(r)*(1-float(r))
            factorial=2*float(d/4)+2*float(d/4)
            assert factorial==float(d)
            rows.append({'r':str(r),'h':h,'true_gap':float(d),'gap_from_float_variance':naive,
                         'gap_from_positive_factorial_sum':factorial,
                         'ordinary_gap_relative_error':(naive-float(d))/float(d),
                         'ordinary_gap_nonpositive':naive<=0})
    root=Path(__file__).resolve().parents[1]
    (root/'results/observability.json').write_text(json.dumps({'kind':'synthetic binary64 moment-encoding example','cases':rows},indent=2))
    print('Moment encoding cases:',len(rows),flush=True)
if __name__=='__main__':main()
