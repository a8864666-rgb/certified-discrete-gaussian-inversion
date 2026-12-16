from fractions import Fraction as Q
import json
from pathlib import Path

d=Q(1,8192)
checks=[
    ('normalized_selfmap',Q(10)+Q(32,16),Q(32)),
    ('fattened_t_lower',Q(1,4),Q(1,3)-64*d),
    ('fattened_s_lower',Q(1,8),Q(3,14)-512*d),
    ('fattened_t_upper',3+64*d,Q(4)),
    ('fattened_s_upper',Q(1,2)+512*d,Q(1)),
    ('accepted_step_cap',144*d*(Q(32,256)+Q(16,15*4096)),Q(1)),
    ('output_error_margin',Q(36,144),Q(1)),
]
rows=[]
for name,left,right in checks:
    assert left<right
    rows.append(dict(name=name,left=str(left),right=str(right),strict=True))
Path(__file__).with_name('finite_constants.json').write_text(json.dumps(rows,indent=2))
print('Exact finite-precision constants:',len(rows))
