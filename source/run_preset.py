"""Standard-library-only CLI for the new preset fractional-precision solver."""
import argparse,json,sys
from preset_solver import solve
p=argparse.ArgumentParser()
p.add_argument('--r',default='1/3');p.add_argument('--delta',default='1/8192')
p.add_argument('--bits',type=int,default=128)
a=p.parse_args()
print(json.dumps(solve(a.r,a.delta,a.bits),indent=2))
