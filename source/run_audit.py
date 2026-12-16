"""Audit entry point. --full also regenerates all original-extension experiments."""
from pathlib import Path
import argparse,subprocess,sys
if not __debug__:raise RuntimeError('Audit requires assertions enabled.')
p=argparse.ArgumentParser();p.add_argument('--full',action='store_true');a=p.parse_args()
here=Path(__file__).resolve().parent
names=(['run_all'] if a.full else [])+['independent_math_audit','deep_checks','interface_audit']
for name in names:subprocess.run([sys.executable,str(here/(name+'.py'))],check=True)
print('Independent mathematical and interface audits passed.',flush=True)
