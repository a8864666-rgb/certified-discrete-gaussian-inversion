"""Rebuild all reported research outputs. Run from any working directory."""
from pathlib import Path
import subprocess,sys,json
HERE=Path(__file__).resolve().parent
if not __debug__:raise RuntimeError('Certificate verification requires assertions enabled; do not use python -O.')
for name in ('sensitivity_certificate','precision_graph','endpoint_cover','uncertain_inputs',
             'benchmark_extension','audit_extensions','preset_solver','endpoint_validation','boundary_tests'):
    print('Running',name,flush=True)
    subprocess.run([sys.executable,str(HERE/(name+'.py'))],check=True)
data=json.loads((HERE.parent/'results/map_precision.json').read_text())['results'][-1]
assert data['bits']==1024 and data['pairs']==12 and data['weighted_width_coefficient']==20037
print('All research checks passed; timings regenerated and may differ.',flush=True)
