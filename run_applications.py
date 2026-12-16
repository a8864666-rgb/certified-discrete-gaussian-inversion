"""Reproduce the new application studies. Plotting is a separate optional step."""
from pathlib import Path
import subprocess,sys
if not __debug__:raise RuntimeError('Application certification requires assertions enabled.')
HERE=Path(__file__).resolve().parent
for name in ('kinetic_application','verify_finite_grid','charge_application','observability_application','screen_empirical'):
    subprocess.run([sys.executable,str(HERE/(name+'.py'))],check=True)
print('All new application checks passed.',flush=True)
