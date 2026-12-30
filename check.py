"""Run each selected archived script in a clean process with assertions enabled."""
import os
from pathlib import Path
import subprocess
import sys

root = Path(__file__).resolve().parent
scripts = sorted((root / 'simulations').glob('*.py'))
env = dict(os.environ, OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', OMP_NUM_THREADS='1')
env.pop('PYTHONOPTIMIZE', None)
names = sys.argv[1:]
for key in names:
    if not any(key in p.stem for p in scripts):
        raise SystemExit(f'No check matches {key}')
selected = [p for p in scripts if not names or any(key in p.stem for key in names)]
if not selected:
    raise SystemExit('No checks found')
for p in selected:
    print(f'Running {p.name}', flush=True)
    subprocess.run([sys.executable, str(p)], cwd=root, env=env, check=True)
print(f'Completed {len(selected)} scripts')
