"""Rebuild the figures and tables in a fresh directory and check the numerical data."""
import csv
import os
from pathlib import Path
import shutil
import subprocess
import sys
import numpy as np

root = Path(__file__).resolve().parent
out = Path(sys.argv[1] if len(sys.argv) > 1 else 'run').resolve()
if out.exists():
    sys.exit(f'{out} exists. Supply a new output directory as the first argument.')
shutil.copytree(root / 'src', out)
env = dict(os.environ, OPENBLAS_NUM_THREADS='1', MPLBACKEND='Agg')
env.setdefault('OMP_NUM_THREADS', '4')
env.pop('PYTHONOPTIMIZE', None)

def invoke(command, source=None, target=None):
    print(' '.join(command), flush=True)
    from contextlib import ExitStack
    with ExitStack() as stack:
        def stream(name, mode):
            return stack.enter_context((out / name).open(mode)) if name else None
        subprocess.run(command, cwd=out, check=True, env=env,
                       stdin=stream(source, 'rb'), stdout=stream(target, 'wb'))

for task in ['diagram', 'experiment', 'block', 'check', 'crosscheck', 'tone', 'finite', 'weights']:
    invoke([sys.executable, task+'.py'], target='enumeration.txt' if task=='finite' else None)
invoke(['g++','-std=c++17','-O3','-fopenmp','stress.cpp','-o','stress'])
invoke(['./stress'], 'weights.txt', 'stress.csv')
for task in ['gain', 'audit', 'limits']:
    invoke([sys.executable, task+'.py'], target=None if task=='gain' else task+'.txt')

for ref in sorted((root / 'reference').iterdir()):
    if ref.suffix not in ('.csv','.txt'):
        continue
    new = out / ref.name
    if ref.read_bytes() == new.read_bytes():
        print(ref.name, 'identical')
        continue
    if ref.name in ('audit.txt','limits.txt'):
        if new.read_text().splitlines()!=ref.read_text().splitlines():
            raise ValueError(ref.name)
    else:
        def rows(path):
            with path.open() as f:
                return list(csv.reader(f)) if path.suffix=='.csv' else [l.split() for l in f]
        for a,b in zip(rows(ref),rows(new),strict=True):
            for x,y in zip(a,b,strict=True):
                if x!=y:
                    np.testing.assert_allclose(float(x),float(y),rtol=1e-8,atol=1e-10,err_msg=ref.name)
    print(ref.name, 'matches within tolerance')
for name in ('model', 'performance', 'blocks', 'robust'):
    if not (out/(name+'.pdf')).read_bytes().startswith(b'%PDF-'):
        raise ValueError(name)
print('Reproduction complete in',out)
