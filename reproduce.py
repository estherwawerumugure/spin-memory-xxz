"""Run the whole workflow separately from the bundled data."""
import os
import subprocess
import sys
from pathlib import Path
if __name__=='__main__':
    folder=Path('reproduced')
    if folder.exists() and any(folder.iterdir()):
        raise SystemExit('Move the previous reproduced directory first.')
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MPLBACKEND='Agg')
    def run(*args):
        subprocess.run([sys.executable,*args],check=True,env=env)
    run('-m','unittest','discover','-v')
    for stage in ('simulate','analyze','quadrature','repeat','audit','report','manifest'):
        run(stage+'.py',str(folder))
