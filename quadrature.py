"""Exact continuous linear-time averages check the sparse logarithmic grid."""
from pathlib import Path
import sys
import numpy as np
from spinmemory.chain import Sector,field
from spinmemory.windows import integrate
from simulate import TIMES,writer
from analyze import seed_window

def run(out):
    model=Sector(12)
    f,t=writer(out,'quadrature','seed delta early_exact late_exact early_grid late_grid early_dense late_dense diagonal')
    for seed in range(100,124):
        for d in (0,1):
            e,v=np.linalg.eigh(model.hamiltonian(7*field(12,seed),d).toarray())
            exact=integrate(e,v,model.initial,model.memory,[(5,10),(40,80)])
            c=v[model.initial]
            def approx(times):
                prob=abs((np.exp(-1j*times[:,None]*e)*c)@v.T)**2
                return seed_window(times,prob@model.memory,False)[:2]
            fine=np.r_[np.linspace(5,10,101),np.linspace(40,80,801)]
            t.writerow([seed,d,*exact,*approx(TIMES),*approx(fine),(v**2@c**2)@model.memory])
    f.close()
if __name__=='__main__':
    run(Path(sys.argv[1] if len(sys.argv)>1 else 'results'))
