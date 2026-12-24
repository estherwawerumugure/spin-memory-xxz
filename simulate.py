"""Generate full 12-site state histories and matched smaller-chain observables."""
from pathlib import Path
import csv,sys
import numpy as np
from spinmemory.chain import Sector,field,free_reference

METRICS=['memory','entropy','number','config','renyi2','variance','return_prob']
STRENGTHS=(.75,3.,7.)
TIMES=np.r_[0.,np.geomspace(.05,80.,144)]

def writer(out,name,columns):
    f=(out/(name+'.csv')).open('w',newline='')
    w=csv.writer(f)
    w.writerow(columns.split())
    return f,w

def key(seed,w,d):
    return f's{seed}_W{w:g}_D{d}.npz'

def run(out):
    (out/'states').mkdir(exist_ok=True,parents=True)
    f,t=writer(out,'observations','L seed W delta time '+' '.join(METRICS))
    g,s=writer(out,'checks','L seed W delta norm_error energy_error ipr diagonal_memory energy free_error')
    for L in [12,10,8]:
        model=Sector(L)
        for seed in range(100,124):
            for w in STRENGTHS:
                h=w*field(L,seed)
                for d in (0,1):
                    psi,obs,checks=model.dynamics(h,d,TIMES)
                    error=''
                    if d==0:
                        ref=free_reference(h,TIMES)
                        error=max(np.max(abs(ref[k]-obs[k])) for k in ref)
                    if L==12:
                        np.savez_compressed(out/'states'/key(seed,w,d),psi=psi.astype('complex64'),
                            basis=model.states.astype('uint16'),times=TIMES,h=h,delta=d,
                            local=obs['local'],charges=obs['charges'])
                    s.writerow([L,seed,w,d,*checks.values(),error])
                    t.writerows(([L,seed,w,d,time,*values] for time,*values in zip(TIMES,*(obs[k] for k in METRICS))))
            print(L,seed,flush=True)
    f.close()
    g.close()
if __name__=='__main__':
    run(Path(sys.argv[1] if len(sys.argv)>1 else 'results'))
