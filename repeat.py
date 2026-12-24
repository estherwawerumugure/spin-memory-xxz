"""Independent strong-field replication with dense sampling inside both windows."""
from pathlib import Path
import sys
import numpy as np
from spinmemory.chain import Sector,field
from simulate import writer
from analyze import infer,seed_window

def run(out):
    times=np.r_[np.linspace(5,10,101),np.linspace(40,80,801)]
    sec=Sector(12)
    f,t=writer(out,'repeat','seed metric early0 late0 change0 early1 late1 change1 contrast')
    names=('entropy','config','number','memory','variance','renyi2')
    all_samples={k:[] for k in names}
    for seed in range(600,648):
        obs=[sec.dynamics(7*field(12,seed),d,times)[1] for d in (0,1)]
        for k in names:
            a,b=[seed_window(times,z[k]) for z in obs]
            diff=b[2]-a[2]
            all_samples[k].append([*a,*b,diff])
            t.writerow([seed,k,*a,*b,diff])
        print(seed,flush=True)
    f.close()
    f,t=writer(out,'repeat_summary','metric early0 late0 change0 early1 late1 change1 mean low high median positive')
    for k,v in all_samples.items():
        y=np.array(v)
        t.writerow([k,*y[:,:6].mean(0),*infer(y[:,6])])
    f.close()
if __name__=='__main__':
    run(Path(sys.argv[1] if len(sys.argv)>1 else 'results'))
