"""Audit raw state files, calculated observables, and published statistics."""
import sys
from pathlib import Path
import numpy as np
from spinmemory.chain import Sector,field
from simulate import key,TIMES,METRICS,STRENGTHS
from analyze import read,choose,infer

def audit(out):
    counts=dict(checks=432,observations=62640,curves=2610,paired=3024,effects=126,
                repeat=288,repeat_summary=6,quadrature=48)
    data={k:read(out,k) for k in counts}
    for name,size in counts.items():
        np.testing.assert_equal(len(data[name]),size)
        for field_name in data[name].dtype.names:
            if field_name!='free_error' and data[name][field_name].dtype.kind=='f':
                np.testing.assert_equal(np.isfinite(data[name][field_name]).all(),True)
    check=data['checks']
    for k in ('norm_error','energy_error','free_error'):
        x=choose(check,delta=0) if k=='free_error' else check
        np.testing.assert_array_less(x[k],1e-9)
    obs=data['observations']
    np.testing.assert_allclose(obs['config']+obs['number'],obs['entropy'],atol=1e-13)
    np.testing.assert_array_less(obs['renyi2'],obs['entropy']+1e-10)
    model=Sector(12)
    sample=np.array([0,12,57,107,144])
    for w in STRENGTHS:
        for d in (0,1):
            runs=choose(obs,L=12,W=w,delta=d)
            np.testing.assert_array_equal(runs['seed'],np.repeat(np.arange(100,124),145))
            for seed in range(100,124):
                with np.load(out/'states'/key(seed,w,d),allow_pickle=False) as f:
                    np.testing.assert_array_equal(f['basis'],model.states)
                    np.testing.assert_array_equal(f['times'],TIMES)
                    np.testing.assert_allclose(f['h'],w*field(12,seed))
                    np.testing.assert_equal(f['delta'].item(),d)
                    psi=f['psi'].astype(complex)
                    np.testing.assert_equal(psi.shape,(145,924))
                    np.testing.assert_allclose(np.sum(abs(psi)**2,1),1,atol=2e-7,rtol=0)
                    a=model.observe(psi[sample])
                    z=choose(runs,seed=seed)[sample]
                    for k in METRICS:
                        np.testing.assert_allclose(a[k],z[k],atol=1e-6,rtol=1e-6)
                    for k in ('local','charges'):
                        np.testing.assert_allclose(a[k],f[k][sample],atol=2e-7)
    for name,records in [('repeat_summary','repeat'),('effects','paired')]:
        for row in data[name]:
            a=choose(data[records],metric=row['metric'])
            if name=='effects':
                a=choose(a,L=row['L'],W=row['W'],weighting=row['weighting'])
            np.testing.assert_allclose(a['change1']-a['change0'],a['contrast'],atol=1e-12)
            np.testing.assert_allclose(infer(a['contrast']),[row[k] for k in ['mean','low','high','median','positive']],atol=1e-11)
    q=data['quadrature']
    np.testing.assert_array_less(abs(q['late_dense']-q['late_exact']),1e-5)
    print('Validated',sum(counts.values()),'table rows and 144 state histories.')

if __name__=='__main__':
    audit(Path(sys.argv[1] if len(sys.argv)>1 else 'results'))
