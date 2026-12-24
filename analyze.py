"""Estimate paired changes across logarithmic windows, resampling entire seeds."""
from pathlib import Path
import csv,sys
import numpy as np
from simulate import writer,STRENGTHS,TIMES,METRICS

def read(out,name):
    return np.genfromtxt(out/(name+'.csv'),delimiter=',',names=True,
                         dtype=None,encoding='utf-8',missing_values='',filling_values=np.nan)

def choose(a,**args):
    for k,v in args.items():
        a=a[a[k]==v]
    return a

def average(times,y,start,end,log=True):
    """Time-weighted trapezoids with interpolation at bounds in chosen coordinate."""
    keep=times>0
    x=times[keep]
    if start<x.min() or end>x.max() or end<=start or np.any(np.diff(x)<=0):
        raise ValueError('Bounds must be positive and inside the time grid')
    if log:
        x=np.log(x)
        start,end=np.log([start,end])
    idx=(x>start)&(x<end)
    values=np.asarray(y)[keep]
    a,b=np.interp([start,end],x,values)
    return np.trapezoid(np.r_[a,values[idx],b],np.r_[start,x[idx],end])/(end-start)

def seed_window(times,y,log=True):
    a=average(times,y,5,10,log)
    b=average(times,y,40,80,log)
    return a,b,b-a

def infer(v):
    v=np.asarray(v,dtype=float)
    if v.ndim!=1 or len(v)<2 or not np.isfinite(v).all():
        raise ValueError('Resample a finite vector of independent seed values')
    ids=np.random.default_rng(2801).integers(len(v),size=(5000,len(v)))
    samples=v[ids].mean(1)
    return v.mean(),*np.quantile(samples,[.025,.975]),np.median(v),np.count_nonzero(v>0)

def run(out):
    a=read(out,'observations')
    f,s=writer(out,'curves','L W delta time '+' '.join(METRICS))
    g,t=writer(out,'paired','L W metric weighting seed early0 late0 change0 early1 late1 change1 contrast')
    j,k=writer(out,'effects','L W metric weighting free_change interacting_change mean low high median positive')
    for L in [8,10,12]:
        for w in STRENGTHS:
            group=choose(a,L=L,W=w)
            arrays={}
            for d in [0,1]:
                z=choose(group,delta=d)
                np.testing.assert_array_equal(z['seed'],np.repeat(np.arange(100,124),len(TIMES)))
                np.testing.assert_allclose(z['time'],np.tile(TIMES,24))
                arrays[d]={key:z[key].reshape(24,-1) for key in METRICS}
                s.writerows(([L,w,d,*r] for r in zip(TIMES,*(v.mean(0) for v in arrays[d].values()))))
            for metric in METRICS:
                for weighting in ('log','linear'):
                    values=np.array([[seed_window(TIMES,y,weighting=='log') for y in arrays[d][metric]] for d in [0,1]])
                    contrast=values[1,:,2]-values[0,:,2]
                    k.writerow([L,w,metric,weighting,*values[:,:,2].mean(1),*infer(contrast)])
                    for i in range(24):
                        t.writerow([L,w,metric,weighting,i+100,*values[0,i],*values[1,i],contrast[i]])
    f.close()
    g.close()
    j.close()
if __name__=='__main__':
    run(Path(sys.argv[1] if len(sys.argv)>1 else 'results'))
