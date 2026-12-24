"""Inspect archived spin states or run a new paired quench."""
import argparse
from pathlib import Path
import numpy as np
from .chain import Sector,field

def main():
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest='task',required=True)
    view=sub.add_parser('view',help='Visualize magnetization and charge probabilities')
    view.add_argument('--seed',type=int,choices=range(100,124),default=101)
    view.add_argument('--W',type=float,choices=[.75,3,7],default=3)
    view.add_argument('--root',type=Path,default=Path('results'))
    view.add_argument('--output',type=Path)
    calc=sub.add_parser('solve',help='Perform a fresh paired calculation')
    calc.add_argument('--length',type=int,choices=[4,6,8,10,12],default=10)
    calc.add_argument('--seed',type=int,default=905)
    calc.add_argument('--W',type=float,default=5.)
    calc.add_argument('--stop',type=float,default=80.)
    calc.add_argument('--output',type=Path)
    args=p.parse_args()
    if args.task=='solve':
        if args.stop<=0 or args.W<0:
            p.error('Use positive stop and nonnegative W')
        import csv
        m=Sector(args.length)
        times=np.linspace(0,args.stop,401)
        rows=[]
        for d in [0,1]:
            _,r,c=m.dynamics(args.W*field(m.L,args.seed),d,times)
            print('Delta',d,'final entropy',r['entropy'][-1],'final memory',r['memory'][-1])
            rows.extend((d,t,*values) for t,*values in zip(times,*(r[k] for k in ['entropy','config','number','memory'])))
        if args.output:
            with args.output.open('x',newline='') as f:
                writer=csv.writer(f)
                writer.writerow('delta time entropy config number memory'.split())
                writer.writerows(rows)
        return
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(2,2,figsize=(11,7),layout='constrained')
    for d in [0,1]:
        path=args.root/'states'/f's{args.seed}_W{args.W:g}_D{d}.npz'
        with np.load(path) as f:
            for j,(name,cmap,lo,hi) in enumerate([('local','RdBu_r',-.5,.5),('charges','viridis',0,1)]):
                ax=axes[j,d]
                im=ax.pcolormesh(f['times'][1:],np.arange(f[name].shape[1]),f[name][1:].T,
                                 shading='nearest',cmap=cmap,vmin=lo,vmax=hi)
                ax.set_xscale('log')
                ax.set(xlabel='Time',ylabel='Site' if j==0 else 'Left particle number')
                ax.set_title(('Free' if d==0 else 'Interacting')+'   /   '+('Local spin' if j==0 else 'Sector probabilities'))
                fig.colorbar(im,ax=ax)
    fig.suptitle(f'Seed {args.seed}    •    W = {args.W:g}    •    12 sites')
    if args.output:
        fig.savefig(args.output,dpi=155)
    else:
        plt.show()
    plt.close(fig)
if __name__=='__main__':
    main()
