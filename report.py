"""Render the reference study. Narrative statements refer to the bundled protocol."""
from pathlib import Path
import sys
import textwrap
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.transforms import Bbox
from analyze import read,choose

navy,green,red,purple,grey='#172B3E','#4153A6','#BF4319','#007965','#5F7282'
colors=[green,red,purple]
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,
    'axes.edgecolor':'#bbc9cd','axes.grid':True,'grid.alpha':.2,'axes.axisbelow':True,
    'xtick.color':grey,'ytick.color':grey,'text.color':navy,'axes.labelcolor':navy,
    'legend.frameon':False,'legend.fontsize':8,'pdf.fonttype':42,'axes.titleweight':'bold'})

def page(pdf,out,num,name,title,lead,draw,notes):
    f=plt.figure(figsize=(8.5,11))
    def label(x,y,string,size,col=navy,bold=False):
        f.text(x,y,string,va='top',fontsize=size,color=col,weight='bold' if bold else 'normal')
    label(.08,.953,'SPIN MEMORY    /    QUANTUM DYNAMICS',9,green,True)
    label(.735,.953,'STUDY    /    0'+str(num),9,green,True)
    f.add_artist(Line2D([.08,.92],[.925,.925],color=green,lw=1))
    label(.08,.893,title,22,navy,True)
    label(.08,.835,textwrap.fill(lead,88),10.5,grey)
    axes=[f.add_axes([x,.50,.335,.225]) for x in [.123,.583]]
    draw(*axes)
    for ax in axes:
        ax.title.set_size(10)
        ax.tick_params(labelsize=8)
    for i,(head,paragraph) in enumerate(notes):
        y=.415-i*.115
        label(.08,y,head,11,green,True)
        label(.08,y-.027,textwrap.fill(paragraph,96),9.7)
    label(.08,.05,'AI-assisted numerical study    /    Closed spin chains    •    Esther’s project edition',8,grey)
    label(.846,.05,f'{num}    /    8',8,green,True)
    f.savefig(out/(name+'.png'),dpi=195,bbox_inches=Bbox.from_extents(.015,4.69,8.48,8.35))
    pdf.savefig(f)
    plt.close(f)

def run(out):
    curves=read(out,'curves')
    eff=read(out,'effects')
    check=read(out,'checks')
    repeat=read(out,'repeat')
    summary=read(out,'repeat_summary')
    quad=read(out,'quadrature')
    def contrast(a,b):
        for ax,metric,name in [(a,'memory','Staggered memory'),(b,'entropy','Half-chain entropy (nats)')]:
            for d,c in enumerate([green,red]):
                x=choose(curves,L=12,W=7,delta=d)
                ax.semilogx(x['time'][1:],x[metric][1:],c=c,label=['Free','Interacting'][d])
            for start,stop in [(5,10),(40,80)]:
                ax.axvspan(start,stop,color=grey,alpha=.12)
            ax.set(xlabel='Time in exchange units',xlim=(.05,85))
            ax.set_title(name)
            ax.legend(loc='lower left' if metric=='memory' else 'upper left')
    def local(a,b):
        for ax,d in zip((a,b),(0,1)):
            with np.load(out/'states'/f's101_W3_D{d}.npz') as z:
                ax.grid(False)
                ax.pcolormesh(z['times'][1:],np.arange(12),z['local'][1:].T,
                              vmin=-.5,vmax=.5,cmap='RdBu_r',rasterized=True,shading='nearest')
            ax.set_xscale('log')
            ax.set(xlabel='Time',ylabel='Site index')
            ax.set_title(['Free spins mapped to fermions','Interacting chain'][d])
    def sectors(a,b):
        for ax,d in zip([a,b],[0,1]):
            z=choose(curves,L=12,W=7,delta=d)
            for field,col,label in [('entropy',navy,'Total'),('number',green,'Number'),('config',red,'Within sector')]:
                ax.semilogx(z['time'][1:],z[field][1:],label=label,c=col)
            ax.set_title(['Free model','Interacting model'][d])
            ax.set(xlabel='Time',ylabel='Entropy (nats)',ylim=(-.015,.51))
            ax.legend(loc='upper left',ncol=2,columnspacing=.7,fontsize=7)
    def sizes(a,b):
        for ax,key,title in [(a,'config','Within-sector contrast'),(b,'memory','Memory contrast')]:
            for w,c in zip([.75,3,7],colors):
                s=choose(eff,metric=key,W=w,weighting='log')
                ax.plot(s['L'],s['mean'],'o-',ms=4,c=c,label=f'W = {w:g}')
                ax.fill_between(s['L'],s['low'],s['high'],color=c,alpha=.12)
            ax.axhline(0,c=grey,ls='--',lw=1)
            ax.set(xlabel='Chain length',xticks=[8,10,12],ylabel='Difference of changes')
            ax.set_title(title)
        a.legend(loc='upper left',fontsize=7)
    def replicate(a,b):
        for j,(metric,name) in enumerate([('entropy','Total'),('number','Number'),('config','Within')]):
            for offset,tab,c,label in [(-.1,choose(eff,L=12,W=7,weighting='log'),green,'First'),(.1,summary,red,'Repeat')]:
                v=choose(tab,metric=metric)[0]
                x=v['mean']
                a.errorbar(j+offset,x,yerr=[[x-v['low']],[v['high']-x]],fmt='o',c=c,capsize=3,label=label if j==0 else None)
        a.set(xticks=[0,1,2],xticklabels=['Total','Number','Within'],ylabel='Difference of changes (nats)',xlim=(-.5,2.5))
        a.axhline(0,ls='--',c=grey,lw=1)
        a.set_title('First and repeat estimates')
        a.legend(loc='upper right')
        x=choose(repeat,metric='config')['contrast']
        b.bar(np.arange(48),np.sort(x),color=purple)
        b.axhline(x.mean(),c=red,lw=1.4,label='Mean')
        b.axhline(np.median(x),c=navy,ls='--',lw=1,label='Median')
        b.legend()
        b.set(xlabel='Ordered sample index',ylabel='Within-sector contrast (nats)')
        b.set_title('48 fresh field samples')
    def clocks(a,b):
        for ax,window in zip([a,b],['early','late']):
            for k,c in [('grid',red),('dense',green)]:
                err=np.sort(abs(quad[window+'_'+k]-quad[window+'_exact']))
                ax.semilogy(np.arange(len(err)),np.maximum(err,1e-16),c=c,label='Original grid' if k=='grid' else 'Dense grid')
            ax.set(xlabel='Ordered error index',ylabel='Absolute memory error')
            ax.set_title(window.title()+' window')
            ax.legend()
    def verification(a,b):
        for n,c in zip((8,10,12),colors):
            s=choose(check,L=n,delta=0)
            a.semilogy(np.sort(s['free_error']),c=c,label=f'L = {n}')
            d=choose(check,L=n)
            b.semilogy(np.sort(d['norm_error']),c=c)
        for ax in (a,b):
            ax.set_xlabel('Ordered sample index')
        a.set_title('Free-fermion cross-check')
        b.set_title('State normalization')
        a.set_ylabel('Largest discrepancy')
        b.set_ylabel('Maximum norm-squared drift')
        a.legend()
    def caution(a,b):
        for ax,d in [(a,0),(b,1)]:
            for w,c in zip([.75,3,7],colors):
                z=choose(check,L=12,W=w,delta=d)
                q=choose(read_paired,W=w,L=12,metric='memory',weighting='log')
                ax.scatter(z['diagonal_memory'],q['late'+str(d)],s=16,c=c,label=f'W = {w:g}',alpha=.85)
            ax.plot([-.1,1],[-.1,1],'--',color=grey,lw=1)
            ax.set(xlabel='Diagonal ensemble',ylabel='Late memory',xlim=(-.1,1),ylim=(-.1,1))
            ax.set_title(['Free model','Interacting model'][d])
        a.legend(loc='upper left',fontsize=7)
    read_paired=read(out,'paired')
    with PdfPages(out/'Spin_Memory_Study.pdf',metadata={'Title':'Entanglement and memory in a disordered quantum chain'}) as pdf:
        def emit(*args):
            page(pdf,out,*args)
        emit(1,'memory','Can entanglement grow with memory?',
             'An alternating spin pattern evolves in a random magnetic field. The two calculations share every field value. Only the interaction between neighboring spin densities changes.',contrast,[
             ('Two measurements of the same quantum state','The left panel measures how much of the initial alternating pattern survives. The right panel measures entanglement across the central cut. Each curve averages 24 field realizations on a 12-site chain at disorder strength W = 7.'),
             ('The short answer','In a repeat sample, the interacting chain retains mean late memory of 0.667 on a scale that starts at one. Its half-chain entropy grows by 0.074 nats between the shaded windows. The noninteracting comparison grows by 0.009 nats.'),
             ('Scope','These are synthetic unitary dynamics in small, isolated systems. Neither a finite memory plateau nor a slow rise in entropy establishes a thermodynamic phase. We test a difference between finite-time responses.')])
        emit(2,'local','Follow the pattern site by site',
             'Red represents positive spin and blue represents negative spin. Both panels use the same scale from −0.5 to 0.5. This example uses the intermediate disorder W = 3 and seed 101.',local,[
             ('The initial condition','The chain starts with every even site up and every odd site down. Exchange moves an up spin across a neighboring down spin. The total number of up spins stays fixed, allowing a basis of 924 configurations instead of all 4,096 possible strings.'),
             ('Why use the same disorder?','A particular field can strongly favor one configuration. Reusing the field in both Hamiltonians makes the comparison within a sample meaningful. The starting state stays fixed, although its energy relative to each spectrum may differ.'),
             ('Read a trajectory cautiously','A local reversal can erase one stripe while another persists. The staggered memory combines all sites with their initial signs. This illustration shows one realization. Later estimates average complete paired histories.')])
        emit(3,'sectors','What kind of entanglement changes?',
             'A cut between sites 5 and 6 divides the 12 spins into two parts. We separate uncertainty in the number of up spins on the left from correlations within each fixed-number block.',sectors,[
             ('Counting particles','The blue curve is the entropy of the left particle-number distribution. It is sensitive to weight moving between the seven possible counts. The remaining orange component uses Schmidt probabilities normalized separately within each count.'),
             ('Why the split matters','For the first strong-field sample the mean interaction contrast in total entropy growth was 0.0975 nats. Its number contribution was 0.0495 and its within-sector contribution 0.0480. The second sample changes that balance.'),
             ('An exact identity','For a pure global state with fixed total particle number, the two components add to the full half-chain entropy. The decomposition follows from block structure. The within-sector term alone is not a direct measurement of transport or a unique microscopic mechanism.')])
        emit(4,'sizes','Size and disorder both matter',
             'Each point compares late minus early growth in the interacting model against the same change in the free model. Shading shows pointwise 95% paired bootstrap intervals.',sizes,[
             ('A size trend in the screen','At W = 7 the mean within-sector contrast increases from 0.0177 to 0.0287 to 0.0480 nats for 8, 10 and 12 sites. For W = 3 it rises from 0.138 to 0.270 to 0.353. Three lengths do not support a controlled infinite-size extrapolation.'),
             ('Interpreting a sign','Positive entropy contrast means greater growth during these windows. Negative memory contrast means the alternating pattern faded more in the interacting model. Entropy is measured in nats and memory is dimensionless.'),
             ('Sampling unit','Each field realization contributes one matched difference per condition. A bootstrap draw preserves its two Hamiltonians and both windows. Repeated observation times are correlated and never counted as independent experiments.')])
        emit(5,'repeat','Which effects repeat on fresh fields?',
             'A second run uses 48 new fields at 12 sites and W = 7. It also increases the sampling density inside both time windows. Its uncertainty intervals describe variation between field realizations.',replicate,[
             ('The most consistent component','The mean within-sector contrast is 0.0468 nats, with a paired 95% interval from 0.0266 to 0.0718. It is positive in 45 of 48 pairs. The interval for the number component includes zero. That leaves its sign unresolved.'),
             ('A skewed distribution','The within-sector median is 0.0142 nats. The five largest contrasts contribute about 51% of the net sum. Deleting one pair at a time leaves means between 0.0380 and 0.0479 nats. Displaying only the mean hides this spread.'),
             ('A result that did not repeat','The first memory contrast was −0.0163. The repeat gives +0.0057 with an interval from −0.0079 to +0.0200. The data support persistent memory over this interval but do not establish which model loses more of it.')])
        emit(6,'timing','Exact evolution can miss oscillations',
             'Exact diagonalization gives the state at any requested time. Estimating a time average from a few states introduces a separate numerical error. Memory admits an analytical check.',clocks,[
             ('Integrate the oscillations','For each pair of energy levels the memory contains a sinusoid at their energy difference. Integrating those terms with a sinc factor gives the linear-time average without time stepping. This diagnostic uses linear weighting for both grids.'),
             ('The late window is harder','At 12 sites and W = 7 the largest absolute late-window error was 0.0450 on the original grid. The dense grid brought it below 0.000003. The logarithmic output grid has far fewer samples per oscillation at long times.'),
             ('Limits of the check','This exact integral applies to linear expectation values. Entanglement is nonlinear in the state. Its log-time estimates cannot inherit the memory error bound. The replication uses 902 times in the two windows to reduce sensitivity to coarse sampling.')])
        emit(7,'validation','Check the physics in two representations',
             'At zero interaction an independent orbital calculation uses a matrix with only L rows. It provides a separate route to spin profiles, particle counts and entanglement.',verification,[
             ('A comparison beyond energy levels','The free-fermion calculation evolves initially occupied orbitals. Restricting their correlation matrix to the left half gives entropy and the complete particle-count distribution. These quantities agree with the many-body calculation to within 4.1 × 10⁻¹³.'),
             ('Conserved quantities','Across the original 432 trajectories, the largest squared-norm drift was below 4 × 10⁻¹⁵. Energy deviations stayed below 5 × 10⁻¹⁴. These measurements use the working precision before compressing the states for storage.'),
             ('Further checks','The test suite compares a projected full spin matrix against the sector solver, checks a two-spin analytical solution and tests a sparse exponential action. The audit reloads each saved trajectory and recalculates observables at selected times.')])
        emit(8,'diagonal','Late time is not infinite time',
             'Compare the observed late memory with the energy-diagonal prediction. Points near the dashed line agree closely. Each point represents a disorder realization in a 12-site chain.',caution,[
             ('How the diagonal estimate is built','Expand the initial product state in the energy basis. Weight the memory of each eigenvector by its initial occupation. This procedure gives the infinite-time mean for nondegenerate levels. Exact degeneracies require retaining coherences within each degenerate space.'),
             ('A reason to keep both diagnostics','A finite observation window can retain off-diagonal oscillations. The late points use logarithmic weights over 40 to 80. Deviations can arise from finite observation time or sparse sampling. Neither is a direct estimate of thermalization time.'),
             ('A stronger next test','Extend the calculation to larger chains with sparse propagation and compare multiple initial patterns at matched energy density. Estimate uncertainty from new fields. Retain the distinction between within-sector entanglement and particle-number changes.')])
if __name__=='__main__':
    run(Path(sys.argv[1] if len(sys.argv)>1 else 'results'))
