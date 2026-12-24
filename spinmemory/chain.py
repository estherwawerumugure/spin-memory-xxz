"""Open XXZ chain with spin-1/2 operators in the half-filled sector."""
import numpy as np
from math import comb
from scipy.sparse import coo_matrix
from scipy.special import xlogy

def field(length,seed):
    return np.random.default_rng(seed).uniform(-1,1,length)

def entropy(p):
    p=np.asarray(p)
    if np.min(p)<-1e-10:
        raise ValueError('Negative probability')
    return -xlogy(np.maximum(p,0),np.maximum(p,0)).sum(axis=-1)

class Sector:
    def __init__(self,length):
        if length%2 or not 2<=length<=14:
            raise ValueError('Choose even L between 2 and 14')
        self.L=length
        self.half=m=length//2
        self.states=np.array([i for i in range(1<<length) if i.bit_count()==m])
        self.dim=len(self.states)
        index={state:j for j,state in enumerate(self.states)}
        self.occupied=((self.states[:,None]>>np.arange(length))&1)
        self.z=self.occupied-.5
        self.bonds=(self.z[:,1:]*self.z[:,:-1]).sum(1)
        self.initial=index[sum(1<<i for i in range(0,length,2))]
        self.pattern=2*self.z[self.initial]
        self.memory=(2/length)*self.z@self.pattern
        row,col=[],[]
        for i,state in enumerate(self.states):
            for j in range(length-1):
                if ((state>>j)&3) in (1,2):
                    row.append(i)
                    col.append(index[state^(3<<j)])
        self.flips=coo_matrix((np.full(len(row),.5),(row,col)),shape=(self.dim,self.dim)).tocsr()
        self.blocks=[]
        for charge in range(m+1):
            left=[i for i in range(1<<m) if i.bit_count()==charge]
            right=[i for i in range(1<<m) if i.bit_count()==m-charge]
            self.blocks.append(np.array([[index[a+(b<<m)] for b in right] for a in left]))

    def hamiltonian(self,h,delta):
        h=np.asarray(h,float)
        if h.shape!=(self.L,) or not np.isfinite(h).all() or not np.isfinite(delta):
            raise ValueError('Check longitudinal fields and anisotropy')
        from scipy.sparse import diags
        return self.flips+diags(self.bonds*delta+self.z@h)

    def vector(self):
        v=np.zeros(self.dim)
        v[self.initial]=1
        return v

    def dynamics(self,h,delta,times):
        """Spectral propagation for arbitrary output times. Rows index time."""
        times=np.asarray(times)
        if times.ndim!=1 or not np.isfinite(times).all():
            raise ValueError('Expected a vector of finite times')
        H=self.hamiltonian(h,delta)
        e,V=np.linalg.eigh(H.toarray())
        c=V[self.initial]
        psi=(np.exp(-1j*times[:,None]*e)*c)@V.T
        stats=self.observe(psi)
        energies=np.sum(psi.conj()*(H@psi.T).T,axis=1).real
        diag=np.dot(V**2,c**2)@self.memory
        return psi,stats,dict(norm_error=np.max(abs(np.sum(abs(psi)**2,1)-1)),
            energy_error=np.max(abs(energies-H[self.initial,self.initial])),
            ipr=np.sum(c**4),diagonal_memory=diag,energy=H[self.initial,self.initial])

    def observe(self,psi):
        psi=np.atleast_2d(psi)
        if psi.shape[1]!=self.dim:
            raise ValueError('Wrong sector dimension')
        prob=abs(psi)**2
        # Each block is a Schmidt matrix at fixed left particle number.
        weights=[np.linalg.svd(psi[:,idx],compute_uv=False)**2 for idx in self.blocks]
        spectrum=np.concatenate(weights,axis=1)
        pn=np.column_stack([w.sum(1) for w in weights])
        q=np.arange(self.half+1)
        S=entropy(spectrum)
        Sn=entropy(pn)
        return dict(memory=prob@self.memory,entropy=S,number=Sn,config=S-Sn,
                    renyi2=-np.log((spectrum**2).sum(1)),variance=pn@(q*q)-(pn@q)**2,
                    return_prob=prob[:,self.initial],charges=pn,local=prob@self.z)

def free_reference(h,times):
    """Independent open-chain Jordan-Wigner calculation using occupied orbitals."""
    n=len(h)
    t=np.diag(np.asarray(h))+np.diag(np.full(n-1,.5),1)+np.diag(np.full(n-1,.5),-1)
    e,v=np.linalg.eigh(t)
    orbitals=v@(np.exp(-1j*np.asarray(times)[:,None,None]*e[None,:,None])*v[::2].T)
    left=orbitals[:,:n//2]
    nu=np.clip(np.linalg.eigvalsh(left@left.conj().transpose(0,2,1)),0,1)
    P=np.ones((len(times),1))
    for x in nu.T:
        P=np.pad(P*(1-x[:,None]),((0,0),(0,1)))+np.pad(P*x[:,None],((0,0),(1,0)))
    local=(abs(orbitals)**2).sum(2)-.5
    return dict(entropy=entropy(nu)+entropy(1-nu),number=entropy(P),charges=P,
                local=local,memory=2*local@((-1.)**np.arange(n))/n,
                variance=(nu*(1-nu)).sum(1))
