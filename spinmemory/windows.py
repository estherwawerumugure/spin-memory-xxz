"""Integrate a diagonal observable in continuous time via spectral gaps."""
import numpy as np

def integrate(e,vec,initial,observable,windows):
    # V is real for this Hamiltonian. The initial product state is a basis vector.
    c=vec[initial]
    kernel=(vec.T@(observable[:,None]*vec))*c[:,None]*c[None,:]
    frequencies=e[:,None]-e[None,:]
    out=[]
    for left,right in windows:
        if right<=left:
            raise ValueError('Empty time window')
        factor=np.sinc(frequencies*(right-left)/(2*np.pi))
        factor*=np.cos(frequencies*(left+right)/2)
        out.append(np.sum(kernel*factor))
    return np.array(out)
