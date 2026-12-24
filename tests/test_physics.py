import unittest
import numpy as np
from scipy.linalg import expm
from scipy.sparse.linalg import expm_multiply
from spinmemory.chain import Sector,entropy,free_reference,field
from spinmemory.windows import integrate
from analyze import average,infer

class Physics(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.m=Sector(8)
        cls.h=field(8,14)*2
        cls.t=np.array([0,.05,.6,4,11.5])
        cls.psi,cls.r,cls.info=cls.m.dynamics(cls.h,1,cls.t)

    def test_sector(self):
        self.assertEqual(self.m.dim,70)
        np.testing.assert_allclose(self.m.z.sum(1),0)

    def test_partition(self):
        np.testing.assert_array_equal(np.sort(np.concatenate([a.ravel() for a in self.m.blocks])),np.arange(70))

    def test_dimer_spectrum(self):
        e=np.linalg.eigvalsh(Sector(2).hamiltonian([0,0],1).toarray())
        np.testing.assert_allclose(e,[-.75,.25])

    def test_dimer_entropy(self):
        _,z,_=Sector(2).dynamics([0,0],1,[np.pi/2])
        self.assertAlmostEqual(z['entropy'][0],np.log(2))
        self.assertAlmostEqual(z['config'][0],0)

    def test_dimer_memory(self):
        _,z,_=Sector(2).dynamics([0,0],.4,self.t)
        np.testing.assert_allclose(z['memory'],np.cos(self.t),atol=1e-12)

    def test_full_projection(self):
        # Independent small-system Kronecker construction with site 0 at right.
        x=np.array([[0,1],[1,0]])/2
        y=np.array([[0,1j],[-1j,0]])/2
        z=np.diag([-.5,.5])
        def op(k,a):
            return np.kron(np.eye(2**(3-k)),np.kron(a,np.eye(2**k)))
        h=self.h[:4]
        full=sum(h[i]*op(i,z) for i in range(4)).astype(complex)
        for i in range(3):
            for a in [x,y,z]:
                full+=op(i,a)@op(i+1,a)
        s=Sector(4)
        np.testing.assert_allclose(full[np.ix_(s.states,s.states)],s.hamiltonian(h,1).toarray(),atol=1e-13)

    def test_sparse_propagation(self):
        H=self.m.hamiltonian(self.h,1)
        v=expm_multiply(-1j*H*self.t[-1],self.m.vector())
        np.testing.assert_allclose(v,self.psi[-1],atol=1e-11)

    def test_norm(self):
        self.assertLess(self.info['norm_error'],1e-12)

    def test_energy(self):
        self.assertLess(self.info['energy_error'],1e-12)

    def test_initial(self):
        self.assertAlmostEqual(self.r['memory'][0],1.)
        self.assertAlmostEqual(self.r['entropy'][0],0.)

    def test_additive_field(self):
        np.testing.assert_allclose(self.m.hamiltonian(self.h+9,1).toarray(),
                                   self.m.hamiltonian(self.h,1).toarray(),atol=1e-13)

    def test_time_reversal(self):
        back=self.m.dynamics(self.h,1,-self.t)[0]
        np.testing.assert_allclose(back,self.psi.conj(),atol=1e-13)

    def test_local_balance(self):
        np.testing.assert_allclose(self.r['local'].sum(1),0,atol=1e-13)
        np.testing.assert_allclose(self.r['charges'].sum(1),1,atol=1e-13)

    def test_entanglement_bounds(self):
        self.assertTrue(np.all(self.r['entropy']<4*np.log(2)+1e-11))
        self.assertTrue(np.all(self.r['config']>=-1e-11))
        self.assertTrue(np.all(self.r['entropy']>=self.r['renyi2']-1e-11))

    def test_schmidt(self):
        full=np.zeros(256,complex)
        full[self.m.states]=self.psi[-1]
        p=np.linalg.svd(full.reshape(16,16),compute_uv=False)**2
        self.assertAlmostEqual(entropy(p),self.r['entropy'][-1])

    def test_free_fermions(self):
        s=self.m.dynamics(self.h,0,self.t)[1]
        for name,val in free_reference(self.h,self.t).items():
            np.testing.assert_allclose(val,s[name],atol=1e-11)

    def test_analytic_window(self):
        s=Sector(2)
        e,v=np.linalg.eigh(s.hamiltonian([0,0],1).toarray())
        r=integrate(e,v,s.initial,s.memory,[(3,7)])
        self.assertAlmostEqual(r[0],(np.sin(7)-np.sin(3))/4)

    def test_zero_gap(self):
        r=integrate(np.array([2.,2.]),np.eye(2),0,np.array([3.,1.]),[(1,9)])
        self.assertAlmostEqual(r[0],3.)

    def test_log_average(self):
        t=np.geomspace(1,100,11)
        self.assertAlmostEqual(average(t,np.log(t),3,65),np.log(3*65)/2)

    def test_constant_bootstrap(self):
        np.testing.assert_allclose(infer(np.ones(5)),[1,1,1,1,5])

    def test_invalid(self):
        with self.assertRaises(ValueError): Sector(9)
        with self.assertRaises(ValueError): self.m.hamiltonian([0],1)
        with self.assertRaises(ValueError): entropy([-1,2])
