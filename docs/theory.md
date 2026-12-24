# Theory and conventions

## 1. Hamiltonian and conserved sector

Use open ends, exchange J = 1 and ℏ = 1. A bit set to one denotes spin up and the least significant bit is site zero. Spin operators have eigenvalues ±1/2 in the measurement direction. The model is

$$
H=\sum_{j=0}^{L-2}\left[\frac{1}{2}(S^+_jS^-_{j+1}+S^-_jS^+_{j+1})+\Delta S^z_jS^z_{j+1}\right]+\sum_{j=0}^{L-1}h_jS^z_j.
$$

Each field is uniform on [−W,W]. Δ = 0 is the free-fermion limit. Δ = 1 introduces a nearest-neighbor density interaction in that representation. Both models have spin exchange. Every off-diagonal process swaps unlike neighbors, preserving the total up-spin count. A uniform field shift vanishes in the zero-magnetization sector. These facts provide independent tests of the bit representation.

The initial state has all even sites up. For even L its sector dimension is the central binomial coefficient. The dimensions for 8, 10 and 12 sites are 70, 252 and 924. The diagonal entry for a string s is the sum of field and interaction terms with local z values ±1/2. The off-diagonal swap amplitude is 1/2. The implementation constructs this sparse matrix before dense diagonalization. Exponential growth in sector size limits the approach.

## 2. Evolution and memory

The Hamiltonian is real symmetric. If the columns of V are eigenvectors and the initial state is basis vector i, then

$$
\psi_s(t)=\sum_a V_{sa}V_{ia}e^{-i E_a t}.
$$

Computing at arbitrary times avoids integration step error. Finite precision and incomplete temporal sampling remain. The main solver uses complex128 states and stores selected histories as complex64. The staggered memory is

$$
M(t)=\frac{2}{L}\sum_j(-1)^j\langle S^z_j(t)\rangle.
$$

With this convention M(0) = 1. The return probability is the squared overlap with the entire initial configuration. A chain can retain strong staggered memory without remaining in that single basis vector. The inverse participation ratio in the energy eigenbasis is the sum of fourth powers of the initial overlaps.

An energy-diagonal prediction weights each eigenstate memory by its initial overlap probability. For a nondegenerate spectrum that gives the infinite-time mean. Degenerate energy subspaces can preserve off-diagonal terms. The finite-window comparison does not require nondegeneracy.

## 3. Entanglement resolved by charge

Partition the chain at its middle bond. If the left half has q up spins, the right half has L/2 − q. Reshape the state into a separate coefficient matrix for each q. Orthogonality of the right charge sectors makes the reduced density matrix block diagonal. Its eigenvalues are the squared singular values of those coefficient blocks. Denote them λ(q,k) and write $p_q=\sum_k\lambda_{qk}$.

$$
S=-\sum_{qk}\lambda_{qk}\ln\lambda_{qk},\quad
S_N=-\sum_q p_q\ln p_q,\quad
S_C=\sum_q p_q\left[-\sum_k\frac{\lambda_{qk}}{p_q}\ln\frac{\lambda_{qk}}{p_q}\right].
$$

Substitute λ = p times its conditional weight and separate the logarithm. This gives S = S_N + S_C. Empty blocks contribute zero. The code evaluates S_C by subtraction. Number entropy captures uncertainty in the left particle count, while S_C captures entanglement inside those sectors. This partition alone does not identify an underlying dynamical mechanism. The second Rényi entropy is minus the natural logarithm of the sum of squared eigenvalues. The charge variance follows from the first two moments of p.

## 4. Independent free-fermion calculation

For open ends at Δ = 0 the Jordan–Wigner transformation maps up spins to occupied sites. The one-particle matrix has h on its diagonal and hopping 1/2 between neighbors. A constant energy shift affects only global phase. Evolve the initially occupied even-site orbitals with the one-particle propagator. If A contains the evolved orbitals restricted to left sites, the eigenvalues ν of $AA^\dagger$ lie in [0,1] up to roundoff.

The left density matrix factorizes in the natural-orbital occupation basis. Entropy is the sum of binary entropies of the ν values. The coefficient of z to the q in the following polynomial gives the left number distribution

$$
P(z)=\prod_k (1-\nu_k+\nu_k z).
$$

The implementation convolves one Bernoulli distribution at a time. It checks local spin, memory, charge distribution, number variance and both entropy calculations against the many-body solution. For Δ = 1 the state generally ceases to be a single Slater determinant. The orbital cross-check is restricted to the free case.

## 5. Exact time averaging of a linear observable

For diagonal memory operator D set $B_{ab}=V_{ia}V_{ib}(V^T D V)_{ab}$. For a window with midpoint m and width w, the linear-time average is

$$
\overline M=\sum_{ab}B_{ab}\cos[(E_a-E_b)m]\,\operatorname{sinc}[(E_a-E_b)w/2].
$$

Here sinc(x) = sin(x)/x with value one at zero. NumPy uses a π-normalized argument. The implementation divides the argument by π and includes the zero gaps. The formula follows by integrating each oscillating phase. It is an independent time-integration check using the same eigensystem. Applying it directly to the entropy would be invalid because entropy is nonlinear in the state.

## 6. Interpretive context

- [Bardarson, Pollmann and Moore, Physical Review Letters 109, 017202 (2012)](https://doi.org/10.1103/PhysRevLett.109.017202) discusses entanglement growth in disordered systems.
- [Serbyn, Papić and Abanin, Physical Review Letters 110, 260601 (2013)](https://doi.org/10.1103/PhysRevLett.110.260601) develops a mechanism for slow entanglement growth.
- [Lukin and colleagues, Probing entanglement in a many-body-localized system (2019)](https://pubmed.ncbi.nlm.nih.gov/31000657/) provides experimental context for distinguishing particle-number and configurational contributions.

These papers motivate questions. The supplied finite-chain data are independent simulations with their own definitions, parameters and uncertainty estimates.
