# One global feedback bit for permutation-symmetric qutrit work

The population tie changes the scaling of incremental work. For `(0.6, 0.2, 0.2)`, one bit adds $`0.552179594775\ldots\,n^{1/6}+o(n^{1/6})`$ to the best permutation-symmetric zero-message work at every fixed reset temperature. The zero-message protocol itself already extracts $`0.504626504404\ldots\,\sqrt n+o(\sqrt n)`$. For `(0.6, 0.26, 0.14)` the incremental gain approaches a bounded, temperature-dependent limit given by a three-mode sorting problem.

## Model and accounting

Let $`H=\operatorname{diag}(0,1,2)`$ and let the supplied battery marginal be $`\rho^{\otimes n}`$, with $`\rho=\operatorname{diag}(p_0,p_1,p_2)`$ in the energy basis. The controller holds a full purification and sends at most a binary outcome. Each of the two battery unitaries commutes with every site permutation. Work is mean battery-energy decrease under cyclic driving. The degenerate record is erased in isolation at cost $`\tau h(q)`$, where $`\tau=k_BT`$, $`q=\Pr(1)`$ and $`h(q)=-q\ln q-(1-q)\ln(1-q)`$. A constant record is allowed. All energies and `tau` are in units of the adjacent energy gap. The shared preparation is supplied and consumed, as in Quantum-Feedback-Work.

Schur–Weyl duality decomposes the battery as the direct sum of $`V_\lambda\otimes M_\lambda`$ over partitions $`\lambda=(\lambda_1,\lambda_2,\lambda_3)`$ of `n`. The marginal, Hamiltonian and each allowed unitary act as identity on the multiplicity spaces $`M_\lambda`$. Define $`w_\lambda`$ as the sector probability, $`R_\lambda`$ as the normalized density matrix on $`V_\lambda`$, and $`K_\lambda`$ as its Hamiltonian shifted by the sector floor $`\lambda_2+2\lambda_3`$. Sector weights are unchanged after averaging over the outcomes. The initial energy above the averaged sector floor is therefore the same in both protocols, so incremental work is the decrease in optimal final energy above that floor after adding reset.

## Exact finite-block optimum

In a sector, let $`a_{\lambda,j}`$ be the decreasing eigenvalues of $`R_\lambda`$, and let $`e_{\lambda,j}`$ be the increasing eigenvalues of $`K_\lambda`$, both including multiplicities. The zero-message final excitation is

```math
E_0(n)=\sum_\lambda w_\lambda\sum_j a_{\lambda,j}\,e_{\lambda,j}.
```

For a shift $`t\ge0`$, sort the tagged lists `{e_lambda,j}` and `{e_lambda,j+t}` together. If $`s_{\lambda,j}(t)`$ is the j-th entry of that merged list, define

```math
F_n(t)=\sum_\lambda w_\lambda\sum_j a_{\lambda,j}\,s_{\lambda,j}(t).
```

Then the exact incremental reset-paid work is

```math
\Delta_n(\tau)=E_0(n)-\inf_{t\ge0}\left[F_n(t)+\tau\ln(1+e^{-t/\tau})\right].
```

At $`\tau=0`$ the log term is zero. The shift is common to every sector because there is one global recorded bit. In particular, one charges the entropy of the total bit probability, not an average of sectorwise entropies.

To prove the formula, project each subnormalized conditional state onto each Schur block and trace out its multiplicity factor. After normalization by the input sector weight, the resulting two positive operators $`A_0,A_1`$ satisfy $`A_0+A_1=R_\lambda`$. This reduction preserves every energy and outcome statistic despite possible off-diagonal blocks and multiplicity correlations of the steered states. For conditional unitaries `U_b`, the column operator with components $`U_b\sqrt{A_b}\,R_\lambda^{-1/2}`$ is an isometry. Its image of $`R_\lambda`$ has spectrum $`(a_\lambda,0)`$, and its energy against $`K_\lambda\oplus(K_\lambda+tI)`$ is the shifted objective. Spectral rearrangement gives the lower bound $`\sum_j a_{\lambda,j}\,s_{\lambda,j}(t)`$. A tagged assignment of density eigenvectors to the sorted slots attains it. The controller's two projectors group the full purifier Schmidt basis by the assigned tag. Each battery branch extends its assignments to a unitary on each $`V_\lambda`$ and takes their direct sum tensored with the identities on $`M_\lambda`$. Thus the protocol sends the bit alone. Entropy is the infimum of its affine tangents, $`\tau h(q)=\inf_t[tq+\tau\ln(1+e^{-t/\tau})]`$, with arbitrary real slopes before a possible relabeling. This gives the formula.

For a direct implementation, use the assignment at `t=k+1/2`, `k=0,1,...`, and record the gross increment `G_k` and the resulting global `q_k`. At an integer shift an adjacent assignment attains the shifted optimum by continuity. As all energies are integer, the optimal reset-paid gain is `max(0, max_k [G_k-tau h(q_k)])`, where `k=0,...,2n` suffices; at `k>=2n` no shifted slot lowers the cost. Each candidate is physically attainable. This characterization includes the biased record even when the gross optimum has multiple equivalent label assignments.

### Integer qutrit enumeration

Put $`g=\lambda_1-\lambda_2`$, $`m=\lambda_2-\lambda_3`$. Branch through the group acting on the two excited levels. Its interlacing two-row shape has rows $`\mu_1=\lambda_2+a`$ and $`\mu_2=\lambda_3+b`$, with $`0\le a\le g`$, $`0\le b\le m`$. Use $`0\le j\le m+a-b`$ for its third-level occupation $`\mu_2+j`$. Each triple contributes one level, with excitation `a+2b+j` and population ratio relative to the sector highest weight

```math
r(a,b,j)=\left(\frac{p_1}{p_0}\right)^a\left(\frac{p_2}{p_0}\right)^b\left(\frac{p_2}{p_1}\right)^j.
```

The absolute input population is $`p_0^{\lambda_1-a-b}p_1^{\lambda_2+a-j}p_2^{\lambda_3+b+j}`$. The multiplicity of the sector on the full battery is

```math
f_\lambda=\frac{n!\,(g+1)(g+m+2)(m+1)}{(\lambda_1+2)!\,(\lambda_2+1)!\,\lambda_3!}.
```

These expressions give exact integer accumulators for rational input populations.

## Finite-block comparison

The verifier uses integer spectra and multiplicities and charges the entropy after aggregating the bit masses over sectors. It independently enumerates every binary partition of the source eigenvectors at one and two copies and compares the resulting optimum. The table reports total work in gap units.

| Populations | Copies | Zero-message work | Gross bit increment | Reset-paid increment at tau=1 |
|---|---:|---:|---:|---:|
| (0.60, 0.20, 0.20) | 2 | 0 | 0.560000 | 0 |
| (0.60, 0.20, 0.20) | 8 | 0.183132 | 0.805581 | 0.133825 |
| (0.60, 0.20, 0.20) | 32 | 0.807909 | 0.972501 | 0.293212 |
| (0.60, 0.26, 0.14) | 2 | 0 | 0.503600 | 0 |
| (0.60, 0.26, 0.14) | 8 | 0.000016 | 0.694165 | 0.044485 |
| (0.60, 0.26, 0.14) | 32 | 0.005875 | 0.789957 | 0.129577 |

From the repository root, run `python3 verification/verify_one_bit.py` for both populations at copy counts 1, 2, 4, 8, 16 and 32 and reset coefficients 0, 0.5, 1 and 2. The standard-library verifier uses a separate Gelfand–Tsetlin branching convention for the exact finite calculations.

## Strict populations

For strict full-rank probabilities, the fixed-rank lists of a deep sector stabilize to three independent geometric modes. In the coordinates above, $`a,b,j\ge0`$, with respective population ratios `13/30,7/30,7/13` and respective energy gaps `1,2,1`. Normalize the populations by the product of `1-r` over the three ratios. Sorting the resulting lists gives $`E_0(\infty)`$ and global limiting pairs $`(G_k,q_k)`$. For any fixed `tau`, the exact limiting gain is

```math
\Delta_\infty(\tau)=\max\left\{0,\sup_{k\ge0}\big[G_k-\tau h(q_k)\big]\right\}.
```

The convergence of the shifted-energy objective is uniform for `t>=0`. To see this, put `s=-ln r(a,b,j)`. All states of population at least `exp(-s)` have input excitation at most `Cs`, with fixed `C` because all three ratios are below one. Every sorted target assigned to a state of surprisal `s` has shifted energy at most `Cs` as well, by comparison with the unshifted slots alone. Summing `Cs exp(-s)` over the discarded triples gives a uniform geometric tail. For any fixed source prefix the relevant target slots are therefore in a fixed energy range. When both Schur gaps diverge the finite and infinite prefix lists agree there for all shifts. Both gaps diverge in probability: the ratio of the Schur shape distribution to its corresponding multinomial probabilities is at most polynomial, using the hook formula and a uniformly bounded character ratio. Concentration of the multinomial counts suffices. Uniform convergence passes through the scalar infimum.

For these populations the limiting zero-message residual above the floor is approximately 2.526789704, the limiting zero-message extracted work is approximately 0.013278497, and the gross one-bit increment is 0.822718777. At `tau=1` the gain after reset is approximately 0.160236202. The optimal probability of the rarer bit at that temperature is approximately 0.376813432. The exact temperature dependence is given by the supremum above.

In the strict limit the reset-paid gains at tau=0, 0.5 and 1 are respectively 0.822718777, 0.491477489 and 0.160236202. The verifier bounds the omitted geometric-spectrum tail by 3.662e-17 before floating-point rounding. The gain at tau=2 is exactly zero, with the constant record optimal, and remains zero for higher reset coefficients.

For the last claim, the gain in the linearized energy objective decreases with shift `t`. On each interval `[d,d+1]` for integers `0<=d<160`, compare the rational upper bound on that gain at `d` with the alternating-series lower bound on `2 ln(1+(3/5)^(d+1))`. The latter lower-bounds the dual reset term throughout the interval because `exp(-1/2)>3/5`. For `K=floor(t)>=160`, let `v=7/13`, `beta=-ln v` and `Z` be the product of the three geometric normalization factors. The rank with input surprisal `s` has unshifted output energy at most `s/beta`. Its shifted improvement can occur only above `t`. Bounding the count of inputs in `s/beta∈[K+r,K+r+1)` by `(K+r+3)^3` gives the upper bound

```math
\frac{Z v^K(K+3)^3}{[1-v(K+3)/K]^2}.
```

Its ratio to the reset lower bound `(3/5)^(K+1)` is below 0.215 at `K=160` and decreases thereafter. The verifier checks both regimes with rational arithmetic.

## Tied populations

Put $`x=p_1/p_0=1/3`$ and $`M=m+1`$. In the tied case the ratio is $`x^r`$ for source deficit `r=a+b`. At any fixed $`r\le\min(g,m)`$, the multiplicity is exactly $`(r+1)M`$, by summing $`m+a-b+1`$ over the eligible pairs. The character divided by its highest-weight population is asymptotic to $`M/(1-x)^2`$ as both gaps grow. Consequently the scaled ranks $`\ell/M`$ for the `r`-th shell fill the interval

```math
I_r=\left[\frac{r(r+1)}{2},\frac{(r+1)(r+2)}{2}\right]
```

with limiting probability density $`(1-x)^2x^r`$. For target excitation below both gaps the available levels are the triples $`a+2b+j\le E`$ in the nonnegative octant. The count is $`E^3/12+O(E^2)`$. Ranks of order `M` therefore occupy energies of order $`M^{1/3}`$, and a second copy of the energy list reduces this factor by $`2^{-1/3}`$. The zero-message and gross one-bit residual energies for a deep sector are respectively $`CM^{1/3}+o(M^{1/3})`$ and $`2^{-1/3}CM^{1/3}+o(M^{1/3})`$, where

```math
C=12^{1/3}(1-x)^2\sum_{r\ge0}x^r\int_{I_r}u^{1/3}\,du.
```

For a uniform bound on sectors with `g>=m`, the total rank through shell `r` is at most a constant times `M(r+1)^2` for `r<=epsilon m`. Choose a small fixed `epsilon` so the corresponding target energy lies below both gaps. The energy divided by $`M^{1/3}`$ is then bounded by a constant times `(r+1)^(2/3)`. In higher shells, the original states through shell `r` have excitation at most `m+2r`, which also bounds the assigned energies through that shell. The multiplicity in shell `r` is at most `(r+1)(M+r)`, so the geometric weight controls the tail uniformly. The two-list result has the same bounds. Sectors with `g<m` can be discarded at exponentially small cost using multinomial concentration and the polynomial likelihood bound below.

The tied Schur gap satisfies $`m/\sqrt n\Rightarrow\sqrt{2p_1}\,\chi_3`$. An elementary derivation compares the Schur probability $`f_\lambda s_\lambda(p)`$ to the multinomial probability on the sorted count vector `lambda`. Their ratio is the product of the character ratio just calculated and

```math
\frac{(g+1)(g+m+2)(m+1)}{(\lambda_1+2)(\lambda_1+1)(\lambda_2+1)}.
```

Near $`\lambda/n=(p_0,p_1,p_1)`$ the combined ratio is asymptotic to $`(m+1)^2/(np_1)`$ for growing `m`. It is bounded there by a constant times that ratio, because the character ratio is at most a constant times `M`. Away from that neighborhood it grows at most polynomially. Thus the limit of the multinomial difference $`(\lambda_2-\lambda_3)/\sqrt n`$, a centered Gaussian of variance `2p1`, is reweighted on the positive half-axis by the squared gap divided by `p1`. This yields the stated chi law and uniform integrability for the moments used here. It is also a special case of the inhomogeneous random-word limit of Houdré and Xu.

The averaged zero-message residual has leading coefficient

```math
C(4p_1)^{1/6}\frac{\Gamma(5/3)}{\Gamma(3/2)}=2.676592353952\ldots
```

times $`n^{1/6}`$. Multiplying by `1-2^(-1/3)` gives the incremental coefficient `0.552179594775...`. The zero-message extracted work is larger in scale because the initial excitation in a sector is $`m/2+(3/2)\,\mathbb E[r\mid\lambda]`$, by symmetry of the two tied occupations. The expectation of `r` is uniformly bounded. The leading zero-message work coefficient is therefore $`\mathbb E[\sqrt{2p_1}\chi_3]/2=0.504626504404\ldots`$ times $`\sqrt n`$.

The reset charge at optimality tends to $`\tau\ln2`$. For each fixed shift, the number of slots assigned to either tag through a rank of order `M` differs from half the total by $`O_t(M^{2/3})`$, from the quadratic boundary count in the excitation simplex. With constant population in each shell and a geometric tail, the rarer bit probability for a shifted optimizer tends to one half. Equivalently, for fixed `t`, $`F_n(t)-F_n(0)\to t/2`$ since all the finitely many piecewise slopes on that interval tend to one half. If an optimal reset-paid protocol has final excitation $`E_*`$ and probability $`q_*\le1/2`$, then

```math
\tau\ln 2\ge E_* - F_n(0)\ge F_n(t)-F_n(0)-tq_*.
```

Taking successively the large-`n` limit and arbitrarily large fixed `t` forces $`q_*\to1/2`$. Bounding the optimal net cost between the gross optimum plus $`\tau h(q_*)`$ and the gross optimum plus $`\tau\ln2`$ gives $`\Delta_n(\tau)=\Delta_n(0)-\tau\ln2+o(1)`$. This statement uses the exact finite-`n` gross result, independently of the precision of its leading asymptotic expansion.

## Related work and learning

- Quantum-Feedback-Work supplies the finite-record rearrangement and isolated reset model. Its joint result is the exact common-shift formula. [Pinned finite-feedback proof](https://github.com/GoGoKo699/Quantum-Feedback-Work/blob/73613ebeee5329fd8642b1f893bb122ae48b1414/science/finite_feedback.md)
- [Collective-Fluctuation-Work](https://github.com/GoGoKo699/Collective-Fluctuation-Work/blob/main/science/tied_qutrit_feedback.md) supplies the symmetry algebra, sector excitation floor and strictly ordered oscillator limit. Its strict-spectral-gap assumption excludes the tied law derived here. [Pinned fluctuation limit](https://github.com/GoGoKo699/Collective-Fluctuation-Work/blob/2c8352b56ce8a260df78d2f41a8e9f9701bafbaa/science/fluctuation_limit.md)
- The common anchor is John Watrous, *The Theory of Quantum Information* (Cambridge, 2018). Chapters 2, 4, 5 and 7 cover purification and measurements, majorization, entropy, and permutation-invariant operator algebras. [Author's text](https://cs.uwaterloo.ca/~watrous/TQI/)
- Bernards et al., *Daemonic Ergotropy: Generalised Measurements and Multipartite Settings*, studies work relative to unassisted ergotropy for generalized controller measurements. Boeyens, Yadin and Nimmrichter analyze ergotropy with permutation-commuting unitaries in a collective qutrit engine. Houdré and Xu give the inhomogeneous random-word Young-shape limit behind the tie gap. [Bernards et al.](https://doi.org/10.3390/e21080771) · [Boeyens et al.](https://doi.org/10.1088/1367-2630/ada796) · [Houdré and Xu](https://arxiv.org/abs/0901.4138)
