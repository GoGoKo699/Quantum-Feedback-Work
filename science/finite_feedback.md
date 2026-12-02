# Exact finite feedback

Consider the [battery model](model.md) with $`d`$ battery levels and at most $`M`$ messages. Let $`\lambda^\downarrow`$ be the spectrum of $`\rho`$, in descending order, padded with zeros to length $`Md`$. Resolve energy measurements in an orthonormal energy basis, including an arbitrary resolution of degeneracy. Write $`a_{ji}`$ for the joint probability of label $`j`$ and output level $`i`$.

## Theorem 1. Reachable joint populations

The reachable arrays $`a`$ form the convex hull of all permutations of $`\lambda^\downarrow`$. Every permutation is implemented with a projective measurement that groups the controller's Schmidt basis vectors and a battery unitary for each group.

### Converse

For each conditional state, define $`W_j=U_j\sqrt{\sigma_j}\rho^{-1/2}`$ on the support of $`\rho`$, using the inverse restricted to that support. The vertical stack $`W`$ of the $`W_j`$ is an isometry because $`\sum_j\sigma_j=\rho`$. Its extended state $`W\rho W^\dagger`$ has diagonal blocks $`U_j\sigma_jU_j^\dagger`$. Taking the diagonal in the label and energy bases gives $`a`$. The eigenvalues of the extended state are $`\lambda^\downarrow`$, so the Schur–Horn theorem places $`a`$ in the stated convex hull.

### Attainment

For a vector in the convex hull, Schur–Horn gives a matrix of that diagonal and spectrum. Write it as $`W\rho W^\dagger`$ for an isometry on the support of $`\rho`$. Set $`X_j=W_j\sqrt{\rho}`$ and $`\sigma_j=X_j^\dagger X_j`$. These positive matrices sum to $`\rho`$. In the Schmidt basis, the POVM effects on the purifier are the transposes of $`\rho^{-1/2}\sigma_j\rho^{-1/2}`$, extended to a POVM on the full controller space. The conditional states are exactly $`\sigma_j`$. A polar decomposition $`X_j=U_j\sqrt{\sigma_j}`$ supplies each battery unitary after extending the partial isometry on its complement. Consequently the prescribed diagonal is reachable with one measured register and one conditional unitary.

For a permutation, assign each nonzero Schmidt weight to its indicated pair $`(j,i)`$. The controller measures the orthogonal bins of Schmidt indices with the same $`j`$. Within one bin the occupied battery basis vectors are mutually orthogonal, so mapping them to the indicated energy levels extends to a unitary. The bins can be measured directly, without recording a finer Schmidt index.

## Corollary 2. Work and reset

On the reachable arrays, the cost is the sum of the linear mean energy $`\sum_{j,i}E_i a_{ji}`$ and the concave function $`c H((\sum_i a_{ji})_j)`$. A concave function on this finite convex hull achieves its minimum at a permutation. For each bin, the conditional unitary places the largest Schmidt weights at the lowest energies by the rearrangement inequality. This gives an exact optimization over Schmidt partitions for any $`c\ge0`$.

At $`c=0`$ the solution is direct. Sort the $`M`$ copies of the energy ladder into a single ordered list $`L_1\le L_2\le\cdots\le L_{Md}`$. Then

```math
C_M(\rho,H;0)=\sum_{\ell=1}^{d}\lambda_\ell^\downarrow L_\ell.
```

This ordering simultaneously maximizes the probability of every lower energy interval. If an interval contains $`K`$ cells of the replicated ladder, majorization bounds their total mass by the sum of the $`K`$ largest padded eigenvalues, attained by the same assignment.

At positive reset temperature, an alternative exact form uses a probability vector $`q`$ over the $`M`$ labels. For a fixed $`q`$, sort the shifted ladder

```math
L^{(q)}=\mathrm{sort}\{E_i-c\ln q_j:1\le i\le d,\ 1\le j\le M\}.
```

Then the cost is

```math
C_M(\rho,H;c)=\min_{q}\sum_{\ell=1}^{d}\lambda_\ell^\downarrow L_\ell^{(q)}.
```

Indeed the entropy of $`p`$ is its minimum cross-entropy over $`q`$. Minimizing over $`q`$ and the assignment can be done in either order, and the minimum at fixed $`q`$ is the passive ordering of the shifted ladder. Zero $`q_j`$ can be treated by deleting its ladder. Zero-weight energy terms contribute zero. An optimizer can take $`q`$ to be the actual label distribution of the minimizing assignment.

For $`M=1`$ this reduces to ordinary ergotropy. If the ground energy has multiplicity $`g_0`$, then $`Mg_0\ge\mathrm{rank}(\rho)`$ is the exact condition for extracting all gross mean work down to ground energy. At positive reset cost, additional labels can be available without being used.
