# Fixed feedback alphabets at finite battery temperature

A fixed number of feedback labels unlocks a bounded amount of work from thermal qubits at any fixed positive inverse temperature. The limit depends on the spacing of the energy levels. In particular, equal label probabilities can yield a negative net gain after record reset even when a biased two-label protocol has a positive net gain.

## Model and exact shifted energies

Each battery qubit has energies $`0`$ and $`h\gt 0`$ and Gibbs marginal at inverse temperature $`\beta\gt 0`$. The controller holds a purification of $`n`$ independent battery qubits and can send one of $`M`$ labels. The battery applies one global unitary per label. The cost of resetting the isolated, degenerate record is $`\tau H(J)`$, where $`\tau=k_{\mathrm{B}}T_{\mathrm{reset}}`$ and the entropy uses natural logarithms. All gains below are measured relative to the best unassisted battery unitary. For a Gibbs input the unassisted gain is zero.

For a probability vector $`q=(q_1,\ldots,q_M)`$, put $`a_j=-\tau\ln q_j`$. If $`\tau\gt 0`$, omit labels with $`q_j=0`$. At $`\tau=0`$ use $`M`$ unshifted ladders. Let $`E_{n,r}`$ be the $`r`$th lowest eigenenergy of the battery Hamiltonian and $`E_{n,r}(q)`$ the $`r`$th lowest energy in the union of its copies shifted by $`a_j`$. Ranks count multiplicity and start at one. If $`\lambda_{n,r}`$ is the $`r`$th largest Schmidt probability, the optimal net gain is exactly

```math
W_n(M,\tau)
 =\max_{q\in\Delta_M}
   \sum_{r=1}^{2^n}\lambda_{n,r}
       \bigl[E_{n,r}-E_{n,r}(q)\bigr].
```

Indeed, $`H(J)=\inf_{q\in\Delta_M}-\sum_j p_j\ln q_j`$ for the actual label probabilities $`p_j`$. At fixed $`q`$, the energy plus this cross entropy is the expectation of the Hamiltonian with shifted copies. For any allowed protocol its joint label and energy probabilities are the diagonal of an isometric embedding of the battery marginal. Schur–Horn and rearrangement therefore minimize the expectation by assigning the descending Schmidt probabilities to the ascending shifted energies. A projective measurement of Schmidt groups and a conditional eigenbasis permutation realize this assignment. The two infima can be taken together, and an optimum with $`\tau\gt 0`$ can take $`q=p`$. Zero probability entries in the cross entropy contribute zero.

## Exact Gibbs-qubit limit

Write $`z=e^{-\beta h}`$ and define the increasing count function

```math
g_q(y)=\sum_{j:q_j\gt 0}z^{-\lfloor (y-a_j)/h\rfloor},
 \qquad
 Y_q(u)=\inf\{y\in\mathbb R:g_q(y)\geq u\}.
```

At $`\tau=0`$, the sum contains all $`M`$ labels with $`a_j=0`$. Let $`U`$ be uniform on $`[z,1]`$. For fixed $`M`$, $`h`$, $`\beta`$ and $`\tau`$,

```math
\lim_{n\to\infty}W_n(M,\tau)
 =\max_{q\in\Delta_M}-\mathbb E[Y_q(U)].
```

This formula has a short finite evaluation for each $`q`$. Write $`a_j/h=m_j+\theta_j`$ with integer $`m_j`$ and $`0\leq\theta_j\lt 1`$. Define

```math
C_q(t)=\sum_{j:q_j\gt 0} z^{m_j+\mathbf 1\{t\lt \theta_j\}},
 \qquad
 b(C)=\frac{\ln C}{\beta h},
 \qquad
 B(C)=\lfloor b(C)\rfloor+
 \frac{z^{1-b(C)+\lfloor b(C)\rfloor}-z}{1-z}.
```

Then $`-\mathbb E[Y_q(U)]=h\int_0^1 B(C_q(t))\,dt`$. The integrand is constant between the sorted $`\theta_j`$, so this integral has at most $`M+1`$ terms. This is a finite-dimensional formula for the limiting optimum over all measurements and conditional unitaries.

### Proof of the limit

Let $`A_n(\ell)=\sum_{v=0}^{\ell}\binom{n}{v}`$ count energy levels through $`h\ell`$, with $`A_n(\ell)=0`$ for $`\ell\lt 0`$. Under sampling by Schmidt probability, the unshifted energy has excitation number $`K_n\sim\mathrm{Binomial}(n,z/(1+z))`$. Conditional on $`K_n=\ell`$, the rank $`R_n`$ is exactly uniform on the integers from $`A_n(\ell-1)+1`$ to $`A_n(\ell)`$. For each fixed integer $`k`$,

```math
\frac{A_n(\ell+k)}{A_n(\ell)} \longrightarrow z^{-k}
 \qquad\text{as } \frac{\ell}{n}\longrightarrow\frac{z}{1+z}.
```

To see this, successive binomial-bin ratios approaching a shell from below tend to $`z`$. On a sufficiently small neighborhood of the limiting excitation fraction, all such ratios are uniformly bounded above by a constant less than one. Summing the ratios gives $`A_n(\ell)/\binom{n}{\ell}\to(1-z)^{-1}`$ by geometric domination. Taking the ratio of counts at two shells separated by a fixed number of steps proves the claim. Thus $`R_n/A_n(K_n)`$ tends in distribution to $`U`$. Its convergence conditional on $`K_n=\ell`$ is uniform whenever $`|\ell/n-z/(1+z)|\leq n^{-1/4}`$, because the shell multiplicity grows exponentially and the count ratios converge uniformly in that window.

At relative energy $`y`$ from $`h\ell`$, the count in the shifted copies is $`\sum_j A_n(\ell+\lfloor(y-a_j)/h\rfloor)`$. For fixed $`y`$ and $`q`$, its ratio to $`A_n(\ell)`$ converges to $`g_q(y)`$. This yields the asserted quantile law for the relative energy $`E_{n,R_n}(q)-E_{n,R_n}`$.

The same reasoning permits optimizing before taking the limit. For any sequence $`q^{(n)}\to q`$ and any $`y`$ outside the limiting ladder jumps, the terms with $`q_j\gt 0`$ have eventually constant integer offsets. When $`q_j=0`$ and $`\tau\gt 0`$, the offset tends to minus infinity. Its contribution is bounded by $`A_n(\ell-L)/A_n(\ell)`$ for every fixed $`L`$ and thus vanishes. The limiting distribution function is $`[\min(1,\max(z,g_q(y)))-z]/(1-z)`$. On the typical shell window the quantiles are uniformly bounded in $`n`$ and $`q`$. The upper bound $`\tau\ln M`$ follows from the least-shifted copy. For a lower bound choose a fixed integer $`L`$ such that $`M z^L\lt z`$. At relative energy $`-hL`$, even $`M`$ unshifted copies have fewer levels than the smallest rank in a typical shell for all sufficiently large $`n`$. Outside the typical window the relative energy is bounded by $`nh+\tau\ln M`$ in magnitude and the window failure probability is exponentially small in $`\sqrt n`$. Consequently the expectations converge along every sequence $`q^{(n)}\to q`$. Compactness of the simplex gives convergence of the maxima and existence of a limiting optimizer.

For the integral formula, take $`y=h(k+t)`$ with $`k\in\mathbb Z`$ and $`0\leq t\lt 1`$. Then $`g_q(y)=z^{-k}C_q(t)`$. The quantity $`-\mathbb E[Y_q(U)]`$ is the integral over $`y`$ of its distribution function minus $`\mathbf 1\{y\geq0\}`$. Summing the integrand over $`k`$ leaves a shift of $`\lfloor b(C_q(t))\rfloor`$ and the single fractional-shell contribution in $`B`$. This proves the formula.

## Gross gain and reset threshold

With no reset cost, $`C_q=M`$. Set $`m=\lfloor\ln M/(\beta h)\rfloor`$ and $`\delta=\ln M/(\beta h)-m`$. The exact limiting gross gain is

```math
h\left[m+\frac{z^{1-\delta}-z}{1-z}\right].
```

It is strictly less than $`\beta^{-1}\ln M`$ when $`0\lt \delta\lt 1`$. The inequality follows by strict convexity of the exponential on the fractional step. For a uniform dual vector and positive reset temperature, all copies are shifted by $`\tau\ln M`$, so the value of the objective at that vector is the preceding gross gain minus $`\tau\ln M`$.

For any protocol on the Gibbs input and any $`n`$, the Gibbs variational principle and the entropy inequality for a classical mixture give

```math
W_{\mathrm{gross}}\leq\beta^{-1}H(J),
 \qquad
 W_{\mathrm{net}}\leq(\beta^{-1}-\tau)H(J).
```

Indeed, each final conditional battery state at outcome $`j`$ has mean energy at least $`\beta^{-1}[S(\sigma_j)-\ln Z_n]`$. Conditional unitaries preserve $`S(\sigma_j)`$ and the input mixture satisfies $`S(\rho^{\otimes n})\leq H(J)+\sum_j p_j S(\sigma_j)`$. Thus the optimum is zero for $`\tau\geq\beta^{-1}`$ at every $`n`$.

For $`0\lt \tau\lt \beta^{-1}`$ and $`M\geq2`$, the limiting optimum is strictly positive. Take $`q=(1-\epsilon,\epsilon)`$, omit other labels, and write the relative shift of the second ladder as $`s=\tau\ln[(1-\epsilon)/\epsilon]`$. After subtracting the common shift $`a_1=-\tau\ln(1-\epsilon)`$, the first ladder contributes 1 to $`C_q`$. For sufficiently small $`\epsilon`$, the second ladder makes $`1\lt C_q(t)\lt z^{-1}`$ throughout the cell. In this band $`B(C)=z(C-1)/(1-z)`$, and the second ladder contributes at least $`z e^{-\beta s}`$. The gain at this dual vector is therefore at least $`h z^2e^{-\beta s}/(1-z)-a_1`$. The positive term scales as $`\epsilon^{\beta\tau}`$ and dominates $`a_1=O(\epsilon)`$.

For instance, at $`\beta h=2`$, $`\tau/h=0.4`$ and $`M=2`$, the uniform dual vector gives a gain of approximately $`-0.120741h`$. The biased choice $`q=(0.9999,0.0001)`$ gives approximately $`0.000118478h`$ from the two-term integral.

### Finite search for one feedback bit

For $`M=2`$ and $`0\lt \beta\tau\lt 1`$, the remaining simplex optimization can be done by checking one point in each of finitely many intervals. Parameterize the dual probabilities by the relative shift $`s\geq0`$, so $`q_2=(1+e^{s/\tau})^{-1}`$ and $`a_1=\tau\ln(1+e^{-s/\tau})`$. On the interval $`s/h=m+\theta`$ with $`0\leq\theta\leq1`$, the net gain at this dual vector is

```math
G(s)
 =h\bigl[(1-\theta)B(1+z^m)+\theta B(1+z^{m+1})\bigr]
     -\tau\ln(1+e^{-s/\tau}).
```

Write $`D_m=B(1+z^m)-B(1+z^{m+1})`$. Monotonicity and $`B(C/z)=B(C)+1`$ give $`0\lt D_m\lt 1`$. The derivative on the interior is $`-D_m+(1+e^{s/\tau})^{-1}`$ and is strictly decreasing. Hence the maximum on $`[mh,(m+1)h]`$ occurs at $`\tau\ln[(1-D_m)/D_m]`$ clipped to that interval. Once $`1+z^m\lt z^{-1}`$, the linear part of $`B`$ gives $`D_m=z^{m+1}`$. For $`m\geq\beta\tau/(1-\beta\tau)`$ in this linear band, the derivative is negative throughout the interval. Continuity across the endpoints makes the entire tail decreasing and completes the finite search.

In the example above the maximum is attained in the interval $`h\leq s\leq2h`$, with $`q_2=e^{-4}`$ and limiting gain approximately $`0.00293423h`$.

## Comparison with nonlattice spectra

For a single-site Hamiltonian $`H`$ in dimension $`d`$, call its spectrum nonlattice if it is not contained in any set $`a+h\mathbb Z`$ with $`h\gt 0`$. Consider an arbitrary single-site marginal $`\rho`$ with $`\ln g_0\lt S(\rho)\lt \ln d`$, where $`g_0`$ is the ground-space dimension, and independent copies of its purification. Let $`\beta_*\gt 0`$ be the inverse temperature of the Gibbs state of $`H`$ with entropy $`S(\rho)`$. Relative to optimal unassisted work, the fixed-label net gain in this case converges to

```math
(\beta_*^{-1}-\tau)_+\ln M.
```

Here the sharp rank argument uses the nonlattice form of precise large deviations. Let $`F_n(E)`$ count energies through $`E`$. For $`E/n`$ in a compact subinterval between the ground energy and the uniform mean, and bounded fixed shifts $`u`$, the finite-support uniform precise large-deviation theorem gives

```math
\frac{F_n(E-u)}{F_n(E)}
 = e^{-\beta(E/n)u}(1+o(1)),
```

where $`\beta(e)`$ is the inverse temperature yielding mean energy $`e`$. This follows by expanding the differentiable Cramér exponent for a uniformly sampled eigenenergy and taking the ratio of the continuous prefactors. The same statement for $`\leq`$ follows from the strict-tail version by squeezing the threshold within arbitrarily small fixed shifts. [Precise large deviations, Theorem 8.6.1](https://minerva.it.manchester.ac.uk/~saralees/book1.pdf#page=510)

Sampling Schmidt rank by its probability gives $`\ln R_n/n\to S(\rho)`$ with exponentially small probability outside each fixed neighborhood. The upper tail follows from $`R_n\lambda_{n,R_n}\leq1`$ and concentration of $`-\ln\lambda_{n,R_n}`$. For the lower tail, discard the exponentially unlikely words of self-information below $`n[S(\rho)-\eta/2]`$. The remaining probability in the first $`e^{n[S(\rho)-\eta]}`$ ranks is at most $`e^{-n\eta/2}`$. The count exponent then yields $`E_{n,R_n}/n\to e_*`$, the energy corresponding to $`\beta_*`$. At the native rank $`r`$, $`F_n(E_{n,r})/r\to1`$ in this regime, by sandwiching $`r`$ between counts at $`E_{n,r}`$ and at $`E_{n,r}-\epsilon`$, then sending $`\epsilon`$ to zero.

For any bounded $`x`$ the count at relative energy $`-x`$ in the shifted ladder, divided by native rank, thus approaches $`e^{-\beta_* x}\sum_j q_j^{\beta_*\tau}`$. The convergence allows varying $`q`$ because all shifts above $`L`$ can be bounded by $`M F_n(E_{n,r}-x-L)`$ and then $`L`$ can be sent to infinity. Some label has $`q_j\geq1/M`$. Inverting the count shows that the mean decrease in shifted energy approaches $`\beta_*^{-1}\ln\sum_j q_j^{\beta_*\tau}`$ for $`\tau\gt 0`$. The same fixed-neighborhood argument bounds the relative shift by a constant on typical ranks and by $`O(n)`$ on an exponentially small complement. Maximizing over the simplex gives the stated result. At $`\tau=0`$ the unshifted count is multiplied by exactly $`M`$ and gives $`\beta_*^{-1}\ln M`$ directly.

The qubit formula resolves the steps retained by a commensurate spectrum, where the nonlattice count approximation at a bounded energy shift is unavailable.
