# The price of the directions lost at a cut

Consider the [one-cut experiment](model.md). A decoder can choose a different subspace for each classical record. Counting a single fixed set of lost levels would miss that freedom. We instead attach a smooth weight to each branch of the experiment and average over input orientations.

The proof has three parts. A full-rank final copy can be included without differentiating the decoder. Infinitesimal rotations then determine two ordered second moments. In the directions a branch cannot transmit, reversing the order gives the larger error coefficient.

## Fixed branches and moving coordinates

Let $`N=n-1`$, $`\sigma=\rho_U^{\otimes N}`$. Use normalized Haar measure on frames $`U`$. A worst-case loss bounds the average loss $`R`$. It suffices along any subsequence with bounded scaled loss to assume $`R=O(1/N)`$. All estimates below are uniform over the chosen procedures.

For a fixed pure last input $`\phi`$, compose a Kraus operator of the encoder with a Kraus operator of its record-dependent decoder. This gives a map $`K`$ from the prefix to the output of rank at most $`M`$. For each fixed $`\phi`$ the branches satisfy

```math
\sum_K K^\dagger K=I .
```

Continuous records cause no change. For instance, dominate the encoder's positive Choi-matrix measure by its trace measure, take a matrix density and use columns of its positive square root as vectorized Kraus operators. The decoder admits the same measurable square-root choice for each record. Sums can thus denote integrals with a fixed measure independent of the state. Refinement here serves only to analyze the channel.

**Why the last copy can be included.** Take an integer $`k`$ so large that $`(d+k)p_d>1`$. Put

```math
r_i=\frac{(d+k)p_i-1}{k},\qquad
b=\binom{d+k-1}{k}.
```

For a Haar unit vector $`\phi`$ use density

```math
w(U,\phi)=b\sum_i r_i|\langle u_i,\phi\rangle|^{2k}.
```

Each summand without $`r_i`$ integrates to one and its mean projector is $`(I+k|u_i\rangle\langle u_i|)/(d+k)`$. Indeed the squared overlap has density $`(d-1)(1-t)^{d-2}`$ on the unit interval, by normalizing independent complex Gaussians. Its successive moment ratio is $`(k+1)/(k+d)`$. Symmetry fixes the remaining entries. Hence the weighted mean projector is exactly $`\rho_U`$. This is a decomposition of the input, with no label supplied to the decoder.

The weight is smooth and bounded below by $`b(\min_i r_i)d^{1-k}>0`$. Its first two derivatives are bounded by constants times itself. Every branch map and its range are now fixed when the true frame varies.

Use $`\mathcal A`$ for integration over frames and last kets with weight $`w`$, including summation over branches. In the moving basis put

```math
\begin{aligned}
x&=\sqrt{\sigma}\,K^\dagger u_1,\\
y_j&=\sqrt{\sigma}\,K^\dagger u_j,\quad j\ge2,\\
s_{i\ell}&=\langle u_i,K\sigma K^\dagger u_\ell\rangle .
\end{aligned}
```

Write $`Y`$ for the matrix with columns $`y_j`$, and $`s=s_{11}=\|x\|^2`$. Thus $`\mathcal A s=1-R`$ and $`\mathcal A\|Y\|_F^2=R`$. We use inner products linear in their second slot.

## Rotation identities

Within this proof $`E_{ij}=|u_i\rangle\langle u_j|`$ and $`J_{ij}`$ is its sum over the prefix sites. Write $`J_j=J_{j1}`$ and $`h_j=\sqrt{a p_j}/g_j`$. For indices above one and any branch weight $`f`$ uniformly bounded with two uniformly bounded frame derivatives, we claim

```math
\mathcal A[f\langle y_i,J_jx\rangle]
=h_j\delta_{ij}\mathcal A[fs]+o(1),
```

```math
\begin{aligned}
\mathcal A[f\langle J_i x,J_jx\rangle]
 &=Na\delta_{ij}\mathcal A[fs]+o(N),\\
\mathcal A[f\langle J_i^\dagger x,J_j^\dagger x\rangle]
 &=Np_j\delta_{ij}\mathcal A[fs]+o(N).
\end{aligned}
```

In particular the two ordered moments differ by a factor that survives the limit. The weights may depend on the record. These are integrated identities, with no assertion about a rare branch in isolation.

**First identity.** Let $`D_j`$ be the Wirtinger derivative in $`z`$ at zero along

```math
U\exp(z e_j e_1^\dagger-\bar z e_1 e_j^\dagger).
```

It is a complex linear combination of invariant real fields, each with zero Haar divergence. Moving a derivative across a product by integration by parts introduces a minus sign. We have $`D_j\rho_U=g_j E_{j1}`$ and

```math
D_j\sigma=\sqrt{\sigma}\,J_j\sqrt{\sigma}/h_j .
```

Differentiation of the moving bra and ket gives

```math
D_j s_{i1}=-\delta_{ij}s+s_{ij}
+\langle y_i,J_jx\rangle/h_j .
```

After multiplying by $`wf`$, integrate the derivative onto that weight. Its contribution is $`O(\sqrt R)`$ by Cauchy–Schwarz on $`s_{i1}`$. The integrated lower block contributes $`O(R)`$. This proves the first formula.

**Second moments.** Put $`P=|u_1\rangle\langle u_1|`$. Integrate the following expression with the branch weight.

```math
\mathrm{Tr}(K^\dagger P K\,\bar D_i D_j\sigma).
```

The result is $`O(1)`$. Two integrations by parts move both derivatives to $`wf K^\dagger P K`$. Their absolute quadratic forms are bounded by a constant times $`w K^\dagger K`$, using the bounded derivatives of the weights and the rank-one projector. Completeness then gives the estimate.

To expand the same expression directly, take different sites first. After multiplication by $`h_i h_j`$ their sum is

```math
\sqrt{\sigma}\,(J_i^\dagger J_j-\delta_{ij}J_{11})\sqrt{\sigma}.
```

The same-site derivative on a single copy is

```math
\bar D_i D_j \rho_U=g_j(E_{ji}-\delta_{ij}E_{11}).
```

After factoring out the square roots of the state on both sides, this contributes a sum of bounded centered one-site matrices. Centering follows from the zero trace of the derivative. The full-rank hypothesis bounds the inverse square roots.

Here is the uniform error estimate used for these terms. If $`Z`$ is a sum of bounded centered one-site matrices, then for each frame and last ket,

```math
\begin{aligned}
\sum_K |\langle x,Zx\rangle|
 &\le \sqrt{\mathrm{Tr}(\sigma Z^\dagger Z)}\\
 &=O(\sqrt N).
\end{aligned}
```

Indeed $`\sum_K xx^\dagger\le\sigma`$ and the product state cancels cross terms. This also replaces $`J_{11}`$ by $`NaI`$ with total error $`O(\sqrt N)`$. Thus the first ordered moment follows. For the reverse order use the distinct-site terms from $`\bar D_j D_i`$. Operators at different sites commute. The omitted same-site product is now $`E_{i1}E_{1j}=E_{ij}`$, with mean $`\delta_{ij}p_j`$. The same estimate proves the second moment.

## The range constraint

For each fixed branch choose a rank $`d-M`$ projector $`Q`$ annihilating its range, padding the range to dimension $`M`$ as necessary. A fixed-order Gram–Schmidt choice suffices. Let $`B`$ be the lower block of $`U^\dagger Q U`$. It is a positive contraction with smoothly varying entries and bounded derivatives. Also

```math
\mathrm{Tr}\,B=d-M-\langle u_1,Q u_1\rangle .
```

The columns of $`YB`$ are scalar multiples of $`x`$ because $`K^\dagger Q=0`$. The same holds for $`Y\sqrt B`$ since $`B`$ and $`\sqrt B`$ have the same range. The missing space genuinely has the required average size. In fact

```math
s\langle u_1,Q u_1\rangle\le\sum_{j>1}s_{jj}.
```

To see this, the branch state lies in the orthogonal complement of $`Q`$, so its overlap with $`u_1`$ is at most its trace times $`1-\langle u_1,Q u_1\rangle`$. Rearranging even gives the inequality with the full branch trace in place of $`s`$.

## Two square completions

Set $`Z=\sqrt N Y`$. For real coefficients $`c_j`$ let $`T`$ have columns $`c_j J_j x/\sqrt N`$ and let $`T'`$ have columns $`c_j J_j^\dagger x/\sqrt N`$. First use the nonnegative squared norm of $`(Z-T)\sqrt{I-B}`$. This bounds the part of the loss weighted by $`I-B`$ from below by

```math
2\Re\mathrm{Tr}(Z^\dagger T(I-B))
-\mathrm{Tr}(T^\dagger T(I-B)).
```

For the part weighted by $`B`$ there is a stronger option,

```math
\begin{aligned}
\mathrm{Tr}(Z^\dagger Z B)
&\ge 2\Re\mathrm{Tr}(Z^\dagger T B)\\
&\quad-\mathrm{Tr}((T')^\dagger T'\overline B).
\end{aligned}
```

Indeed, put $`A=\sqrt B`$. A column of $`ZA`$ is $`\beta x`$. The real part of its inner product with the corresponding column of $`TA`$ equals that for $`\overline\beta x`$ paired with the same column of $`T'\overline A`$. This follows by conjugating the scalar matrix element of each $`J_j`$. Complete a square for these latter columns and sum. The entrywise conjugation of the weight matters for complex frames. Only $`B`$ and its conjugate occur after summation, so no square root is differentiated.

Apply the rotation identities with entries of the two weights. The coherent contribution in direction $`j`$ has quadratic coefficient $`2h_jc_j-a c_j^2`$ multiplied by $`\mathcal A[s(1-B_{jj})]`$. The other contribution has coefficient $`2h_jc_j-p_j c_j^2`$ multiplied by $`\mathcal A[sB_{jj}]`$. Choose $`c_j=h_j/a`$ in the first square and $`c_j=h_j/p_j`$ in the second. Adding gives

```math
NR\ge C(1-R)+
\sum_{j=2}^d\frac{\mathcal A[sB_{jj}]}{g_j}+o(1).
```

The diagonal weights lie between zero and one. Their sum is $`d-M+o(1)`$ by the range estimate. The least expensive allocation fills the smallest inverse gaps first, namely the indices above $`M`$. This proves the lower coefficient $`C+L_M`$ for the average, hence for worst-case risk. With no range constraint use $`Q=0`$ to recover the collective lower bound.

The [joint encoder](hybrid.md) attains this allocation. Its access to the entire prefix is essential to the scope of that upper bound.
