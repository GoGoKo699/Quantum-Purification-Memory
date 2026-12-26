# Why dropping even one level costs accuracy

This shorter proof gives a strict penalty. It does not give the [sharp penalty](converse.md). Its advantage is that it exhibits the obstruction directly on the quantum memory, even when the final specimen participates in the output.

## A tangent vector the memory cannot keep

Randomize a strategy by applying the same Haar rotation to each new specimen, undoing the rotation on the output. The rotation can be stored classically. This makes the channel covariant without increasing worst-case risk. Evaluate it at $`D^{\otimes n}=\tau`$, where diagonal phases force a diagonal output with probabilities $`q_j`$. Let $`R=1-q_1`$ and take a sequence with $`R=O(1/n)`$, as larger scaled risks need no bound.

Refine the encoder and decoder into Kraus operators. For each pair the full Kraus map has the form

```math
W=F(E\otimes I),\qquad \mathrm{rank}(E)\le M .
```

The identity acts on the last copy. Integrals over records are implicit, as in the [general branch argument](converse.md). Define $`x=\sqrt\tau W^\dagger e_1`$ and $`y_j=\sqrt\tau W^\dagger e_j`$. Summing over branches gives $`\sum xx^\dagger\le\tau`$ and $`\sum\|y_j\|^2=q_j`$.

Write $`J_j`$ for the sum of $`|e_j\rangle\langle e_1|`$ on all sites. Differentiate covariance along the complex rotation from level 1 to level $`j`$. Equivalently, differentiate the channel on $`[J_j,\tau]`$ by linear extension from skew-Hermitian generators. The output derivative has entry $`q_1-q_j`$ in position $`(j,1)`$. Since each differentiated input contributes $`g_j|e_j\rangle\langle e_1|`$,

```math
\sum_W\langle y_j,J_j x\rangle
=\frac{\sqrt{a p_j}}{g_j}(q_1-q_j).
```

Also $`\sum_W\|J_j x\|^2\le n a`$ by the product-state expectation of $`J_j^\dagger J_j`$. Set $`c_j=\sqrt{p_j/a}/g_j`$. Expand the square to obtain

```math
\begin{aligned}
nR&\ge C-O(R)\\
&\quad+\sum_W\sum_{j=2}^d
\left\|\sqrt n\, y_j-\frac{c_j}{\sqrt n}J_j x\right\|^2 .
\end{aligned}
```

Thus optimal performance would require storing all these rotated vectors at once.

## Remove the final specimen

For each branch take components in the last site's standard basis. Every component of $`x`$ and each $`y_j`$ lies in the same prefix subspace

```math
S=(\sqrt D)^{\otimes(n-1)}\mathrm{ran}(E^\dagger).
```

The last-site term of $`J_j`$ merely mixes these components. Projecting the square onto $`S^\perp`$ therefore removes that term exactly. For a component $`z`$ of $`x`$ let $`H_j`$ be the corresponding sum on the prefix. It remains to bound

```math
\frac{1}{n}\sum_{j=2}^d
\|P_{S^\perp}c_j H_j z\|^2 .
```

For nonzero $`z`$, choose $`d-M`$ orthonormal vectors $`v`$ in the kernel of the map

```math
v\mapsto P_{S\cap z^\perp}\sum_{j=2}^d c_jv_j H_jz .
```

This is possible since the output dimension is at most $`M-1`$. Restrict the squared column norm to these input directions. For each one let $`w=\sum_{j=2}^d c_jv_je_j`$ and $`H=\sum_{j=2}^d c_jv_j H_j`$. Its stored component is parallel to $`z`$. Hence

```math
\begin{aligned}
\|P_{S^\perp}Hz\|^2
 &=\min_{\alpha}\|(H-\alpha I)z\|^2\\
 &\ge \langle z,[H^\dagger,H]z\rangle .
\end{aligned}
```

The difference is the analogous nonnegative centered norm for the adjoint. The commutator is the sum over prefix sites of

```math
\|w\|^2|e_1\rangle\langle e_1|-|w\rangle\langle w|.
```

## Sum over the branches

The directions can depend on the branch and the final basis index. Nevertheless, the sum of $`zz^\dagger`$ over all these indices is dominated by the prefix product state. For each matrix unit, center its prefix sum by subtracting the product mean. Cauchy–Schwarz bounds the sum of absolute expectations on the vectors $`z`$ by its root second moment, of order $`\sqrt n`$. Since there are only a fixed number of entries and the coefficients are bounded, division by $`n`$ makes the total replacement error vanish. Zero components contribute zero.

The mean per site in direction $`v`$ is $`\sum_{j=2}^d c_j^2 g_j|v_j|^2`$. The sum over orthonormal directions is at least the sum of the smallest $`d-M`$ diagonal weights, since the total weight assigned to any index is at most one. The total mass of the vectors is $`q_1\to1`$. Thus

```math
\liminf nR\ge C+\sum_{j=M+1}^d\frac{p_j}{a g_j}.
```

Full rank makes each missing direction expensive. Dropping the centered adjoint norm lost information, however. For the [three-level example](model.md#three-levels) with two memory levels this argument adds only one third. The [two ordered moments](converse.md#rotation-identities) raise that penalty to two.
