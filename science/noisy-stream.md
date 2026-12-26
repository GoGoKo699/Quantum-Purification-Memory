# Amplify the exchange and damp once

The [storage threshold](noisy-memory.md) uses the [learned-frame exchange](stream.md) with a larger angle. Damping at the end scales the desired amplitude back by $`1/L`$ and suppresses any population injected by a memory replacement by $`1/L^2`$. The price is a bias even on runs with perfect storage. We calculate both effects here for the qubit spectrum $`(3/4,1/4)`$.

## From the pilot to the output

Write $`N`$ for the **total** number of copies on this page. Split the first $`m`$ as evenly as possible among the three Pauli measurements, assigning any extra shots in $`X,Y,Z`$ order. Let $`w`$ be twice the vector of sample means. Normalize it to obtain the estimated axis, using the positive $`Z`$ axis on a tie at zero. Store the counts classically.

In the estimated frame the target has coordinates $`(a,x)`$ with $`a=\sqrt{1-x^2}`$ and $`0\le x\le1`$. We take the second amplitude real by a phase convention for the calculation. The exchange commutes with a common rephasing of the memory and specimen, and the damping respects that phase. No unknown phase is needed by the circuit. Write $`t=ax`$. The specimen has excited population $`q=1/4+x^2/2`$ and coherence $`t/2`$.

For true unit Bloch axis $`u`$, the pilot loss $`x^2`$ is one quarter of the squared distance between the estimated and true axes. Normalization at most doubles the distance from $`w`$ to $`u`$, including the tie case. Since $`\mathbb E w=u`$, bounded independent observations and Hoeffding's inequality give, uniformly in the axis,

```math
\mathbb E x^k=O(m^{-k/2})\qquad(k>0\text{ fixed}).
```

Set $`M=N-m`$, choose $`L\ge1`$, and put $`h=L/M`$, $`\eta=Mh^2=L^2/M`$. Initialize the memory in the estimated ground state **at the first correction arrival**. For each of the $`M`$ remaining qubits, rotate it into the estimated frame, apply the following unitary with memory first, and discard the specimen.

```math
U=\exp\bigl(2h(|10\rangle\langle01|-|01\rangle\langle10|)\bigr).
```

Only the $`M-1`$ internal correction gaps can affect the result. The pilot carries no quantum information across gaps. Immediately after the last exchange, damp once with Kraus operators

```math
K_0=|0\rangle\langle0|+L^{-1}|1\rangle\langle1|,
\qquad K_1=\sqrt{1-L^{-2}}\,|0\rangle\langle1|.
```

Restore laboratory coordinates and output on every run. There is no final storage channel. Apart from the current specimen and temporary operations within an arrival, only one qubit persists.

## Two scalar coordinates

Let $`e,c`$ be the excited population and real coherence of the memory, initially zero. Multiplying the two-qubit matrices and tracing out the specimen gives the exact exchange $`T`$. With $`C=\cos(2h)`$ and $`S=\sin(2h)`$ it acts by

```math
e'=C^2e+S^2q+SCtc,\qquad
c'=Cc+\tfrac12 St(1-2e).
```

An unflagged gap sends $`(e,c)`$ to $`((1-\lambda)e+\lambda/2,(1-\lambda)c)`$. The final loss as a function of the coordinates **before** damping is

```math
\ell(e,c)=x^2+(1-2x^2)e/L^2-2tc/L.
```

The [finite check](../verification/check_noisy_stream.py) compares these formulas with explicit quantum operations and a sum over replacement histories.

## Perfect storage on the correction gaps

Compare $`T`$ with the ideal rotation $`V`$ of the memory ket through angle $`ht`$. In coordinates $`(e-1/2,c)`$ this is an orthogonal rotation with first row $`(\cos(2ht),\sin(2ht))`$. Starting from the ground state, $`V^M`$ gives $`e=\sin^2 z`$ and $`c=\sin(2z)/2`$ for $`z=Lt`$. Its damped loss is

```math
\begin{aligned}
B(x)&=x^2+(1-2x^2)\sin^2 z/L^2-t\sin(2z)/L\\
&=(L^2-1)x^4+O(L^4x^6).
\end{aligned}
```

Indeed, the terms through second degree in $`t`$ give $`-x^4+2x^6`$, and the next terms give $`(1+2x^2/3)L^2t^4`$. Bounded trigonometric derivatives make the remainder uniform even for a poor pilot. In particular the mean bias is $`O(L^2/m^2+L^4/m^3)`$.

The incoherent contribution requires separate control of population and coherence. Suppose $`\eta\le1`$, as holds eventually for the schedules below. Expanding both steps through second order on any physical memory state $`y=(e,c)`$ gives

```math
Ty-Vy=h^2\left[(1-4e,-2c)+O(x^2+h)\right].
```

Here the linear terms agree, the exchange quadratic terms are $`(4q-4e,-2c)`$, and the ideal quadratic terms are $`O(t^2)`$. Errors use Euclidean norm. Since $`V`$ preserves distances, after any $`j\le M`$ exchanges the exact point differs from the ideal one by $`O(jh^2)`$. Thus on this path $`e_j=O((Lx)^2+\eta)`$ and $`c_j=O(Lx+\eta)`$.

To add the local differences exactly, transport $`Ty_j-Vy_j`$ by the linear part of $`V^{M-1-j}`$ and sum for $`0\le j\lt M`$. Each transport angle has magnitude at most $`2Lx`$. Its sine is $`O(Lx)`$ and its cosine differs from one by $`O((Lx)^2)`$. Using $`h\le\eta`$ gives

```math
\begin{aligned}
e_M-\sin^2 z&=\eta\left[1+O((Lx)^2+\eta)\right],\\
c_M-\tfrac12\sin(2z)&=O\left(\eta(Lx+\eta)\right).
\end{aligned}
```

For the second line one can bound the first component of each local difference by $`O(h^2)`$ directly. Inserting both lines into $`\ell`$ gives $`B(x)+[1+O((Lx)^2+\eta)]/M`$, since $`\eta Lx\le(\eta^2+(Lx)^2)/2`$. The factor $`\eta/L^2=1/M`$ explains why amplifying the exchange preserves the leading coefficient. Averaging over the pilot, the risk without replacements is

```math
R_0=\frac1M+(L^2-1)\mathbb E x^4
+O\left(\frac{L^4}{m^3}+\frac{L^2/m+\eta}{M}\right).
```

## What a replacement costs

The probability of at least one relevant replacement is $`p=1-(1-\lambda)^{M-1}`$. On such a path start the calculation again at its last replacement. The ideal rotation leaves $`(1/2,0)`$ fixed, so the same one-step estimate puts the final coordinates within $`O(\eta)`$ of that point, uniformly over the remaining number of arrivals. Independence leaves the pilot distribution unchanged. Using $`2\eta x/L\le x^2+\eta^2/L^2`$ gives the conditional mean loss and the unconditional risk

```math
R_{\mathrm{hit}}=\frac1{2L^2}+O(1/m+1/M),
\qquad R=(1-p)R_0+pR_{\mathrm{hit}}.
```

When $`p=0`$ the second term is omitted. The receiver never learns whether a replacement occurred. The decomposition only calculates the mean.

## The proposed powers

Take $`\lambda=N^{-3/2}`$, $`m=\lfloor N^{9/10}\rfloor`$ and $`L=N^{1/3}`$. The mean bias is $`O(N^{-17/15})`$ and the replacement contribution $`pR_{\mathrm{hit}}`$ is $`(\tfrac12+o(1))N^{-7/6}`$. Both are smaller than $`1/N`$.

For this particular Pauli pilot the worst-axis expansion is

```math
N\sup_u R
=\frac{N}{M}+72 N^{-2/15}+\tfrac12 N^{-1/6}
+O(N^{-7/30}).
```

To verify the coefficient, put $`Q=I-uu^\top`$, $`d=w-u`$ and $`A=3\,\mathrm{diag}(4-u_i^2)`$. Normalization gives $`x^2=\|Qd\|^2/4+O(\|d\|^3)`$ by expansion near zero and boundedness away from it. The covariance of $`d`$ is $`A/m+O(m^{-2})`$. In its fourth moments only paired observation indices or four identical indices survive centering. The latter and the corresponding repeated terms in the pairings cost $`O(m^{-3})`$ because each mean uses order $`m`$ observations. Consequently, with $`H=QAQ`$,

```math
\mathbb E x^4=
\frac{(\mathrm{Tr}\,H)^2+2\mathrm{Tr}(H^2)}{16m^2}
+O(m^{-5/2}).
```

The error includes the fifth absolute moment of $`d`$. The two tangent eigenvalues of $`H`$ are at most 12 and both equal 12 on a coordinate axis. Thus the largest leading coefficient is 72. Substitution into $`R_0`$ gives the stated remainder from $`L^2/m=N^{-7/30}(1+o(1))`$. Also $`p=(M-1)\lambda+O((M\lambda)^2)`$, so replacing $`M`$ by $`N`$ in the leading replacement contribution costs only $`O(N^{-4/15})`$ after scaling. The slow decay and the factor 72 matter at finite budgets. At $`N=81`$ the [enumerated example](../verification/README.md) does slightly worse than the pilot alone.

## All vanishing total replacement probabilities

For any sequence $`N\lambda\to0`$ set

```math
b=(N\lambda+N^{-1})^{1/4},\qquad
m=\lfloor Nb\rfloor,\qquad L^2=Nb^3.
```

Then $`b\to0`$, $`m\to\infty`$, $`L\ge1`$ for large budgets and $`\eta=O(b^3)`$. The pilot fraction is at most $`b`$, and $`L^2/m=O(b^2)`$. After multiplication by $`N`$ the two bias bounds cost $`O(b+b^3)`$. Even the leading replacement term costs only $`O(N\lambda/b^3)=O(b)`$. Hence $`N\sup_u R=1+O(b)`$. The [converse and filter comparison](noisy-memory.md) explain the role of the memory and why the restart filter has a different noise scale.
