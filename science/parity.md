# How a qubit accumulates a binary signal

[Proof map](README.md) · [Excitation exchange](noisy-stream.md#two-scalar-coordinates) · [Matrix check](../verification/check_parity.py)

In purification, a small rotation corrects the direction of a state. In a binary test the same size of rotation can leave almost no signal. Here a second rotation controls how much polarization remains available for the next arrival. We obtain an exact bias for a specified receiver on **mixed** inputs.

## A different output

A fair sign $`\sigma=\pm1`$ is fixed for the whole run. Each of the $`n`$ independent inputs conditional on that sign has Bloch vector $`(\sigma q,0,w_\sigma)`$. Both alternatives are known. Assume $`0\lt q\lt1`$ and put

```math
\lambda=\sqrt{1-q^2},\qquad
w=(w_++w_-)/2,\qquad R=w/\lambda .
```

Take $`w\ge0`$. Physicality gives $`|w_\sigma|\le\lambda`$, so $`0\le R\le1`$. Here $`\lambda`$ denotes a longitudinal coordinate, unrelated to the storage error probability on other pages. The noiseless memory starts at $`(0,0,R)`$. It interacts once with each fresh specimen and discards it. Measure Pauli $`X`$ on the memory and report the measured sign.

**Receiver theorem.** Predetermined real rotations in the two parity planes attain success bias

```math
2\Pr(\text{correct})-1=R\sqrt{1-(1-q^2)^n}.
```

This is the largest bias for this initialization, fixed input frame, sequence of parity rotations without intermediate measurements, and final $`X`$ test. We allow different angles at every arrival. The ceiling also holds for initial longitudinal states of magnitude at most $`R`$. More general initializations and instruments remain open.

## The measured coordinates

Order qubits as memory, specimen. Rotate $`(|01\rangle,|10\rangle)`$ through $`b`$ and $`(|00\rangle,|11\rangle)`$ through $`c`$. Each first vector maps to cosine times itself plus sine times the second. Put $`U=b+c`$ and $`D=b-c`$. The case $`c=0`$ is exactly the [qubit exchange](noisy-stream.md#two-scalar-coordinates), with memory coordinates twice its real coherence and one minus twice its excited population.

Write the memory under sign $`\sigma`$ as $`(\sigma x_\sigma,0,h_\sigma)`$. No control uses these conditional variables. The gate in computational order is

```math
\begin{pmatrix}
\cos c&0&0&-\sin c\\
0&\cos b&-\sin b&0\\
0&\sin b&\cos b&0\\
\sin c&0&0&\cos c
\end{pmatrix}.
```

Conjugate the product state. Summing matrix elements 00–10 and 01–11 gives the new real coherence. Adding the first two diagonal entries and subtracting the last two gives the new longitudinal coordinate. The result is

```math
\begin{aligned}
x'_\sigma &= x_\sigma\cos U+q h_\sigma\sin U,\\
h'_\sigma &= (h_\sigma\cos U-q x_\sigma\sin U)\cos D\\
&\quad +w_\sigma\sin U\sin D .
\end{aligned}
```

For example, the cross term in the second row has coefficient $`-(\sin 2b+\sin 2c)/2`$ multiplying $`q x_\sigma`$. The dependence on $`w_\sigma`$ is additive. Thus the arithmetic means $`x,h`$ obey these very equations with $`w`$ in place of $`w_\sigma`$. The conditional success probabilities are $`(1+x_\sigma)/2`$, so $`x`$ is the bias. This closes two coordinates of the test exactly, even when the spectra differ. Averaging the input states independently at each arrival would destroy the shared sign.

With only the [purification angle](stream.md#correct-the-state) $`b=1/(ng)`$ for fixed gap $`g>0`$ and $`c=0`$, the first row gives $`|x_n|\le nq|\sin b|\le q/g`$. It vanishes for $`q=O(n^{-1/2})`$. This calculation tests one specific schedule.

## An invariant disk

Let $`L^2=x^2+h^2`$. By Cauchy–Schwarz on the second row,

```math
(x')^2+(h')^2
\le (1-\lambda^2\sin^2 U)L^2+w^2\sin^2 U .
```

Indeed the squares of $`x'`$ and $`h\cos U-qx\sin U`$ sum to $`(\cos^2 U+q^2\sin^2 U)L^2`$. Hence $`L\le R`$ is invariant. The first row now gives

```math
(x')^2\le x^2+q^2 h^2\le\lambda^2 x^2+q^2 R^2.
```

Starting at $`x=0`$, iteration proves the ceiling. One angle must maximize the next signal, and the other must preserve the disk radius.

## Attaining both equalities

Set $`H_j=\lambda^j`$ and $`S_j=\sqrt{1-H_j^2}`$. For $`j=1,\ldots,n`$ choose first-quadrant angles by

```math
\begin{aligned}
(\cos U_j,\sin U_j)&=(S_{j-1},qH_{j-1})/S_j,\\
(\cos D_j,\sin D_j)&=(\lambda S_{j-1},q)/S_j .
\end{aligned}
```

Both numerators have norm $`S_j`$. Apply $`b_j=(U_j+D_j)/2`$ and $`c_j=(U_j-D_j)/2`$. The first gate is a signed exchange with $`b_1=\pi/2`$ and $`c_1=0`$. Later $`c_j`$ is negative. The even rotation can change excitation number. The detector assumes unrestricted gates and a known phase frame.

Induct from $`R(0,1)`$. At step $`j`$ the point $`R(S_{j-1},H_{j-1})`$ gives $`x'=RS_j`$. The pair dotted with $`(\cos D_j,\sin D_j)`$ in the second row is

```math
\frac{R\lambda H_{j-1}}{S_j}(\lambda S_{j-1},q).
```

Thus $`h'=RH_j`$, proving the formula. For $`w_+=w_-=\lambda`$ this recovers the pure-state overlap rule. The [choice of gate on the other input directions](../references/RELATED_WORK.md#binary-compression) matters for mixed states.

## Uniformly weak interactions

Suppose $`nq^2\to\alpha^2>0`$ and $`w\to r`$. Use the same physical initial state, but take settings $`j=m+1,\ldots,m+n`$ with $`m=\lceil\sqrt n\rceil`$. There are still exactly $`n`$ arrivals. Since $`(1-q^2)^{-j}\ge 1+jq^2`$,

```math
\sin^2 U_j\le\sin^2 D_j
=\frac{q^2}{1-(1-q^2)^j}\le q^2+1/j .
```

Both gate angles are uniformly $`O(n^{-1/4})`$. The mean update contracts Euclidean differences by the disk calculation with the additive term canceled. Starting at $`R(0,1)`$ instead of the mathematical reference $`R(S_m,H_m)`$ costs at most

```math
R\sqrt{2(1-H_m)}\le q\sqrt{2m}=o(1)
```

in the final bias. Since $`H_{m+n}^2\to e^{-\alpha^2}`$, both schedules attain the same limit $`r\sqrt{1-e^{-\alpha^2}}`$. Only one qubit persists. The controller needs the known parameters and an arrival counter. There is no pilot, retained specimen, herald or sign label. The ideal circuit uses two plane rotations per arrival. Uniform operator error $`o(1/n)`$ per gate suffices by telescoping for an unchanged limit.

## From a tilt to a reversal

In [Quantum Mpemba Readout](https://github.com/GoGoKo699/Quantum-Mpemba-Readout/blob/bcded5bfd16010b551e5edfeacd69f5647e9684d/science/README.md), a batch comes either from equilibrium $`(0,0,r)`$ or a known tilt $`(z,0,r)`$ with $`z=v/\sqrt n`$ and $`r=0.999`$. Rotate the midpoint onto the positive longitudinal axis. Then $`w=\sqrt{r^2+z^2/4}`$, $`q=rz/(2w)`$ and $`w_\pm=w\pm z^2/(4w)`$. The two spectra genuinely differ. The theorem gives a limiting bias of $`r\sqrt{1-e^{-v^2/4}}`$.

At $`v=3`$ this exceeds 0.944887. The separate population test tends to a value below 0.942633. At $`v=1/2`$, [even unrestricted readout](https://github.com/GoGoKo699/Quantum-Mpemba-Readout/blob/bcded5bfd16010b551e5edfeacd69f5647e9684d/science/joint.md#crossing-certificates) puts the tilt below the population score asymptotically. The [one-qubit reversal](https://github.com/GoGoKo699/Quantum-Mpemba-Readout/blob/f3177fae9f9e09125212fbb7c53c260aaf3069c9/science/memory.md) combines those bounds with the classical-record converse. This changes the output to a decision about a known pair. The purification theorems still concern a physical output for an unknown direction.
