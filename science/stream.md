# Weak exchanges in a learned basis

The receiver first spends a small fraction of its copies finding a rough axis. It then uses **all** remaining copies to correct every transverse amplitude of one retained system. An exchange supplies a coherent shift proportional to its angle. Its incoherent cost is quadratic in that angle. Adding many small shifts keeps this cost of order inverse sample count.

Use the [model and notation](model.md). Take $`m=\lfloor n^{3/4}\rfloor`$ pilot copies and $`N=n-m`$ correction copies. The formulas below apply for sufficiently large budgets. At very small budgets the receiver can always return one raw copy.

## Find the frame

Measure the standard basis probabilities and, for each pair of coordinates, the Hermitian real and imaginary parts of the matrix unit between them. Allocate the pilot as evenly as possible over this fixed list. Each observable is measured separately by a two-level basis change followed by standard readout. The sample means give a Hermitian linear estimate $`\widehat\rho`$. It can be diagonalized even if it has a negative eigenvalue.

Order its eigenbasis by decreasing estimated eigenvalue, resolving ties by a fixed rule. In this frame denote the true density matrix by $`\rho`$ and write $`\delta=\|\rho-D\|`$ in operator norm. Weyl's eigenvalue perturbation inequality and the triangle inequality give

```math
\delta\le 2\|\widehat\rho-\rho_{\mathrm{lab}}\| .
```

The right side uses the original laboratory frame. Each estimate is an average of bounded independent variables. Applying Hoeffding's inequality to the real entries and bounding operator norm by dimension times maximum entry gives constants depending only on the dimension such that

```math
\Pr(\delta>s)\le K\exp(-c m s^2).
```

In particular $`\mathbb E\delta^4=O(m^{-2})`$ by integration. This step uses no stability of individual lower eigenvectors.

Set $`t_j=\rho_{j1}/g_j`$. Choose the phase of the target vector $`v`$ to make its first component real and nonnegative. The lower block of $`(aI-D)v=(\rho-D)v`$ has inverse gap at most $`1/g_2`$ on the left. Thus the lower part of $`v`$ is $`O(\delta)`$ and the first component is $`1+O(\delta^2)`$. Substituting the first basis vector on the right gives

```math
v=e_1+\sum_{j=2}^d t_j e_j+O(\delta^2).
```

The same uniform bounds hold after enlarging constants away from the small-error region.

## Correct the state

Initialize the memory to $`e_1`$ in frame coordinates. Rotate each new specimen into the pilot frame. Write $`E_{ij}=|e_i\rangle\langle e_j|`$ and put the memory first. On the two systems apply $`\exp(G/N)`$ where

```math
G=\sum_{j=2}^d
\frac{E_{j1}\otimes E_{1j}-E_{1j}\otimes E_{j1}}{g_j}.
```

Discard the specimen. Repeat with the same angles, then map the retained state back to laboratory coordinates. Each summand rotates the plane spanned by $`|1j\rangle`$ and $`|j1\rangle`$ through angle $`1/(N g_j)`$. All planes are disjoint. No access to a state-preparation inverse or oracle for the true basis is used.

A common angle would generally fail. Under a small rotation mixing levels 1 and 3 by angle $`\theta`$, the first-order amplitude supplied with gain $`1/g_2`$ is $`(g_3/g_2)\theta`$. A fixed mismatch can leave a loss of order $`1/m`$, larger than the target order.

## The noise calculation

Condition on the pilot. For $`h=1/N`$ let $`T_h`$ be one exact exchange followed by tracing out the specimen. Define

```math
B=\sum_{j=2}^d(t_j E_{j1}-\overline{t_j} E_{1j}),
\qquad V_h(X)=e^{hB}Xe^{-hB}.
```

The first derivative of the exact step is $`[B,X]`$ by taking the partial trace of the joint commutator. The Taylor expansion through second order gives

```math
T_h-V_h=h^2\bigl(F+O(\delta+h)\bigr),
```

```math
F(X)=\tfrac12\mathrm{Tr}_2[G,[G,X\otimes D]].
```

Here and below the map norm is induced by trace norm on Hermitian inputs. The joint quadratic term is linear in the specimen and replacing it by its diagonal reference costs $`O(\delta)`$. The ideal quadratic term is $`O(\delta^2)`$. The two bounded generators give uniform cubic remainders for this fixed spectrum.

Both channels contract trace norm on Hermitian inputs. For any $`0\le k\le N`$, telescoping from the identity bounds the distance of either power from the identity by $`O(\delta+h)`$. Therefore in the sum

```math
T_h^N-V_h^N
=\sum_{k=0}^{N-1} T_h^{N-1-k}(T_h-V_h)V_h^k
```

one can replace the exterior powers by the identity at total cost $`O(h\delta+h^2)`$. With $`P_j=E_{jj}`$ this yields

```math
T_h^N(P_1)=V_1(P_1)+hF(P_1)+O(h\delta+h^2).
```

On a diagonal specimen each occupied lower level transfers population with probability $`\sin^2(h/g_j)`$. Reading off the quadratic coefficient gives

```math
F(P_1)=\sum_{j=2}^d\frac{p_j}{g_j^2}(P_j-P_1).
```

The ideal vector $`e^B e_1`$ agrees with the target through first order. Its squared perpendicular norm is $`O(\delta^4)`$. Testing the noise term against the true target instead of $`P_1`$ costs $`O(h\delta)`$. Conditional infidelity is thus

```math
\frac{C}{N}+O\left(\delta^4+\frac{\delta}{N}+\frac1{N^2}\right).
```

Averaging uses $`m^{-2}=o(1/n)`$ and $`N/n\to1`$. This proves the uniform leading coefficient, including when the lower spectrum has ties.

## Circuit and resource accounting

The stream uses exactly the supplied copies, with no retries. Apart from the current specimen, one qudit persists. The pilot uses a fixed list of projective settings and $`O(d^2\log n)`$ classical counter bits. The controller diagonalizes one classical matrix and computes a basis change once. It can retain just the counts and regenerate that rotation. Ideal real arithmetic and rotations are the convention here.

Each correction uses one basis change and $`d-1`$ two-level exchanges. A QR elimination decomposes a basis change into at most $`d(d-1)/2`$ two-level rotations plus diagonal phases. To see this, eliminate subdiagonal entries column by column with plane rotations. A triangular unitary is diagonal. Reverse the eliminations for the final frame change. At fixed dimension the ideal gate count is linear in the copy count. Binary encoding can act as the identity on unused coordinates. A two-level gate can follow a Gray path between its two strings, use controlled swaps to make them adjacent, perform one controlled rotation and undo the swaps. Temporary controls are cleared before discarding a specimen.

If implemented gates have uniform operator error $`o(n^{-2})`$ at fixed dimension, telescoping the circuit gives $`o(1/n)`$ additional trace distance, sufficient to preserve the coefficient. Classical synthesis must achieve the same precision on every branch. This is a sufficient tolerance, with no claim of optimal compilation cost or tolerance to persistent noise.

Next, the [projection proof](projection.md) shows why one cannot remove even one of the retained levels for free.
