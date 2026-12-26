# When one more memory level helps

Suppose a receiver gets many identical qubits with eigenvalues 0.8 and 0.2. It must hand back one qubit near the dominant eigenvector. The direction is unknown, so simply preparing the more likely basis state is impossible until the receiver learns which basis to use.

## A small rotation

Imagine an approximate basis in which the true leading vector is tilted through a real angle $`\theta`$. The off-diagonal entry of the state in that basis is

```math
(0.8-0.2)\sin\theta\cos\theta .
```

To first order this is $`0.6\theta`$. The ideal correction divides that entry by 0.6. A weak exchange with one incoming specimen performs a small fraction of this correction on the memory. After $`N`$ specimens the shifts add up to the desired angle. When the basis is already correct, a specimen still puts unwanted population into the memory with probability

```math
0.2\sin^2\bigl(1/(0.6N)\bigr)
```

on the first step. Adding the leading terms gives a loss near $`0.2/(0.6^2 N)`$. The [channel calculation](../science/stream.md#the-noise-calculation) justifies this even when the pilot has a small error and the steps act on an evolving memory.

**Check the scale.** A pilot angle of order $`n^{-3/8}`$ is much larger than $`n^{-1/2}`$. Why can it still work? The rotation corrects the linear error. The residual amplitude is at most quadratic in the pilot error, so the associated loss has order at most $`n^{-3/2}`$. Without the correction, the pilot alone could leave loss of order $`n^{-3/4}`$.

## Two prices for one direction

Let $`E_{12}`$ transfer level 2 into level 1. First apply it and then its adjoint. The product $`E_{21}E_{12}`$ selects level 2, of weight 0.2. In the opposite order $`E_{12}E_{21}`$ selects level 1, of weight 0.8. These weights give two different prices after division by the squared gap.

| What crosses one cut | Coefficient |
| --- | ---: |
| Classical record | 0.8 / 0.36 ≈ 2.222 |
| One qubit | 0.2 / 0.36 ≈ 0.556 |

The saving is the reciprocal of 0.6. Both devices can receive a last qubit. To see why that does not eliminate the gap, imagine factoring each branch of the receiver through its memory. A missing output direction forces the corresponding input vector to be parallel to the reference vector in that branch. Only then can we conjugate a scalar expectation and reverse the operator order. The [square completions](../science/converse.md#two-square-completions) turn that observation into a bound.

## Why the angles differ

Now take the three populations 0.6, 0.3 and 0.1. Suppose the tilt is toward the third level. The off-diagonal entry is about $`0.5\theta`$. Using the first gap, 0.3, to correct both directions would produce about $`5\theta/3`$. That leaves an error linear in the original tilt. A second calibrated angle avoids this failure.

**Which direction gets a spare level?** With only two levels to pass across one cut, keep the reference and the direction toward population 0.3. It saves 1/0.3, more than the 1/0.5 available from keeping the other direction. The remaining coefficient is

```math
\frac{0.3}{0.3^2}+\frac{0.6}{0.5^2}=\frac{86}{15}.
```

This allocation needs a way to learn one direction without erasing the other. The [joint encoder](../science/hybrid.md) uses a pair of measuring pointers for the direction that will become classical. Its proof accounts for the first reading disturbing the second.

## Where the argument ends

A receiver that stores those pointers between arrivals must count them. The joint encoder is allowed to keep the entire prefix until the final handoff. Its optimal coefficient provides a lower bound for the stricter stream. Only at full memory has the [sequential construction](../science/stream.md) matched that bound here.

Try the [finite checks](../verification/README.md). The 81-copy example includes the chance of a poor pilot. The tilted three-level example fixes the pilot error by hand. They answer different questions.

## A noisy memory calculation

Change the spectrum to (3/4, 1/4). The gap is 1/2 and the collective error coefficient is $`(1/4)/(1/2)^2=1`$. Suppose the pilot axis happens to be exact. Each small exchange through angle $`2L/M`$ then injects about $`L^2/M^2`$ excited population into an initially aligned memory. Over $`M`$ arrivals this costs about $`L^2/M`$ when that quantity is small. Final damping with survival $`1/L^2`$ brings the contribution back to $`1/M`$.

Now tilt the axis. The amplitude transferred is linear in the angle, and damping multiplies that amplitude by $`1/L`$. The first-order correction therefore survives. The [higher-order bias](../science/noisy-stream.md#perfect-storage-on-the-correction-gaps) is the reason to spend copies on the pilot.

**Try the converse.** A fresh copy has ordered scores 1 and 1/3. Put $`t=3/4`$ in the [gap weight](../science/noisy-memory.md#a-finite-bound-without-flags). The first score receives weight $`7/32`$, so this copy contributes at most $`23/48`$ when its remaining storage multiplier is 3/4. The final copy contributes one. A penalty after the output would change this last term.
