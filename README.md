# Quantum purification memory

**How much quantum memory does it take to purify a stream of noisy copies as accurately as a processor that can hold them all?** One register the size of the output is enough. Removing even one of its levels increases the leading error, however much classical information the receiver keeps.

The target is the leading eigenvector of an unknown state. The receiver gets a fixed number of independent copies and must return one physical system on every run. The dimension and full-rank spectrum are fixed and known. The largest eigenvalue is simple. Accuracy means worst-case mean infidelity over choices of eigenbasis.

## How much storage noise can one qubit tolerate?

For qubits with spectrum $`(3/4,1/4)`$, suppose each gap independently replaces the memory by $`I/2`$ with probability $`\lambda`$, without a flag. With $`N`$ copies, the optimal loss remains $`(1+o(1))/N`$ **exactly when** $`N\lambda\to0`$. A known upper bound on the rate suffices if it also meets this condition. At $`\lambda=1/N`$ the leading coefficient is at least 2.20618.

The [noisy stream](science/noisy-stream.md) amplifies a small rotation and damps the memory once at the end. At $`\lambda=N^{-3/2}`$ it reaches coefficient one. [Quantum Weak-Swap Purification](https://github.com/GoGoKo699/Quantum-Weak-Swap-Purification) explains why its one-qubit restart filter instead faces an error floor of order $`N^{-3/4}`$ under the same gap noise. The [threshold proof](science/noisy-memory.md) covers arbitrary adaptive receivers. The [calibration bound](science/calibration.md) explains why access to a noise scale matters.

## Can the same qubit detect a tilt?

[Quantum Mpemba Readout](https://github.com/GoGoKo699/Quantum-Mpemba-Readout) asks when a coherent tilt becomes harder to distinguish from equilibrium than a population error. For this binary decision, rotate both the odd and even parity pairs of the memory and each arriving qubit. Discard the arrival and measure the memory once at the end. The [exact bias](science/parity.md) explains why one noiseless qubit can reveal the reversal even when every interaction is weak. The hypotheses are known here. Purification has to learn an unknown direction and return a state.

## A three-level example

Take populations 0.6, 0.3 and 0.1. Imagine processing all but the last specimen together, then having to pass a memory and a classical message to a decoder holding that final specimen. The table gives the exact limiting value of the number of copies times the infidelity.

| Coherent levels passed | Leading error coefficient | What the encoder preserves |
| ---: | ---: | --- |
| 1 | 9.067 | Classical estimates of both directions |
| 2 | 5.733 | Coherence with the closer level |
| 3 | 3.733 | Coherence with both levels |

Each direction saved coherently reduces the coefficient by the inverse of its spectral gap. The smaller gap is 0.3, so the first extra level saves about 3.333. The next saves 2.

When the same limit applies **between every two arrivals**, each entry remains a lower bound. The last row is attainable by a stream. The exact streaming coefficients with one and two levels in this example remain open here.

## Purify one copy at a time

1. Use a vanishing fraction of the copies for a rough estimate of the eigenbasis. Keep the outcome counts classically.
2. Start one memory register along the estimated top direction. For each remaining specimen, weakly exchange excitations between the register and that specimen. The rotation angles depend on the inverse spectral gaps.
3. Discard each spent specimen. Return the memory in the laboratory basis. There are no rejected runs.

For $`d`$ levels with ordered populations $`p_1>p_2\ge\cdots\ge p_d>0`$, put $`g_j=p_1-p_j`$. The stream attains the known collective coefficient

```math
C=\sum_{j=2}^d\frac{p_j}{g_j^2}.
```

The minimum persistent quantum dimension is exactly $`d`$, separate from the current specimen. If only the last handoff is constrained to $`M`$ levels, the exact coefficient is

```math
C+\sum_{j=M+1}^d\frac{1}{g_j}.
```

These dimension bounds assume noiseless memory and a fixed spectrum. The separate [storage theorem](science/noisy-memory.md) treats the two-level example above.

## Reading routes

- [Scientific account](science/README.md) · [Model and theorems](science/model.md) · [Streaming circuit](science/stream.md)
- [Why one level matters](science/projection.md) · [Exact lower bound](science/converse.md) · [Matching joint encoder](science/hybrid.md)
- [Prior work](references/RELATED_WORK.md) · [Bibliography](references/references.bib)
- [Worked tutorial](learning/TUTORIAL.md) · [30 milestones](learning/MILESTONES.md) · [Watrous bridge](learning/WATROUS_BRIDGE.md) · [Reading guide](llms.txt)

## Reproduce the examples

With Python 3, NumPy and SciPy, run

```bash
python3 verification/check_stream.py
python3 verification/check_projection.py
python3 verification/check_directions.py
python3 verification/check_noisy_stream.py
python3 verification/check_gap_bound.py
python3 verification/check_parity.py
```

The [verification guide](verification/README.md) separates an exact enumeration of qubit measurement outcomes from conditional simulations and algebra checks. In the noiseless 81-copy example with spectrum (0.8, 0.2), the mean infidelity after the pilot is 0.1248. Correcting that state with the remaining copies brings it to 0.0209.

## Purpose and contact

This repository serves as a record of the work and a guide for the author’s self-directed learning. For discussion or potential collaboration, please contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).
