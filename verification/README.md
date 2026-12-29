# Finite checks

Run all six scripts from the repository root with Python 3, NumPy and SciPy. Each script prints its results and raises an assertion if a comparison fails.

```bash
python3 verification/check_stream.py
python3 verification/check_projection.py
python3 verification/check_directions.py
python3 verification/check_noisy_stream.py
python3 verification/check_gap_bound.py
python3 verification/check_parity.py
```

## One complete experiment

The qubit example uses 81 copies with eigenvalues 0.8 and 0.2. The target Bloch vector points along (2, −3, 6). Measure nine copies in each Pauli basis, order the eigenvectors of the linear estimate, and apply 54 exchanges. The script sums the exact binomial weights of all 1,000 possible count triples using floating-point arithmetic. The comparison uses the same pilot data in both cases.

| Output | Mean infidelity |
| --- | ---: |
| Prepare the pilot's leading eigenvector | 0.124801491 |
| Correct that state with the remaining copies | 0.020869414 |

A scalar recurrence for population and coherence checks the powered channel on every branch. These numbers describe one input orientation and one sample budget.

## Checks of the collision model

- **Three arrivals.** A literal four-qutrit simulation keeps every spent specimen until the end. Its reduced memory state must agree entry by entry with the iterated channel. A complex Fourier basis tests the conjugations.
- **Aligned basis.** A classical population chain checks the output for two spectra, one with repeated lower eigenvalues. The script compares scaled loss after 10,000 exchanges with the predicted leading coefficient.
- **Tilted basis.** A prescribed rotation models one possible basis error. For a spectrum of 0.6, 0.3 and 0.1, scaled loss decreases from 4.147 at 10,000 copies to 3.855 at a million, approaching the prediction of 3.733. This check conditions on the supplied frame. Only the qubit experiment averages over a pilot.

## Check of the memory obstruction

For three four-level inputs, the projection script selects complex subspaces of dimensions one, two and three with fixed random seeds. It constructs directions whose stored components are parallel to a chosen vector. It verifies that the restricted projected squared norm equals the commutator expectation plus the centered reverse squared norm. The latter is positive in each example, so dropping it gives a strict inequality here.

The final diagonal trace comparison uses the product-state mean separately. These examples test the projection algebra. The general claim about all instruments and the limiting error requires the proof.

## Check of the ordered moments

The [sharp bound](../science/converse.md) uses an entrywise conjugate weight in the reverse norm. The third script checks that square on a complex line and obtains slack 4/9. It also builds the three-level example from the measured and coherent prices separately, using exact fractions. This validates the example and the convention for one complex weight. The two integration identities have analytical proofs.

## Noisy memory with immediate release

For the [amplified stream](../science/noisy-stream.md), the new experiment uses the same axis (2, −3, 6)/7 and 81 copies, now with spectrum (3/4, 1/4). The first 52 copies give 6,156 possible pilot count triples. Summing the binomial weights gives these mean losses.

| Output | Infidelity |
| --- | ---: |
| Pilot alone | 0.101857475489 |
| Amplification and damping, no replacements | 0.103584803039 |
| Amplification and damping, replacement probability $`81^{-3/2}`$ | 0.103872632002 |

The asymptotic schedule can lose to the pilot at a small budget. This example uses one axis. A second test checks the affine recursion against explicit two-qubit unitaries, partial traces, replacement patterns and damping operators in 72 cases.

The [gap test](check_gap_bound.py) verifies the polynomial identity on a rational grid larger than the degree in each variable. It also checks 300 complex matrix transitions, including crossings of the cutoff, and a case of equality. For replacement probability $`1/N`$, the finite lower bound on scaled risk is 2.20597635 at 100,000 copies. Its limit is 2.20618433, compared with 1.50488877 from conditioning on the last replacement. These are bounds on the optimum. The [calibration tradeoff](../science/calibration.md) is analytical.

## A decision from two rotations

Run `python3 verification/check_parity.py` with NumPy. For each of the two times in the tilt test at 6,400 copies, the script starts from the original states and rotates them into the same frame. It evolves two separate density matrices by four-dimensional gates and a partial trace. At every step it compares their measured coordinates with the [disk trajectory](../science/parity.md), then checks the contraction estimate with an offset of 80 settings. The exact schedule gives biases about 0.945198 and 0.245900. The shifted one gives about 0.943051 and 0.244419. These are circuit checks at one size. The proof controls the limit.
