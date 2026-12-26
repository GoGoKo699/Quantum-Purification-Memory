"""Check amplified exchange, unflagged replacement and final damping."""

from itertools import product
from math import comb, cos, floor, sin, sqrt

import numpy as np
from numpy.testing import assert_allclose
from scipy.linalg import expm


def scalar_loss(x2, copies, gain, rate):
    """Exact affine recursion on excited population, real coherence and one."""
    t = sqrt(x2 * (1 - x2))
    q = 0.25 + x2 / 2
    angle = 2 * gain / copies
    c, s = cos(angle), sin(angle)
    exchange = np.array([[c*c, c*s*t, s*s*q], [-s*t, c, s*t/2], [0, 0, 1]])
    storage = np.array([[1-rate, 0, rate/2], [0, 1-rate, 0], [0, 0, 1]])
    # No storage before initialization or after the last specimen.
    e, coherence, _ = np.linalg.matrix_power(exchange @ storage, copies - 1) @ exchange[:, 2]
    return x2 + (1 - 2*x2)*e/gain**2 - 2*t*coherence/gain


def literal_loss(x2, phase, copies, gain, rate):
    """Trace out specimens and enumerate every binary string of gap events."""
    target = np.array([sqrt(1-x2), np.exp(1j*phase)*sqrt(x2)])
    projector = np.outer(target, target.conj())
    rho = np.eye(2)/4 + projector/2
    raise_op = np.array([[0., 0.], [1., 0.]])
    term = np.kron(raise_op, raise_op.T)
    u = expm((2*gain/copies) * (term - term.T))
    decay = [np.diag([1., 1/gain]), sqrt(1-1/gain**2)*raise_op.T]
    mass = loss = 0.
    for flags in product((0, 1), repeat=copies-1):
        weight = rate**sum(flags) * (1-rate)**(len(flags)-sum(flags))
        memory = np.diag([1., 0.])
        for j in range(copies):
            if j and flags[j-1]:
                memory = np.eye(2)/2
            joint = u @ np.kron(memory, rho) @ u.conj().T
            memory = joint.reshape(2, 2, 2, 2).trace(axis1=1, axis2=3)
        out = sum(k @ memory @ k.conj().T for k in decay)
        assert_allclose(np.trace(out), 1, rtol=0, atol=1e-13)
        loss += weight * np.trace((np.eye(2)-projector) @ out).real
        mass += weight
    assert_allclose(mass, 1, rtol=0, atol=1e-13)
    return loss


def check_gaps():
    """Cover complex amplitudes, one arrival, certain resets and no resets."""
    errors = []
    for copies, x2, gain, rate in product((1, 2, 6), (0., .07, .47, 1.),
                                          (1., 1.7), (0., .13, 1.)):
        literal = literal_loss(x2, 0.83, copies, gain, rate)
        errors.append(abs(literal - scalar_loss(x2, copies, gain, rate)))
    assert max(errors) < 2e-13
    print(f"{len(errors)} gap tests, maximum absolute error {max(errors):.3g}")


def check_pilot():
    """Sum the binomial weights of every pilot count triple at a fixed axis."""
    n = 81
    m = floor(n**0.9)
    gain, rate = n**(1/3), n**(-1.5)
    axis = np.array([2., -3., 6.])/7
    shots = np.array([m//3 + (i < m % 3) for i in range(3)])
    weights = []
    for size, p in zip(shots, 0.5 + axis/4):
        weights.append([comb(size, k) * p**k * (1-p)**(size-k)
                        for k in range(size+1)])
    mass = pilot = noiseless = noisy = 0.
    triples = 0
    for counts in product(*(range(size+1) for size in shots)):
        prob = np.prod([row[k] for row, k in zip(weights, counts)])
        w = 2 * (2*np.array(counts)/shots - 1)
        length = np.linalg.norm(w)
        estimate = w/length if length else np.array([0., 0., 1.])
        x2 = float(np.clip((1-axis @ estimate)/2, 0., 1.))
        pilot += prob*x2
        noiseless += prob*scalar_loss(x2, n-m, gain, 0.)
        noisy += prob*scalar_loss(x2, n-m, gain, rate)
        mass += prob
        triples += 1
    assert_allclose(mass, 1., rtol=0, atol=2e-13)
    assert triples == 6156
    assert_allclose([pilot, noiseless, noisy],
                    [0.101857475489, 0.103584803039, 0.103872632002],
                    rtol=0, atol=2e-12)
    print(f"N={n}, m={m}, {triples} triples, pilot {pilot:.12f}, "
          f"no resets {noiseless:.12f}, noisy {noisy:.12f}")


if __name__ == "__main__":
    check_gaps()
    check_pilot()
