"""Small finite checks of one-pass principal eigenstate purification."""

from itertools import product
from math import comb

import numpy as np
from numpy.testing import assert_allclose
from scipy.linalg import expm


def exchange(p, m):
    """One collision, with memory first and the top label numbered zero."""
    d = len(p)
    u = np.eye(d * d)
    for j in range(1, d):
        angle = 1 / (m * (p[0] - p[j]))
        c, s = np.cos(angle), np.sin(angle)
        pair = [j, j * d]  # |0,j>, |j,0>
        u[np.ix_(pair, pair)] = [[c, -s], [s, c]]
    return u.reshape(d, d, d, d)


def stream(u, specimen, m):
    """Trace out each fresh specimen and power the resulting linear map."""
    d = len(specimen)
    channel = np.einsum("abij,jk,cbhk->acih", u, specimen, u.conj())
    power = np.linalg.matrix_power(channel.reshape(d*d, d*d), m)
    return power[:, 0].reshape(d, d)  # input |0><0|


def check_joint():
    """Use a full four-qutrit state and leave all three spent copies in it."""
    p = np.array([0.6, 0.3, 0.1])
    d, m = len(p), 3
    v = np.fft.fft(np.eye(d), norm="ortho")
    rho = (v * p) @ v.conj().T
    basis = np.eye(d)
    joint = np.diag([1, 0, 0])
    for _ in range(m):
        joint = np.kron(joint, rho)
    for site in range(1, m + 1):
        generator = np.zeros_like(joint)
        for j in range(1, d):
            raise_j = np.outer(basis[j], basis[0])
            term = raise_j
            for k in range(1, m + 1):
                term = np.kron(term, raise_j.T if k == site else basis)
            generator += (term - term.T) / (p[0] - p[j])
        u = expm(generator / m)
        joint = u @ joint @ u.conj().T
    literal = joint.reshape(d, d**m, d, d**m).trace(axis1=1, axis2=3)
    out = stream(exchange(p, m), rho, m)
    assert_allclose(out, literal, atol=2e-13, rtol=0)
    assert_allclose(np.trace(out), 1, atol=2e-13, rtol=0)
    print("Joint-state maximum entry discrepancy", np.max(abs(out - literal)))


def check_diagonal():
    """In the true basis a classical population chain is an exact reference."""
    for p in (np.array([0.6, 0.3, 0.1]), np.array([0.6, 0.2, 0.2])):
        gaps = p[0] - p[1:]
        coeff = np.sum(p[1:] / gaps**2)
        for m in (100, 1000, 10000):
            jump = np.sin(1 / (m * gaps))**2
            chain = np.eye(len(p))
            chain[1:, 0] = p[1:] * jump
            chain[0, 1:] = p[0] * jump
            chain[0, 0] -= chain[1:, 0].sum()
            chain[1:, 1:] -= np.diag(chain[0, 1:])
            out = stream(exchange(p, m), np.diag(p), m)
            reference = np.linalg.matrix_power(chain, m)[:, 0]
            assert_allclose(out, np.diag(reference), atol=3e-11, rtol=0)
        scaled = m * out[1:, 1:].trace()
        assert_allclose(scaled, coeff, atol=0.003, rtol=0)
        print(f"Aligned frame {p}, m={m}, scaled loss {scaled:.7f}, limit {coeff:.7f}")


def check_tilt():
    """A prescribed frame error with complex coherences and unequal gaps."""
    p = np.array([0.6, 0.3, 0.1])
    a = np.array([[0, -1, -1j], [1, 0, -0.5], [-1j, 0.5, 0]])
    target = np.sum(p[1:] / (p[0] - p[1:])**2)
    errors = []
    for n in (10000, 100000, 1000000):
        t = int(n**0.75)
        m = n - t
        frame = expm(a / np.sqrt(t))
        rho = (frame * p) @ frame.conj().T
        out = stream(exchange(p, m), rho, m)
        truth = frame.conj().T @ out @ frame
        scaled = n * truth[1:, 1:].trace().real
        errors.append(abs(scaled - target))
        print(f"Prescribed tilt n={n}, scaled loss {scaled:.7f}, limit {target:.7f}")
    assert errors[2] < errors[1] < errors[0]
    assert errors[2] < 0.2


def check_pilot():
    """Sum all 1,000 triples of counts from a 27-copy Pauli pilot."""
    p = np.array([0.8, 0.2])
    n, shots = 81, 9
    m = n - 3 * shots
    paulis = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
    axis = np.array([2, -3, 6]) / 7
    target = (np.eye(2) + np.einsum("i,ijk->jk", axis, paulis)) / 2
    gap = p[0] - p[1]
    rho = p[1] * np.eye(2) + gap * target
    plus = (1 + gap * axis) / 2
    weights = [[comb(shots, k) * b**k * (1-b)**(shots-k)
                for k in range(shots + 1)] for b in plus]
    unitary = exchange(p, m)
    c, s = np.cos(1 / (m * gap)), np.sin(1 / (m * gap))
    mass = pilot_loss = loss = 0.0
    for counts in product(range(shots + 1), repeat=3):
        prob = np.prod([weights[i][k] for i, k in enumerate(counts)])
        bloch = 2 * np.array(counts) / shots - 1
        estimate = (np.eye(2) + np.einsum("i,ijk->jk", bloch, paulis)) / 2
        frame = np.linalg.eigh(estimate)[1][:, ::-1]
        sample = frame.conj().T @ rho @ frame
        out = stream(unitary, sample, m)

        # Separate scalar recurrence from the two-dimensional rotation.
        q, w = sample[1, 1].real, sample[1, 0]
        r, z = 0.0, 0j
        for _ in range(m):
            r, z = (c*c*r + s*s*q + 2*c*s*(z*w.conjugate()).real,
                    c*z + s*(1-2*r)*w)
        assert_allclose(out, [[1-r, z.conjugate()], [z, r]], atol=3e-13, rtol=0)
        missed = frame.conj().T @ (np.eye(2) - target) @ frame
        mass += prob
        pilot_loss += prob * missed[0, 0].real
        loss += prob * np.trace(missed @ out).real
    assert_allclose(mass, 1, atol=2e-14, rtol=0)
    assert_allclose([pilot_loss, loss], [0.124801491, 0.020869414], atol=6e-10, rtol=0)
    assert 0 < loss < pilot_loss
    print(f"Pauli pilot n={n}, pilot loss {pilot_loss:.9f}, final loss {loss:.9f}")


if __name__ == "__main__":
    check_joint()
    check_diagonal()
    check_tilt()
    check_pilot()
