"""Explicit ring evolutions, cut lengths and stress tests. Numerical checks."""

import json
from contextlib import redirect_stdout
from copy import deepcopy
from io import StringIO
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from verify import verify


def evolve(ring, word):
    # Build all operators in real space and exponentiate their generators.
    shift = np.roll(np.eye(ring), 1, axis=0)
    eye = np.eye(2 * ring)
    U = eye
    total = 0
    for den, c, s, *coeffs in word:
        terms = np.asarray(coeffs).reshape(3, 2, 2) / den
        gen = sum(np.kron(R, B) for R, B in zip((shift.T, np.eye(ring), shift), terms))
        gen = (gen - gen.T) / (2 * s / den)
        assert np.linalg.norm(gen.T @ gen - eye) < 1e-12
        t = np.arctan2(s, c)
        U = expm(t * gen) @ U
        total += t
    return U, total


def target(ring, d):
    S = np.zeros((ring * 2, ring * 2))
    for j in range(2 * ring):
        S[(j + 2 * d * (-1) ** j) % (2 * ring), j] = 1
    return S


def test(records):
    for d, word in records:
        ring = 2 * d + 2
        U, T = evolve(ring, word)
        error = np.linalg.norm(U - target(ring, d))
        assert error < 1e-12 and abs(T - np.pi * ((d + 1) // 2)) < 1e-12
        J = np.diag([1.0] * ring + [-1.0] * ring)
        reflection = J @ U.T @ J @ U
        assert np.linalg.norm(reflection - reflection.T) < 1e-12
        assert np.sum(np.linalg.eigvalsh(reflection) < 0) == 4 * d
    print("Eight direct ring evolutions and final cut ranks checked")
    assert np.all(target(5, -2) == target(5, 3))
    assert np.linalg.norm(target(10, -2) - target(10, 3), ord=2) > 1.99999
    print("Five samples identify opposite shifts -2 and 3, ten give distance two")


def random_checks():
    rng = np.random.default_rng(93748)
    sigma = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
    for _ in range(180):
        b = rng.normal(size=3) + 1j * rng.normal(size=3)
        D = np.einsum("j,jmn->mn", b, sigma)
        # Compare the maximum over real phases using a real Gram matrix.
        plane = np.column_stack([2 * b.real, -2 * b.imag])
        maximum = np.sqrt(max(np.linalg.eigvalsh(plane.T @ plane)))
        ring = 2 * rng.integers(2, 11)
        J = np.diag([1.0] * ring + [-1.0] * ring)
        S = np.roll(np.eye(ring), 1, axis=0)
        H = np.kron(S, D) + np.kron(S.T, D.conjugate().T)
        cut = sum(np.linalg.svd(H @ J - J @ H, compute_uv=False))
        assert abs(cut - 8 * maximum) < 1e-11
    print("180 random complex hopping matrices checked against cut speed")
    # Non-flat factors separated by a flat exchange. The two phases cancel
    # after conjugation. For the modified pair the sum instead is constant.
    for k in np.linspace(-np.pi, np.pi, 129):
        z = np.exp(1j * k)
        F = np.array([[0, -1 / z], [z, 0]])
        a = np.cos(k)
        for extra in (0, 0.41):
            L = expm(-1j * (a + extra) * sigma[2])
            R = expm(-1j * a * sigma[2])
            assert np.linalg.norm(L @ F @ R - expm(-1j * extra * sigma[2]) @ F) < 1e-12
    print("258 checks of nonconstant dispersions with constant combined phases")


def negative(records):
    trials = [None, [], records[::-1], records[:-1]]
    for i in range(len(records)):
        for j, change in enumerate([True, -1, -1]):
            bad = deepcopy(records)
            bad[i][1][0][j] = change
            trials.append(bad)
        bad = deepcopy(records)
        bad[i][1][0][-1] += 1
        trials.append(bad)
        bad = deepcopy(records)
        bad[i][1] = bad[i][1][::-1]
        trials.append(bad)
    # Extra full revolutions preserve the exact target but waste time.
    bad = deepcopy(records)
    bad[2][1].extend([records[0][1][-1]] * 4)
    trials.append(bad)
    # The inverse of S_2 has the right answer on the five-point mesh only.
    bad = deepcopy(records)
    inverse = []
    for row in records[1][1][::-1]:
        den, c, s, *coeff = row
        blocks = np.asarray(coeff).reshape(3, 2, 2)
        inverse.append([den, c, s, *blocks[::-1].transpose(0, 2, 1).ravel().tolist()])
    bad[2][1] = inverse
    trials.append(bad)
    for case in trials:
        try:
            with redirect_stdout(StringIO()):
                verify(case)
        except ValueError:
            continue
        raise ValueError("bad word accepted")
    print("Rejected", len(trials), "altered inputs")


if __name__ == "__main__":
    records = json.loads(Path("pulses.json").read_text())
    test(records)
    random_checks()
    negative(records)
