"""Exact real Laurent matrix checker for the examples described in Section 6."""

import json
from fractions import Fraction as Q
from pathlib import Path

ONE = {0: (1, 0, 0, 1)}
ZERO = (0, 0, 0, 0)
SIZES = (1, 2, 3, 4, 5, 8, 13, 16)


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def multiply(left, right):
    out = {}
    for i, (a, b, c, d) in left.items():
        for j, (e, f, g, h) in right.items():
            u, v, w, x = out.get(i + j, ZERO)
            out[i + j] = (
                u + a * e + b * g,
                v + a * f + b * h,
                w + c * e + d * g,
                x + c * f + d * h,
            )
    return {i: block for i, block in out.items() if any(block)}


def pulse(row):
    require(
        type(row) is list
        and len(row) == 15
        and all(type(x) is int and abs(x) <= 10**9 for x in row),
        "pulse data",
    )
    den, c, s, *coeffs = row
    require(den > 0 and 0 <= c < den and s > 0 and c * c + s * s == den * den, "time")
    V = {}
    for i in range(3):
        block = tuple(Q(a, den) for a in coeffs[4 * i : 4 * i + 4])
        require(block[0] + block[3] == (2 * Q(c, den) if i == 1 else 0), "trace")
        if any(block):
            V[i - 1] = block
    adj = {-i: (a, c2, b, d) for i, (a, b, c2, d) in V.items()}
    require(multiply(adj, V) == ONE, "unitary")
    for i in range(-1, 2):
        a, b, c1, d = V.get(i, ZERO)
        require(adj.get(i, ZERO) == (d, -b, -c1, a), "determinant")
    return V, Q(c, den), Q(s, den)


def check_word(size, word):
    require(type(word) is list and 1 <= len(word) <= 80, "word")
    U = ONE
    count = 0
    x, y = Q(1), Q(0)
    for row in word:
        V, c, s = pulse(row)
        U = multiply(V, U)
        x, y = c * x - s * y, s * x + c * y
        if x <= 0:
            count += 1
            x, y = y, -x
    require((x, y) == (1, 0) and count == size + size % 2, "duration")
    require(U == {size: (1, 0, 0, 0), -size: (0, 0, 0, 1)}, "target")


def verify(records):
    require(type(records) is list and len(records) == len(SIZES), "records")
    for d, row in zip(SIZES, records):
        require(
            type(row) is list and len(row) == 2 and type(row[0]) is int and row[0] == d,
            "size",
        )
        check_word(d, row[1])
        print("shift", d, "pulses", len(row[1]), "quarter turns", d + d % 2)


if __name__ == "__main__":
    verify(json.loads(Path("pulses.json").read_text()))
