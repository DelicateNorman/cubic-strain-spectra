"""Algebraic checks for two cubic strain spectra; Python 3.12."""

from collections import Counter
from itertools import permutations, combinations, product
from math import comb
import sympy as s
from flint import fmpz_mat


def rows(axis):
    return [
        [x * x - z * z, y * y - z * z, a * y * z, b * z * x, a * b * x * y, 1]
        for x, y, z in permutations(axis)
        for a, b in product((1, -1), repeat=2)
    ]


def clusters():
    data = rows((1, 3, 6))
    assert len(set(map(tuple, data))) == 24 and fmpz_mat(data).rank() == 6
    counts = Counter()
    for pick in combinations(range(1, 24), 4):
        K, d = fmpz_mat([data[j] for j in (0,) + pick]).nullspace()
        if d != 1:
            continue
        normal = [int(K[i, 0]) for i in range(6)]
        assert any(normal[:5])
        n = sum(sum(a * b for a, b in zip(row, normal)) == 0 for row in data)
        counts[n] += 1
    assert max(counts) == 8
    assert max(Counter(x[0] + x[1] for x in data).values()) == 8
    print(
        "Independent five-row subsets through the first row, by flat size:",
        sorted(counts.items()),
    )


def odd(k, z, u, v):
    # q=(sqrt(u),sqrt(v),0), p=(1,z,-1-z). Unnormalized axis, divide by 46.
    f = 0
    for a, b, c in permutations((1, 3, 6)):
        p = a * a + z * b * b - (1 + z) * c * c
        f += sum(
            comb(k, 2 * i)
            * comb(2 * i, 2 * j)
            * p ** (k - 2 * i)
            * ((b * c) ** 2 * u) ** j
            * ((a * c) ** 2 * v) ** (i - j)
            for i in range(k // 2 + 1)
            for j in range(i + 1)
        )
    return s.expand(f) / (6 * 46**k)


def bound(poly, variables, r):
    return sum(abs(c) * r ** sum(i) for i, c in s.Poly(poly, *variables).terms())


def witness():
    center = s.Matrix(
        [
            s.Rational(x)
            for x in (
                "-0.371915526486889559",
                "1.101752986949363895",
                "0.699250717861267828",
            )
        ]
    )
    r = s.Rational(1, 10**11)
    w = s.Matrix(s.symbols("x y z"))
    pol = s.Matrix([s.expand(odd(k, *(center + w))) for k in (3, 5, 7, 9)])
    origin = dict.fromkeys(w, 0)
    J = pol[:3, :].jacobian(w).subs(origin)
    assert J.det() != 0
    mapping = (w - J.inv() * pol[:3, :]).applyfunc(s.expand)
    size = max(bound(f, w, r) for f in mapping)
    lipschitz = max(sum(bound(s.diff(f, x), w, r) for x in w) for f in mapping)
    assert size < r / 100 and lipschitz < s.Rational(1, 100)
    m9 = pol[3]
    assert bound(m9 + s.Rational(122, 10**5), w, r) < s.Rational(1, 10**6)
    assert -s.Rational(38, 100) < center[0] - r < center[0] + r < -s.Rational(37, 100)
    assert min(center[1:]) > r
    print(
        "Taylor bounds, size / radius and Lipschitz majorant:",
        float(size / r),
        float(lipschitz),
        "(rounded)",
    )
    print("m3=m5=m7=0 at the certified root; -0.001221 < m9 < -0.001219")


def spectrum(axis, p, q):
    return sorted(sum(a * b for a, b in zip(row, p[:2] + q)) for row in rows(axis))


def controls():
    p = [1, -2, 1]
    q = [3, 2, 1]
    assert spectrum((1, 1, 1), p, q) == spectrum((1, 1, 1), [-2, 1, 1], q)
    assert spectrum((1, 3, 6), p, q) != spectrum((1, 3, 6), [-2, 1, 1], q)
    # Reflections, including multiplicities when the tensor has a stabilizer.
    for ax in [(1, 1, 1), (1, 3, 6)]:
        assert spectrum(ax, p, q) == spectrum(ax, [-2, 1, 1], [-2, 3, -1])
        assert len(set(spectrum(ax, [0] * 3, [0] * 3))) == 1
    print("second-direction and symmetry controls passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("use assertions")
    controls()
    clusters()
    witness()
