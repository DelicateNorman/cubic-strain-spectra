"""Check the opposite-diagonal elimination and independently replay the hard pair."""

from itertools import permutations, product
from math import comb
import sympy as s
import mpmath as mp
from verify import spectrum


def odd(k, t, u, v):
    # The averaged even fluctuation powers for two independent signs.
    f = 0
    for a, b, c in permutations((1, 3, 6)):
        A = (a * a - c * c) + t * (b * b - c * c)
        # (r+s)^2, (r-s)^2 give a two-root recurrence.
        U = (b * c) ** 2 * u
        V = (a * c) ** 2 * v
        B, C = 1, U + V
        for j in range(k // 2 + 1):
            f += comb(k, 2 * j) * A ** (k - 2 * j) * B
            B, C = C, 2 * (U + V) * C - (U - V) ** 2 * B
    return s.expand(f)


def elimination():
    t, u, v = s.symbols("t u v")
    f, g, h, j = [odd(k, t, u, v) for k in (3, 5, 7, 9)]
    U = -s.Rational(25327, 7029) * t * (t + 1) - t * v
    assert s.expand(f.subs(u, U)) == 0
    G, H, J = [
        s.Poly(s.expand(y.subs(u, U)), v, t).clear_denoms(convert=True)[1].as_expr()
        for y in (g, h, j)
    ]
    R7 = s.resultant(G, H, v)
    R9 = s.resultant(G, J, v)
    gcd = s.Poly(s.gcd(R7, R9), t).monic()
    assert gcd.as_expr() == s.expand(t**5 * (1 + t) ** 5)
    print(
        "degrees of resultants",
        s.degree(R7, t),
        s.degree(R9, t),
        "monic gcd",
        s.factor(gcd.as_expr()),
    )


def raw(axis, p, q):
    return [
        (
            a * a * p[0]
            + b * b * p[1]
            + c * c * p[2]
            + q[0] * b * c
            + q[1] * a * c
            + q[2] * a * b
        )
        for perm in permutations(axis)
        for i, j in product((-1, 1), repeat=2)
        for a, b, c in [(perm[0], perm[1] * i, perm[2] * j)]
    ]


def checks():
    p, q = [-4, 16, -12], [-15, -15, 1]
    for axis in [(1, 1, 1), (2, 1, 0), (1, 3, 6)]:
        A = sorted(raw(axis, p, q))
        assert A == spectrum(axis, p, q)
        assert (A == sorted(raw(axis, [-x for x in p], q))) == (axis != (1, 3, 6))
    print("[210] collision verified and distinguished at [136]")


def parity():
    a, b, c, d, e = s.symbols("a b c d e")
    p = [a, b, -a - b]
    q = [c, d, e]
    left = raw((1, 3, 6), p, q)
    right = raw((1, 3, 6), [-x for x in p], q)
    D = sum(x**3 for x in p)
    V = sum(x * y**2 for x, y in zip(p, q))
    for k, target in [
        (3, s.Rational(25327, 3) * D - 7029 * V),
        (6, c * d * e * (328237920 * D - 91095840 * V)),
    ]:
        assert (
            s.expand(sum(x**k - y**k for x, y in zip(left, right)) / 48 - target) == 0
        )
    print("verified odd-in-diagonal parts of moments 3 and 6")


def numeric():
    mp.mp.dps = 110

    def lines(t, x, y):
        return [z / 46 for z in raw((1, 3, 6), [1, t, -1 - t], [x, y, 0])]

    def odd_sums(t, x, y):
        w = lines(t, x, y)
        return tuple(mp.fsum(a**k for a in w) for k in (3, 5, 7))

    t, x, y = mp.findroot(odd_sums, (-0.372, 1.05, 0.836))
    assert max(map(abs, odd_sums(t, x, y))) < mp.mpf("1e-95")
    print("direct signed sums: t, u, v", *[mp.nstr(z, 22) for z in (t, x * x, y * y)])
    w = lines(t, x, y)
    print("ninth moment", mp.nstr(mp.fsum(a**9 for a in w) / 24, 22))
    z = mp.mpf("0.125")

    def gap(h):
        return abs(
            mp.fsum(1 / (1 + (z - h * a) ** 2) - 1 / (1 + (z + h * a) ** 2) for a in w)
            / 24
        )

    for i in [1, 2, 3, 4, 6]:
        h = mp.mpf(10) ** (-i)
        print(
            "scale",
            mp.nstr(h, 6),
            "absolute difference / scale^9 at 1/8",
            mp.nstr(gap(h) / h**9, 16),
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("use assertions")
    checks()
    elimination()
    parity()
    numeric()
