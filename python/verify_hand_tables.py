"""Independent audit of the finite tables now printed in paper/main.tex.

The manuscript proof is the divisor/AP hand sieve; this script merely checks
that its transcribed representative and bad-residue tables contain no typo.
"""

from itertools import product
from math import gcd


CASES = {
    "333-444": ((3, 3, 3, 4, 4, 4), "xy", "xz",
                [((1, 15, 9), 5), ((1, 20, 19), 12)]),
    "333-445": ((3, 3, 3, 4, 4, 5), "xz", "yz",
                [((1, 20, 21), 11), ((3, 4, 23), 1),
                 ((6, 1, 7), 22), ((6, 7, 13), 22)]),
    "334-455": ((3, 3, 4, 4, 5, 5), "yz", "xy",
                [((1, 23, 24), 12), ((1, 24, 23), 15)]),
    "334-456": ((3, 3, 4, 4, 5, 6), "yz", "xy",
                [((5, 4, 29), 17), ((5, 11, 16), 8)]),
    "334-465": ((3, 3, 4, 4, 6, 5), "yz", "xy",
                [((5, 4, 29), 17), ((5, 11, 16), 8)]),
    "334-555": ((3, 3, 4, 5, 5, 5), "xy", "xz",
                [((1, 5, 4), 13), ((1, 27, 13), 10),
                 ((1, 27, 26), 19), ((1, 27, 28), 25),
                 ((2, 24, 11), 5), ((3, 19, 7), 24),
                 ((3, 19, 14), 15), ((3, 19, 22), 9),
                 ((5, 1, 4), 17), ((6, 8, 29), 3)]),
    "344-555": ((3, 4, 4, 5, 5, 5), "xy", "xz",
                [((1, 5, 4), 17), ((1, 23, 13), 18),
                 ((1, 23, 24), 27), ((1, 32, 31), 20),
                 ((1, 32, 33), 28), ((5, 1, 4), 21)]),
    "345-566": ((3, 4, 5, 5, 6, 6), "yz", "xy",
                [((6, 5, 41), 21), ((6, 13, 19), 3)]),
    "444-555": ((4, 4, 4, 5, 5, 5), "xy", "xz",
                [((1, 38, 37), 23), ((2, 31, 13), 12)]),
}

SMALL = {
    "222-333": ((2, 2, 2, 3, 3, 3), "xy", "xz",
                [((1, 5, 7), (None, None)),
                 ((1, 5, 9), (None, 0)),
                 ((1, 9, 4), (1, None)),
                 ((1, 9, 8), (None, None))]),
    "222-433": ((2, 2, 2, 4, 3, 3), "xy", "xz",
                [((1, 4, 9), (None, None)),
                 ((1, 8, 5), (None, None)),
                 ((1, 10, 9), (None, None)),
                 ((2, 5, 9), (None, None)),
                 ((2, 8, 3), (1, None)),
                 ((3, 4, 11), (None, None))]),
}


def colength(a, b, c, X, Y, Z):
    return sum(not ((x and y and x + y >= a + 1)
                    or (x and z and x + z >= b + 1)
                    or (y and z and y + z >= c + 1))
               for x in range(X) for y in range(Y) for z in range(Z))


def canonical(v, m):
    return min(tuple(u * x % m for x in v)
               for u in range(1, m) if gcd(u, m) == 1)


def family_data(fam, shape, v, m):
    a, b, c, X, Y, Z = shape
    p, q, r = v
    if fam == "xy":
        vals = [(i * p + (a + 1 - i) * q) % m for i in range(1, a + 1)]
        pure = {i * r % m: i for i in range(Z)}
    elif fam == "xz":
        vals = [(i * p + (b + 1 - i) * r) % m for i in range(1, b + 1)]
        pure = {i * q % m: i for i in range(Y)}
    else:
        vals = [(i * q + (c + 1 - i) * r) % m for i in range(1, c + 1)]
        pure = {i * p % m: i for i in range(X)}
    exponents = tuple(pure.get(x) for x in vals)
    good = None not in exponents and len(set(exponents)) == len(exponents)
    return good, vals, exponents


def candidates(shape, fam):
    a, b, c, X, Y, Z = shape
    m = colength(*shape)
    ans = set()
    for v in product(range(1, m), repeat=3):
        p, q, r = v
        if len({p, q, r}) < 3 or gcd(gcd(gcd(p, q), r), m) != 1:
            continue
        if (m // gcd(p, m) < X or m // gcd(q, m) < Y
                or m // gcd(r, m) < Z):
            continue
        if family_data(fam, shape, v, m)[0]:
            ans.add(canonical(v, m))
    return m, sorted(ans)


def main():
    for name, (shape, kept, failed, printed) in CASES.items():
        m, actual = candidates(shape, kept)
        expected = [v for v, _ in printed]
        assert actual == expected, (name, actual, expected)
        for v, residue in printed:
            good, vals, _ = family_data(failed, shape, v, m)
            assert not good and vals[0] == residue, (name, v, vals, residue)
        print(name, "m", m, "representatives", len(actual), "OK")
    for name, (shape, kept, failed, printed) in SMALL.items():
        m, actual = candidates(shape, kept)
        expected = [v for v, _ in printed]
        assert actual == expected, (name, actual, expected)
        for v, exponents in printed:
            good, _, got = family_data(failed, shape, v, m)
            assert not good and got == exponents, (name, v, got, exponents)
        print(name, "m", m, "representatives", len(actual), "OK")


if __name__ == "__main__":
    main()
