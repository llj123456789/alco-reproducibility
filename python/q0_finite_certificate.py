"""Exhaust the five residual q=0 profiles below the conjectural length.

For fixed axis intercepts and numbers of pair-supported minimal generators,
every q=0 L-shape is determined by three antichains in the open coordinate
rectangles.  We enumerate these antichains, retain ideals of subcritical
colength, and test every homomorphism Z^3 -> Z/mZ for injectivity on the
standard monomials.  Coherence is not assumed, so rejection is stronger
than needed.
"""

from __future__ import annotations

from functools import lru_cache
from itertools import combinations
from math import ceil, gcd


# Correct finite residual list after the infinite a=2 tail is separated.
# The diagonal a=2 family is handled by q0_diagonal_certificate.cpp.
PROFILES = ((3, 3, 3), (3, 3, 4), (3, 4, 4),
            (3, 4, 5), (4, 4, 4))


@lru_cache(None)
def chains(A: int, B: int, r: int):
    """All r-element antichains in [1,A-1] x [1,B-1]."""
    if r == 0:
        return ((),)
    if min(A, B) <= r:
        return ()
    return tuple(tuple(zip(xs, reversed(ys)))
                 for xs in combinations(range(1, A), r)
                 for ys in combinations(range(1, B), r))


def plane_ok(chain, i, j):
    return not any(a <= i and b <= j for a, b in chain)


def standard_set(X, Y, Z, xy, xz, yz, cutoff):
    D = []
    for x in range(X):
        for y in range(Y):
            if not plane_ok(xy, x, y):
                continue
            for z in range(Z):
                if (plane_ok(xz, x, z) and plane_ok(yz, y, z)):
                    D.append((x, y, z))
                    if len(D) >= cutoff:
                        return None
    return tuple(D)


@lru_cache(None)
def generating_triples(m):
    return tuple((p, q, r) for p in range(1, m) for q in range(1, m)
                 for r in range(1, m)
                 if len({p, q, r}) == 3 and gcd(gcd(gcd(p, q), r), m) == 1)


def cyclic_label(D):
    m = len(D)
    for p, q, r in generating_triples(m):
        seen = 0
        good = True
        for x, y, z in D:
            s = (p*x + q*y + r*z) % m
            bit = 1 << s
            if seen & bit:
                good = False
                break
            seen |= bit
        if good:
            return (p, q, r)
    return None


def plane_area(A, B, chain):
    return sum(plane_ok(chain, i, j) for i in range(A) for j in range(B))


@lru_cache(None)
def plane_chains(A, B, r):
    return tuple(sorted((plane_area(A, B, ch), ch) for ch in chains(A, B, r)))


def run_profile(profile):
    a, b, c = profile
    target = ceil((a+b+c+1)**2/4)
    stats = dict(axis=0, plane=0, shapes=0, subcritical=0, labelled=0)
    witnesses = []
    rejected = []
    # The three axes alone contain X+Y+Z-2 points.
    for X in range(2, target):
        for Y in range(2, target):
            for Z in range(2, target):
                if a == b == c and not (X <= Y <= Z):
                    continue
                if X+Y+Z-2 >= target:
                    continue
                # A two-dimensional staircase with r mixed corners has at
                # least A+B-1+binom(r,2) cells.  Apply this to the union of
                # the three coordinate-plane sections before constructing
                # any antichains.
                corner_cost = a*(a-1)//2+b*(b-1)//2+c*(c-1)//2
                if X+Y+Z-2+corner_cost >= target:
                    continue
                XY, XZ, YZ = chains(X, Y, a), chains(X, Z, b), chains(Y, Z, c)
                if not XY or not XZ or not YZ:
                    continue
                stats['axis'] += 1
                # The plane union already has area Axy+Axz+Ayz-X-Y-Z+1.
                xy_small = plane_chains(X, Y, a)
                xz_small = plane_chains(X, Z, b)
                yz_small = plane_chains(Y, Z, c)
                stats['shapes'] += len(XY)*len(XZ)*len(YZ)
                plane_limit = target+X+Y+Z-1
                min_xz, min_yz = xz_small[0][0], yz_small[0][0]
                for Axy, xy in xy_small:
                    if Axy+min_xz+min_yz >= plane_limit:
                        break
                    for Axz, xz in xz_small:
                        if Axy+Axz+min_yz >= plane_limit:
                            break
                        for Ayz, yz in yz_small:
                            if Axy+Axz+Ayz >= plane_limit:
                                break
                            stats['plane'] += 1
                            D = standard_set(X, Y, Z, xy, xz, yz, target)
                            if D is None:
                                continue
                            stats['subcritical'] += 1
                            lab = cyclic_label(D)
                            if lab is not None:
                                stats['labelled'] += 1
                                witnesses.append((len(D), (X, Y, Z), xy, xz, yz, lab))
                            else:
                                rejected.append((len(D), (X, Y, Z), xy, xz, yz))
    return target, stats, witnesses, rejected


def main():
    import sys
    profiles = PROFILES if len(sys.argv) == 1 else (PROFILES[int(sys.argv[1])],)
    for profile in profiles:
        target, stats, witnesses, rejected = run_profile(profile)
        print('PROFILE', profile, 'TARGET', target, 'STATS', stats)
        for row in witnesses[:20]:
            print('  LABELLED', row)
        for row in rejected:
            print('  REJECTED', row)


if __name__ == '__main__':
    main()
