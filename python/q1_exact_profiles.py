"""Exact lower-envelope optimization for q=1 boundary profiles.

For an r-corner antichain in a coordinate plane avoiding the rectangle
dominated by the full generator (u,v), every feasible chain componentwise
dominates one of r+1 canonical split chains.  Hence it is enough to test
those split chains at the smallest possible axis intercepts.
"""

from __future__ import annotations

from functools import lru_cache
from itertools import product
from math import ceil

from q1_core_optimize import core_union


@lru_cache(None)
def split_chains(r: int, u: int, v: int):
    out = set()
    for k in range(r + 1):
        sx = max(0, u - k)
        sy = max(0, v - (r - k))
        chain = tuple(
            (i if i <= k else i + sx,
             r + 1 - i + sy if i <= k else r + 1 - i)
            for i in range(1, r + 1)
        )
        out.add(chain)
    return tuple(sorted(out))


def cap(A: int, B: int, chain):
    result = []
    for x in range(A):
        result.append(min((y for gx, y in chain if gx <= x), default=B))
    return tuple(result)


@lru_cache(None)
def exact_min(a: int, b: int, c: int, u: int, v: int, w: int):
    M = max(a, b, c)
    best = 10**100
    witness = None
    for xy_chain, xz_chain, yz_chain in product(
            split_chains(a, u, v), split_chains(b, u, w),
            split_chains(c, v, w)):
        X = max((M, u, *(x for x, _ in xy_chain),
                 *(x for x, _ in xz_chain))) + 1
        Y = max((M, v, *(y for _, y in xy_chain),
                 *(y for y, _ in yz_chain))) + 1
        Z = max((M, w, *(z for _, z in xz_chain),
                 *(z for _, z in yz_chain))) + 1
        ycap = cap(X, Y, xy_chain)
        zcap_x = cap(X, Z, xz_chain)
        zcap_y = cap(Y, Z, yz_chain)
        length = 0
        for x in range(X):
            for y in range(ycap[x]):
                ztop = min(zcap_x[x], zcap_y[y])
                if x >= u and y >= v:
                    ztop = min(ztop, w)
                length += ztop
        if length < best:
            best = length
            witness = (X, Y, Z), xy_chain, xz_chain, yz_chain
    return best, witness


def scan(fmax=15):
    core_bad = exact_bad = 0
    rows = []
    for u in range(1, fmax + 1):
        for v in range(u, fmax + 1):
            for w in range(v, fmax + 1):
                U = u + v + w
                for a in range(U + 1):
                    for b in range(U + 1):
                        for c in range(U + 1):
                            target = ceil((a + b + c + 2) ** 2 / 4)
                            if core_union(a, b, c, u, v, w) >= target:
                                continue
                            core_bad += 1
                            ans = exact_min(a, b, c, u, v, w)
                            if ans is not None and ans[0] < target:
                                exact_bad += 1
                                rows.append((target - ans[0], a, b, c,
                                             u, v, w, ans[0], target))
    print("core-bad", core_bad, "exact-bad", exact_bad)
    for row in sorted(rows, key=lambda x: (x[6], sum(x[1:4]), x), reverse=True):
        print(row)


if __name__ == "__main__":
    import sys
    if len(sys.argv) == 7:
        values = tuple(map(int, sys.argv[1:]))
        print(values, exact_min(*values))
    else:
        scan(int(sys.argv[1]) if len(sys.argv) > 1 else 8)
