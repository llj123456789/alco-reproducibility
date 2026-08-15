"""Independent exact-arithmetic audit of the full-support hand tables."""

from __future__ import annotations

from math import ceil


def det(rows):
    a, b, c = rows
    return (a[0] * (b[1] * c[2] - b[2] * c[1])
            - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))


def relation(x, y, h):
    return x, y, -h


ROWS = [
    (24, (1, 2, 2), [(1, 3), (2, 1)], (4, 2), (1, 3), 4),
    (30, (1, 2, 2), [(1, 3), (2, 2), (3, 1)], (8, 6, 4), (1, 3), 4),
    (48, (2, 2, 2), [(1, 4), (2, 3), (3, 2), (4, 1)], (8, 9, 10, 11), (1, 4), 5),
    (48, (2, 2, 2), [(1, 4), (2, 3), (3, 2), (4, 1)], (11, 10, 9, 8), (1, 4), 5),
    (24, (1, 1, 3), [(1, 3), (2, 1)], (1, 4), (1, 4), 4),
    (24, (1, 1, 3), [(1, 2), (3, 1)], (4, 1), (1, 4), 4),
    (30, (1, 1, 3), [(1, 4), (2, 2), (4, 1)], (2, 4, 3), (1, 4), 5),
    (30, (1, 1, 3), [(1, 4), (2, 2), (4, 1)], (3, 4, 2), (1, 4), 5),
]

ROW_NAMES = ("S1", "S2", "S3a", "S3b", "S4", "S5", "S6a", "S6b")


def audit_six_rows(verbose=False):
    checks = 0
    for name, (m, full, chain, normals, xz, ay) in zip(ROW_NAMES, ROWS):
        rels = [relation(*g, h) for g, h in zip(chain, normals)]
        for i in range(len(rels)):
            for j in range(i + 1, len(rels)):
                assert det([full, rels[i], rels[j]]) % m == 0
        basis = [full, rels[0], rels[1]]
        assert det(basis) == -m
        for k in range(1, ay):
            vector = (xz[0], -k, xz[1])
            numerators = []
            for i in range(3):
                changed = basis.copy()
                changed[i] = vector
                numerators.append(det(changed))
            failures = tuple(i + 1 for i, value in enumerate(numerators)
                             if value % m)
            assert failures
            checks += 1
            if verbose:
                print(f"{name}: m={m:2d}, k={k}, "
                      f"replacement determinants={tuple(numerators)}, "
                      f"nondivisible positions={failures}")
    return checks


def audit_two_corner_inequality(limit=1000):
    cases = 0
    for w in range(7, limit + 1):
        for b in range(1, w + 1):
            for c in range(b, w + 1):
                volume = 4 * w + 4 + b * (b - 1) // 2 + c * (c - 1) // 2 + c - b
                target = ceil((b + c + 4) ** 2 / 4)
                if volume >= target:
                    continue
                cases += 1
                sigma = target - 1 - volume
                assert sigma <= w - 1
                assert b >= ceil((4 * w - 3) / 5)
                assert volume > 8 * w + 2 + 2 * sigma
    return cases


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(
        description="Exact-integer audit of the full-support residual tables."
    )
    parser.add_argument("--verbose", action="store_true",
                        help="print every Cramer replacement determinant")
    parser.add_argument("--cramer-only", action="store_true",
                        help="skip the longer two-corner inequality audit")
    parser.add_argument("--limit", type=int, default=1000,
                        help="largest w in the two-corner inequality audit")
    args = parser.parse_args()

    checks = audit_six_rows(args.verbose)
    print(f"Cramer audit: OK; {checks} admissible (row, k) checks")
    if not args.cramer_only:
        count = audit_two_corner_inequality(args.limit)
        print("two-corner integer inequalities: OK; cases", count)
