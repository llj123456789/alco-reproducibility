"""Run the exhaustive deformation audit on every finite residual orbit."""

from __future__ import annotations

import subprocess
from itertools import permutations
from math import ceil
from pathlib import Path

from q1_core_optimize import core_union
from q1_exact_profiles import exact_min


def canonical(profile):
    a, b, c, u, v, w = profile
    full = (u, v, w)
    omitted = (c, b, a)
    images = []
    for perm in permutations(range(3)):
        fp = tuple(full[i] for i in perm)
        if fp != full:
            continue
        op = tuple(omitted[i] for i in perm)
        images.append((op[2], op[1], op[0], *fp))
    return min(images)


def profiles():
    ans = set()
    for u in range(1, 7):
        for v in range(u, 7):
            for w in range(v, 7):
                limit = u + v + w - 2
                for a in range(limit + 1):
                    for b in range(limit + 1):
                        for c in range(limit + 1):
                            target = ceil((a + b + c + 2) ** 2 / 4)
                            if core_union(a, b, c, u, v, w) >= target:
                                continue
                            value, _ = exact_min(a, b, c, u, v, w)
                            if value < target:
                                ans.add(canonical((a, b, c, u, v, w)))
    return sorted(ans, key=lambda x: (x[5], x[3:], sum(x[:3]), x[:3]))


def main():
    exe = Path(__file__).with_name("q1_exhaustive_deformations.exe")
    total_shapes = total_labelled = 0
    rows = profiles()
    print("orbits", len(rows), flush=True)
    for number, profile in enumerate(rows, 1):
        result = subprocess.run(
            [str(exe), *(str(x) for x in profile)],
            check=True, text=True, capture_output=True,
        )
        output = result.stdout.strip()
        print(f"[{number}/{len(rows)}] {output}", flush=True)
        last = output.splitlines()[-1]
        total_shapes += int(last.split("shapes=")[1].split()[0])
        total_labelled += int(last.split("labelled=")[1].split()[0])
    print("TOTAL shapes", total_shapes, "labelled", total_labelled)


if __name__ == "__main__":
    main()
