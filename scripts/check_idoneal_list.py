#!/usr/bin/env python3
"""check_idoneal_list.py

Supporting computation for the consequence statement in Section 1 of
"The Quasi-Riemann Hypothesis" (OpenAI Math Release, 5 Oct 2026):
"this shows that Theorem 1.1 confirms the completeness of Euler's list of
65 idoneal numbers."

This script checks the finite, classical part of that sentence:
  * Euler's list has 65 entries (1, 2, 3, ..., 1848).
  * For each n in the list, the class group of the quadratic order of
    discriminant D = -4n has exponent dividing 2 (one class per genus):
    every reduced primitive positive definite binary quadratic form of
    discriminant -4n is ambiguous (b = 0, b = a, or a = c).
  * Conversely, scanning 1 <= n <= 1848 with the same criterion returns
    exactly the 65 listed values: no missing and no extra numbers.

It does NOT verify the theorem that links absence of Landau-Siegel zeros to
the list (Elsenhans-Klueners-Nicolae Theorem 2, Weinberger, Grube, Kani).
That link is an external input and is listed in the audit's imported-results
table.

Dependencies: Python standard library only.
Usage: python check_idoneal_list.py [--json out.json]
"""
from __future__ import annotations

import argparse
import json
import math
import sys

EULER_65 = [
    1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 13, 15, 16, 18, 21, 22, 24, 25, 28,
    30, 33, 37, 40, 42, 45, 48, 57, 58, 60, 70, 72, 78, 85, 88, 93, 102, 105,
    112, 120, 130, 133, 165, 168, 177, 190, 210, 232, 240, 253, 273, 280, 312,
    330, 345, 357, 385, 408, 462, 520, 760, 840, 1320, 1365, 1848,
]


def reduced_primitive_forms(D: int):
    """All reduced primitive positive definite forms [a,b,c] of discriminant D < 0."""
    assert D < 0 and D % 4 in (0, 1)
    forms = []
    a = 1
    while 3 * a * a <= -D:
        for b in range(-a + 1, a + 1):
            if (b * b - D) % (4 * a) != 0:
                continue
            c = (b * b - D) // (4 * a)
            if c < a:
                continue
            if abs(b) == a and b < 0:
                continue
            if a == c and b < 0:
                continue
            if math.gcd(math.gcd(a, abs(b)), c) != 1:
                continue
            forms.append((a, b, c))
        a += 1
    return forms


def class_group_summary(n: int):
    D = -4 * n
    forms = reduced_primitive_forms(D)
    ambiguous = [f for f in forms if f[1] == 0 or f[1] == f[0] or f[0] == f[2]]
    return D, len(forms), len(ambiguous)


def main(argv=None):
    ap = argparse.ArgumentParser(description="Check Euler's list of 65 idoneal numbers against the class-group exponent criterion")
    ap.add_argument("--json", help="write results as JSON")
    args = ap.parse_args(argv)

    ok = True
    print(f"Euler list entries: {len(EULER_65)} (expected 65)")
    ok &= len(EULER_65) == 65

    details = []
    for n in EULER_65:
        D, h, amb = class_group_summary(n)
        good = (h == amb)
        ok &= good
        details.append({"n": n, "D": D, "class_number": h, "ambiguous_forms": amb, "exponent_divides_2": good})
    print(f"All 65 listed numbers have class-group exponent dividing 2: {all(d['exponent_divides_2'] for d in details)}")
    print("  largest class numbers in the list:",
          ", ".join(f"n={d['n']}: h={d['class_number']}" for d in sorted(details, key=lambda d: -d["class_number"])[:5]))

    scanned = [n for n in range(1, 1849) if (lambda s: s[1] == s[2])(class_group_summary(n))]
    same = scanned == EULER_65
    ok &= same
    print(f"Scan n=1..1848 with the same criterion: {len(scanned)} numbers; equals Euler's list: {same}")
    if not same:
        print("  missing:", sorted(set(EULER_65) - set(scanned)))
        print("  extra:", sorted(set(scanned) - set(EULER_65)))

    for n in (11, 14, 1848, 1849):
        D, h, amb = class_group_summary(n)
        print(f"  n={n}: D={D}, h={h}, ambiguous={amb}, exponent<=2: {h == amb}")
    print("  (11 and 14 fail the criterion; 1848 is the largest listed number.)")

    print("STATUS:", "PASS" if ok else "FAIL")
    if args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump({"ok": ok, "euler_list_length": len(EULER_65), "details": details,
                       "scan_equals_euler": same, "scanned_count": len(scanned)}, fh, indent=2)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
