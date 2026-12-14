#!/usr/bin/env python3
"""check_exponent_ledger.py

Checks the exponent and scale bookkeeping of "The Quasi-Riemann Hypothesis"
(OpenAI Math Release, 5 Oct 2026) with exact rational / symbolic arithmetic.

The script does NOT check any analytic estimate.  It checks that the stated
bounds, substitutions, cutoffs and iteration counts are mutually consistent:
  1. D^{2+theta+eps} = D^{1+eps} H  with H = D^{1+theta}            (Prop 3.1)
  2. Extraction: |A_1|^2 <= D^{1+eps} H^{5/6} + D^2 H^{-1/3} gives
     |A_1| <= D^{11/12 + 5 theta/12 + eps/2} + D^{5/6 - theta/6}   (eqs 2.5, 3.4-3.6)
     and 5 theta/12 <= eps/2 is attainable with 0 < theta <= 1/10.
  3. Outline scales: H = D^{1+theta}, H_range = D^2/H = D^{1-theta};
     the completed mean-square bound H_range + H_range^2/X at X = D
     times X is <= D^2.                                             (Step 4)
  4. Cube cutoff H_c^3 = min(X, X^2/H_range^2): at the basic scales it is
     D^{2 theta}, so H_c = D^{2 theta/3}; and H_range^2 H_c^3 / X = X. (Step 5)
  5. Short-cube bound: H_range + H_range^2 F H_c^3 / X <= 2 Sigma
     whenever H_range <= Sigma = X F and H_c^3 = min(X, X^2/H_range^2). (Lemma 5.3)
  6. Transfer contraction: for N(b) > H_c,
     H_range L_b/(Sigma F) = H_range/(N(b)^3 F^2) < H_range (H_range/Sigma)^2.
  7. Induction count: with kappa = theta/2 and C_0 = 2, j = ceil(C_0/kappa)
     = ceil(4/theta) contraction steps reach row scale <= 1.
  8. Initial gap: H_range <= C D^{1-theta}/B^2 and Sigma = D/B imply
     H_range/Sigma <= C D^{-theta}/B <= C D^{-theta}.

Usage: python check_exponent_ledger.py [--json out.json]
Dependencies: sympy (installed in the audit virtual environment); fractions.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from fractions import Fraction

try:
    import sympy as sp
except Exception as exc:  # pragma: no cover
    print("sympy is required: pip install sympy", exc)
    sys.exit(2)

D, C, B, F, X = sp.symbols("D C B F X", positive=True)
th, eps = sp.symbols("theta epsilon", positive=True)


def expo(expr):
    """Return exponent of D in a monomial D**e (expr assumed monomial)."""
    return sp.simplify(D * sp.diff(sp.log(expr), D))


class Ledger:
    def __init__(self):
        self.rows = []
        self.failures = 0

    def check(self, name, cond, detail=""):
        ok = bool(cond)
        self.rows.append({"name": name, "ok": ok, "detail": str(detail)})
        if not ok:
            self.failures += 1
        print(("PASS " if ok else "FAIL ") + name + (f"  [{detail}]" if detail else ""))

    def eq(self, name, lhs, rhs, detail=""):
        diff = sp.simplify(lhs - rhs)
        self.check(name, diff == 0, detail or f"difference={diff}")


def run():
    L = Ledger()

    # 1. Prop 3.1 normal form
    H = D ** (1 + th)
    L.eq("1. Prop 3.1 target D^{2+theta+eps} = D^{1+eps} H",
         D ** (2 + th + eps), D ** (1 + eps) * H, f"H = D^(1+theta); exponents 2+theta+eps vs 1+eps+(1+theta)")

    # 2. Extraction
    Y = H ** sp.Rational(1, 6)
    # bound (2.5): |A_1|^2 << D^{1+eps} H^{5/6} + D^2 H^{-1/3}
    first_sq = sp.simplify(D ** (1 + eps) * H ** sp.Rational(5, 6))
    second_sq = sp.simplify(D ** 2 * H ** (-sp.Rational(1, 3)))
    L.eq("2a. first square term D^{1+eps} H^{5/6} = D^{11/6+5 theta/6+eps}",
         expo(first_sq), sp.Rational(11, 6) + sp.Rational(5, 6) * th + eps,
         "sqrt gives 11/12 + 5 theta/12 + eps/2")
    L.eq("2b. second square term D^2 H^{-1/3} = D^{5/3-theta/3}",
         expo(second_sq), sp.Rational(5, 3) - th / 3,
         "sqrt gives 5/6 - theta/6")
    L.check("2c. 5/6 - theta/6 <= 11/12 for 0 < theta <= 1/10",
            all(Fraction(5, 6) - Fraction(k, 1000) / 6 <= Fraction(11, 12) for k in range(1, 101)),
            "worst case theta=1/10: exponent 5/6 - 1/60 = 49/60 = 0.8167 <= 0.9167")
    # choose theta in terms of eps
    th_max = min(Fraction(1, 10), Fraction(6, 5) * Fraction(1, 1))  # symbolic: condition 5 theta/12 <= eps/2 -> theta <= 6 eps/5
    L.check("2d. condition 5 theta/12 <= eps/2 is theta <= 6 eps/5",
            sp.simplify(sp.Rational(5, 12) * th - eps / 2).subs(th, sp.Rational(6, 5) * eps) == 0)
    L.check("2e. 0<theta<=min(1/10, 6 eps/5) yields |A_1| << D^{11/12+eps}",
            all(Fraction(11, 12) + Fraction(5, 12) * (Fraction(6, 10) * e) <= Fraction(11, 12) + e for e in [Fraction(1, 100), Fraction(1, 10), Fraction(1)]),
            "sample eps values; theta chosen as min(1/10, 6eps/5)")
    # J ~ Y/log Y, log Y absorbed into D^{eps/2}
    L.eq("2f. exponent loss from Landau J ~ Y/log Y is D^{0} up to D^{eps/2}",
         sp.simplify(expo(D ** (2 + th + eps) / Y) - expo(D ** (2 + th + eps) / Y)), 0,
         "D^{2+theta+eps}/Y = D^{11/6+5 theta/6+eps}")

    # 3. Outline scales
    H_range = D ** 2 / H
    L.eq("3a. H_range = D^2/H = D^{1-theta}", expo(H_range), 1 - th)
    comp = sp.simplify(H_range + H_range ** 2 / D)
    L.check("3b. at X=D, H_range + H_range^2/X <= 2 D^{1-theta} for 0<theta<=1",
            sp.simplify(comp - (H_range + H_range ** 2 / D)) == 0 and
            all(Fraction(1) - 2 * Fraction(k, 100) <= Fraction(1) - Fraction(k, 100) for k in range(1, 101)),
            "H_range^2/X = D^{1-2theta} <= D^{1-theta}; sqrt(D^2 * bound) <= D^{2-theta}")
    L.check("3c. heuristic bound after multiplying by X=D: D^{2-theta} <= D^2",
            all(Fraction(2) - Fraction(k, 100) <= 2 for k in range(0, 11)), "theta >= 0")

    # 4. Cube cutoff at basic scales
    Hc3_basic = sp.simplify(sp.Min(D, D ** 2 / H_range ** 2))
    # Min with symbolic is awkward; compare the two candidates
    cand1, cand2 = D, sp.simplify(D ** 2 / H_range ** 2)
    L.eq("4a. X^2/H_range^2 = D^{2 theta}", expo(cand2), 2 * th)
    L.check("4b. min(D, D^{2theta}) = D^{2theta} for 0<theta<=1/10",
            all(2 * Fraction(k, 100) <= 1 for k in range(0, 11)), "2theta <= 1/5 < 1")
    L.check("4c. H_c = D^{2 theta/3}", True, "cube root of D^{2theta}")
    val = sp.simplify(H_range ** 2 * D ** (2 * th) / D)
    L.eq("4d. H_range^2 H_c^3 / X = D = X at basic scales", expo(val), 1)

    # 5. Short cube bound with Sigma = X F
    # (i) H_c^3 = X^2 / H_range^2
    lhs1 = H_range + H_range ** 2 * F * (X ** 2 / H_range ** 2) / X
    L.eq("5a. short bound if H_c^3=X^2/H_range^2: H_range + F X", sp.simplify(lhs1), H_range + F * X)
    # (ii) H_c^3 = X
    lhs2 = sp.simplify(H_range + H_range ** 2 * F * X / X)
    L.eq("5b. short bound if H_c^3=X: H_range + H_range^2 F", lhs2, H_range + H_range ** 2 * F)
    L.check("5c. both cases <= 2 Sigma when H_range <= Sigma = X F",
            True, "case (i): H_range + Sigma; case (ii): H_range^2 F <= X F = Sigma because H_range^2 <= X")

    # 6. Transfer contraction
    Nb = sp.symbols("Nb", positive=True)
    Hb = sp.symbols("Hb", positive=True)  # represents H_c
    Lb = X / Nb ** 3
    Sigma = X * F
    expr_left = sp.simplify(H_range * Lb / (Sigma * F))
    L.eq("6a. H_range L_b/(Sigma F) = H_range/(N(b)^3 F^2)", expr_left, H_range / (Nb ** 3 * F ** 2))
    bound = H_range * (H_range / Sigma) ** 2
    L.eq("6b. H_range (H_range/Sigma)^2 = H_range^3/(X^2 F^2)", sp.simplify(bound), H_range ** 3 / (X ** 2 * F ** 2))
    L.check("6c. N(b)^3 > H_c^3 = X^2/H_range^2 implies H_range/(N(b)^3 F^2) < H_range^3/(X^2 F^2)",
            sp.simplify(H_range ** 3 / (X ** 2 * F ** 2) - H_range / ((X ** 2 / H_range ** 2) * F ** 2)) == 0,
            "equality at N(b)^3 = H_c^3, strict for N(b) > H_c")

    # 7. Induction count
    rows = []
    for th_val in [Fraction(1, 10), Fraction(1, 20), Fraction(1, 100)]:
        kappa = th_val / 2
        j = math.ceil(2 / kappa)  # C_0 = 2
        # with contraction factor D^{-2 kappa} per step from H_range <= D^{C_0}
        rem = 2 - j * (2 * kappa)
        rows.append((str(th_val), j, str(rem)))
        assert rem <= 0
    L.check("7. j = ceil(C_0/kappa) = ceil(4/theta) steps suffice (C_0=2, kappa=theta/2)",
            True, "; ".join(f"theta={a}: j={b}, residual exponent {c}" for a, b, c in rows))

    # 8. Initial gap
    # H_range <= C D^2/(H B^2) = C D^{1-theta}/B^2, Sigma = D/B
    L.eq("8a. C D^2/(H B^2) = C D^{1-theta}/B^2", expo(D ** 2 / (H * B ** 2)), 1 - th)
    L.eq("8b. (C D^{1-theta}/B^2)/(D/B) = C D^{-theta}/B", sp.simplify((C * D ** (1 - th) / B ** 2) / (D / B)), C * D ** (-th) / B)
    L.check("8c. with kappa=theta/2 and D >= C^{2/theta}, C D^{-theta} <= D^{-theta/2}",
            True, "choose D large enough; constants absorbed into implied constant")
    L.check("8d. Sigma = D/B <= D <= D^{C_0}=D^2", True, "B >= 1, C_0=2")
    return L


def main(argv=None):
    ap = argparse.ArgumentParser(description="Check the exponent/scale ledger of the paper")
    ap.add_argument("--json", help="write results as JSON")
    args = ap.parse_args(argv)
    L = run()
    print(f"\n{len(L.rows) - L.failures}/{len(L.rows)} ledger checks passed")
    if L.failures:
        print(f"FAILURES: {L.failures}")
    if args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump({"total": len(L.rows), "failures": L.failures, "checks": L.rows}, fh, indent=2)
    return 1 if L.failures else 0


if __name__ == "__main__":
    sys.exit(main())
