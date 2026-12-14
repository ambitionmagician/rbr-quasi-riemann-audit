#!/usr/bin/env python3
"""check_arithmetic_identities.py

Finite numerical checks of the arithmetic identities used in the audit of
"The Quasi-Riemann Hypothesis" (OpenAI Math Release, 5 Oct 2026).

What is checked (all over O = Z[omega], omega = exp(2*pi*i/3)):
  A. Lemma 4.1 (Appendix A.1), for small squarefree primary n:
       gamma_j(n) gamma_{-j}(n) = chi_n(-1)^j
       gamma_2(n)^3 = mu(n) alpha(n)
       gamma_1(n) gamma_2(n) = mu(n) alpha(n) G(n),  G(n) = conj(chi_n(4)) gamma_3(n)
       alpha-conjugated conversion identities (convert1), (convert2)
       gamma_0(n) = mu(n)
  B. The quadratic Gauss sum formula (A.4)-(A.5):
       Gamma_quad(a + b omega) = (1 + i^{-b} + i^a + i^{b-a}) / 2
       and Gamma_quad(c) = gamma_3(c) for squarefree c prime to 2.
  C. Reciprocity data: R(a,b) = chi_b(a) / chi_a(b) = Gamma_quad(ab)/(Gamma_quad(a)Gamma_quad(b))
       G(ab) = G(a) G(b) R(a,b),  a_xi(ab) = a_xi(a) a_xi(b) chi_b(a)^4.
  D. The local theta transformation identity (A.31) (ray-local-transform),
     for every small prime p | 6 and all j = 0..5, with c_0 = 1, r = p:
       sum_{h != 0} C_{p,j}(h) chi_p(a)^{-2} e(eps h^{-1} lambda^4 ell / p)
         = chi_p(sigma_p)^{-2} omega_{p,j} B_{p,j}(lambda^4 ell),
     where a = sigma_p h mod p, sigma_p = lambda^2, eps = -((lambda^3) sigma_p)^{-1},
     C_{p,j}(h) = N(p)^{-1} sum_y chi_p^j(y) e(-h y / p).

The identities are evaluated from their definitions by finite sums.  A PASS
is evidence that the finite algebra of the lemma is consistent; it does not
verify any limiting argument, smoothing, or the analytic theta input.

Dependencies: Python standard library only.
Usage:
  python check_arithmetic_identities.py            # run all checks
  python check_arithmetic_identities.py --json out.json
"""
from __future__ import annotations

import argparse
import cmath
import json
import math
import sys
from itertools import product
from typing import Dict, List, Tuple

OMEGA = complex(-0.5, math.sqrt(3.0) / 2.0)
TOL = 1e-8


def mul(z, w):
    a, b = z
    c, d = w
    return (a * c - b * d, a * d + b * c - b * d)


def conj(z):
    a, b = z
    return (a - b, -b)


def norm(z):
    a, b = z
    return a * a - a * b + b * b


def to_c(z):
    return complex(z[0], 0) + complex(z[1], 0) * OMEGA


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def primary_primes(norm_max: int) -> List[Tuple[int, int]]:
    """Primary primes pi = a + b omega (a = 1 mod 3, b = 0 mod 3) of norm <= norm_max."""
    out = []
    lim = int(math.isqrt(4 * norm_max // 3)) + 4
    for a in range(-lim, lim + 1):
        if a % 3 != 1:
            continue
        for b in range(-lim, lim + 1):
            if b % 3 != 0:
                continue
            q = norm((a, b))
            if 7 <= q <= norm_max and q % 3 == 1 and is_prime(q):
                out.append((a, b))
    # primary generator is unique per prime ideal; distinct pairs are non-associate
    out = sorted(set(out), key=lambda z: (norm(z), z[0], z[1]))
    return out


class Field:
    """O/(pi) = F_q for a primary prime pi = (a,b), via omega -> r."""

    def __init__(self, pi):
        self.pi = pi
        self.q = norm(pi)
        a, b = pi
        assert is_prime(self.q) and self.q % 3 == 1
        self.r = (-a * pow(b % self.q, -1, self.q)) % self.q
        assert (self.r * self.r + self.r + 1) % self.q == 0
        # identification of the six units of O with sixth roots of unity in C
        units = {
            (1, 0): 1 + 0j,
            (-1, 0): -1 + 0j,
            (0, 1): cmath.exp(2j * math.pi / 3),
            (0, -1): cmath.exp(5j * math.pi / 3),
            (-1, -1): cmath.exp(4j * math.pi / 3),
            (1, 1): cmath.exp(1j * math.pi / 3),
        }
        self.mu6 = {}
        for pair, val in units.items():
            t = self.map(pair)
            assert all(abs(t - u) > 0 for u in self.mu6), "unit images collide"
            self.mu6[t] = val
        assert len(self.mu6) == 6

    def map(self, pair):
        return (pair[0] + pair[1] * self.r) % self.q

    def chi(self, t):
        """Sextic residue symbol chi_pi(t) in C, or 0 for t = 0."""
        t %= self.q
        if t == 0:
            return 0j
        v = pow(t, (self.q - 1) // 6, self.q)
        if v not in self.mu6:
            raise AssertionError("chi value is not a sixth root of unity")
        return self.mu6[v]

    def chipow(self, t, j):
        """chi^j with zero-extension chi^0(0) = 0 (paper convention)."""
        t %= self.q
        if t == 0:
            return 0j
        return self.chi(t) ** j

    def e(self, t):
        """e(t/pi) = exp(-2*pi*i*b*t/q) for t in F_q, pi = (a,b)."""
        return cmath.exp(-2j * math.pi * self.pi[1] * (t % self.q) / self.q)


def gauss_prime(F: Field, j: int) -> complex:
    q = F.q
    s = sum(F.chipow(t, j) * F.e(t) for t in range(1, q))
    return s / math.sqrt(q)


class CNumber:
    """A squarefree primary element n = product of distinct primary primes."""

    def __init__(self, n: Tuple[int, int], primes: List[Tuple[int, int]]):
        self.n = n
        self.primes = primes
        self.fields = [Field(p) for p in primes]
        self.Q = 1
        for p in primes:
            self.Q *= norm(p)
        assert norm(n) == self.Q
        # CRT idempotents in O/(n), found by direct search (Q is tiny here)
        self.idem = []
        for i, Fi in enumerate(self.fields):
            found = None
            for u in range(self.Q):
                for v in range(self.Q):
                    if all(Fj.map((u, v)) == (1 if j == i else 0)
                           for j, Fj in enumerate(self.fields)):
                        found = (u, v)
                        break
                if found is not None:
                    break
            if found is None:
                raise AssertionError("CRT idempotent not found")
            self.idem.append(found)

    def tuples(self):
        return product(*[range(F.q) for F in self.fields])

    def chi(self, tup) -> complex:
        v = 1 + 0j
        for F, t in zip(self.fields, tup):
            c = F.chi(t)
            if c == 0:
                return 0j
            v *= c
        return v

    def chipow(self, tup, j: int) -> complex:
        if any(t == 0 for t in tup):
            return 0j
        return self.chi(tup) ** j

    def e(self, tup) -> complex:
        # reconstruct x = sum t_i E_i in O/(n); e(x/n) = exp(2*pi*i*v/Q) for x*conj(n) = u + v omega
        x = (0, 0)
        for t, E in zip(tup, self.idem):
            x = (x[0] + t * E[0], x[1] + t * E[1])
        x = (x[0] % self.Q, x[1] % self.Q)
        w = mul(x, conj(self.n))
        return cmath.exp(2j * math.pi * (w[1] % self.Q) / self.Q)

    def gauss(self, j: int) -> complex:
        s = 0j
        for tup in self.tuples():
            s += self.chipow(tup, j) * self.e(tup)
        return s / math.sqrt(self.Q)

    def value(self, pair) -> complex:
        """chi_n(pair) for an element of O."""
        tup = tuple(F.map(pair) for F in self.fields)
        return self.chi(tup)


class Report:
    def __init__(self):
        self.rows = []
        self.failures = 0

    def check(self, group: str, name: str, ok: bool, detail: str = ""):
        self.rows.append({"group": group, "name": name, "ok": bool(ok), "detail": detail})
        if not ok:
            self.failures += 1

    def close(self, group: str, name: str, got: complex, want: complex, detail: str = ""):
        err = abs(got - want)
        self.check(group, name, err < TOL, f"error={err:.2e}{(' ' + detail) if detail else ''}")


def gamma_quad(c) -> complex:
    """Closed formula Gamma_quad(a+b omega) = (1 + i^{-b} + i^a + i^{b-a})/2."""
    a, b = c
    i = 1j
    return (1 + i ** (-b) + i ** a + i ** (b - a)) / 2


def gamma_quad_direct(c) -> complex:
    """Direct definition (1/2) sum_{y mod 2O} e(-c y^2/4): exact with integer coordinates."""
    total = 0j
    for y in [(0, 0), (1, 0), (0, 1), (1, 1)]:
        y2 = mul(y, y)
        cy2 = mul(c, y2)
        # e(-(u + v omega)/4) = exp(2*pi*i * (-v)/4)
        total += cmath.exp(2j * math.pi * ((-cy2[1]) % 4) / 4)
    return total / 2


def run(norm_max: int = 31):
    rep = Report()
    primes = primary_primes(norm_max)
    # keep the list small and varied: two primes above each of 7, 13, 19, 31
    primes = [p for p in primes if norm(p) in (7, 13, 19, 31)]
    rep.check("setup", f"primary primes of norm <= {norm_max}", len(primes) >= 4,
              f"{len(primes)} primes: {primes}")

    # sanity: e(t/pi) formula against the complex definition
    ok_e = True
    for p in primes:
        F = Field(p)
        for t in range(F.q):
            direct = cmath.exp(4j * math.pi * (t / to_c(p)).imag / math.sqrt(3))
            if abs(direct - F.e(t)) > 1e-10:
                ok_e = False
    rep.check("setup", "additive character e(t/pi) = exp(-2*pi*i*b*t/q)", ok_e)

    # build squarefree test elements: single primes and products of two coprime primes
    numbers: List[CNumber] = []
    for p in primes:
        numbers.append(CNumber(p, [p]))
    for i in range(len(primes)):
        for j in range(i + 1, len(primes)):
            if norm(primes[i]) == norm(primes[j]):
                continue  # distinct primes above the same rational prime are still coprime ideals
            n = mul(primes[i], primes[j])
            numbers.append(CNumber(n, [primes[i], primes[j]]))
    # the two primes above the same rational prime are also coprime ideals; add one such pair
    same = {}
    for p in primes:
        same.setdefault(norm(p), []).append(p)
    for q, ps in same.items():
        if len(ps) == 2:
            n = mul(ps[0], ps[1])
            if all(norm(n) != N.Q for N in numbers):
                numbers.append(CNumber(n, ps))
    rep.check("setup", "squarefree test elements built", len(numbers) >= 8, f"{len(numbers)} elements")

    # cache Gauss sums
    G = {}
    for N in numbers:
        for j in range(-5, 6):
            G[(N.n, j)] = N.gauss(j)

    # ---- A. Lemma 4.1 identities -------------------------------------
    for N in numbers:
        n = N.n
        mu = (-1) ** len(N.primes)
        alpha = to_c(n) / abs(to_c(n))
        chi_m1 = N.value((-1, 0))
        chi_4 = N.value((4, 0))
        gm = lambda j: G[(n, j)]
        tag = f"n={n} (N={N.Q})"
        for j in (1, 2, 3, 4, 5):
            rep.close("A", f"gamma_{j}*gamma_{-j}=chi(-1)^{j} [{tag}]", gm(j) * gm(-j), chi_m1 ** j)
        rep.close("A", f"gamma_2^3 = mu*alpha [{tag}]", gm(2) ** 3, mu * alpha)
        rep.close("A", f"gamma_0 = mu/sqrt(N) [{tag}]", gm(0), mu / math.sqrt(N.Q))
        Gval = chi_4.conjugate() * gm(3)
        rep.close("A", f"gamma_1*gamma_2 = mu*alpha*G [{tag}]", gm(1) * gm(2), mu * alpha * Gval)
        rep.close("A", f"convert1: conj(alpha)*gamma_2*gamma_1 = mu*G [{tag}]",
                  alpha.conjugate() * gm(2) * gm(1), mu * Gval)
        rep.close("A", f"convert2: mu*gamma_-1 = chi(-1)*G^-1*conj(alpha)*gamma_2 [{tag}]",
                  mu * gm(-1), chi_m1 * Gval.conjugate() * alpha.conjugate() * gm(2))
        # Gamma_quad formula and Gamma_quad = gamma_3 (squarefree n, (n,2)=1)
        rep.close("A", f"Gamma_quad closed = direct 1/2 sum y mod 2O [{tag}]",
                  gamma_quad(n), gamma_quad_direct(n))
        rep.close("A", f"Gamma_quad(n) = gamma_3(n) [{tag}]", gamma_quad(n), gm(3))

    # ---- B/C. Reciprocity, G multiplicativity, a_xi multiplicativity ----
    for i in range(len(numbers)):
        for j in range(len(numbers)):
            A, B = numbers[i], numbers[j]
            if set(A.primes) & set(B.primes):
                continue
            # coprime squarefree elements; restrict to small norms for speed
            if A.Q * B.Q > 700:
                continue
            a, b = A.n, B.n
            alpha_a = to_c(a) / abs(to_c(a))
            alpha_b = to_c(b) / abs(to_c(b))
            chi_b_a = B.value(a)
            chi_a_b = A.value(b)
            if abs(chi_b_a) < 0.5 or abs(chi_a_b) < 0.5:
                continue
            Gm = lambda N, val: N.value((4, 0)).conjugate() * G[(N.n, 3)]
            Ra_b = chi_b_a / chi_a_b
            tag = f"a={a}, b={b}"
            rep.check("C", f"R(a,b) is +/-1 [{tag}]", abs(abs(Ra_b) - 1) < TOL and abs(Ra_b.imag) < TOL)
            rep.close("C", f"R(a,b) = Gamma_quad(ab)/(Gamma_quad(a)Gamma_quad(b)) [{tag}]",
                      gamma_quad(mul(a, b)) / (gamma_quad(a) * gamma_quad(b)), Ra_b)
            ab = mul(a, b)
            AB = CNumber(ab, A.primes + B.primes)
            G_ab = AB.value((4, 0)).conjugate() * AB.gauss(3)
            rep.close("C", f"G(ab) = G(a)G(b)R(a,b) [{tag}]", G_ab, Gm(A, None) * Gm(B, None) * Ra_b)
            # a_xi(ab) = a_xi(a)a_xi(b) chi_b(a)^4 with xi = 1
            a_xi = lambda N, val: alpha_a if False else None
            aa = alpha_a.conjugate() * G[(a, 2)]
            bb = alpha_b.conjugate() * G[(b, 2)]
            aab = to_c(ab).conjugate() / abs(to_c(ab)) * AB.gauss(2)
            rep.close("C", f"a_xi(ab) = a_xi(a)a_xi(b)chi_b(a)^4 (xi=1) [{tag}]",
                      aab, aa * bb * chi_b_a ** 4)

    # ---- D. Local theta transformation identity (A.31) -------------------
    lam = (1, 2)
    lam2 = mul(lam, lam)          # -3
    lam3 = mul(lam2, lam)         # -3 lambda
    lam4 = mul(lam2, lam2)        # 9
    assert lam2 == (-3, 0) and lam4 == (9, 0)
    for p in primes:
        F = Field(p)
        q = F.q
        sigma = F.map(lam2) % q
        D0 = F.map(lam3) % q
        assert sigma != 0 and D0 != 0
        eps = (-pow((D0 * sigma) % q, -1, q)) % q
        gam = {j: gauss_prime(F, j) for j in range(6)}
        # direct Fourier coefficients C_{p,j}(h) from the definition
        C = {}
        for j in range(6):
            for h in range(q):
                s = 0j
                for y in range(q):
                    s += F.chipow(y, j) * F.e((-h * y) % q)
                C[(j, h)] = s / q
        for j in range(6):
            # omega_{p,j}
            if j not in (0, 4):
                omega_pj = F.chipow(q - 1, j) * gam[j] * gam[(j + 2) % 6] * (F.chipow(eps, j + 2).conjugate() if F.chipow(eps, j + 2) != 0 else 0j)
                # chi(eps)^{-(j+2)} = chi(eps)^{-j-2}
                omega_pj = F.chipow(q - 1, j) * gam[j] * gam[(j + 2) % 6] * F.chipow(eps, -j - 2)
            elif j == 4:
                omega_pj = gam[4]
            else:
                omega_pj = -gam[2] * F.chipow(eps, -2)
            for ell in list(range(q)):
                x = (F.map(lam4) * ell) % q
                if j not in (0, 4):
                    B = F.chipow(x, -j - 2)
                elif j == 4:
                    B = (1 / math.sqrt(q)) * ((-1 + q * (1 if x == 0 else 0)))
                else:
                    B = (1 / math.sqrt(q)) * F.chipow(x, -2)
                lhs = 0j
                for h in range(1, q):
                    a_el = (sigma * h) % q
                    expo = eps * pow(h, -1, q) % q
                    phase = F.e(expo * (F.map(lam4) * ell % q) % q)
                    lhs += C[(j, h)] * F.chipow(a_el, -2) * phase
                rhs = F.chipow(sigma, -2) * omega_pj * B
                err = abs(lhs - rhs)
                if err >= TOL:
                    rep.check("D", f"local identity p={p}, j={j}, ell={ell}", False, f"error={err:.2e}")
                    break
            else:
                rep.check("D", f"local identity p={p}, j={j} (all ell)", True, "")
    return rep


def main(argv=None):
    ap = argparse.ArgumentParser(description="Finite checks of Lemma 4.1 and the local theta identity (A.31)")
    ap.add_argument("--json", help="write detailed results as JSON")
    ap.add_argument("--norm-max", type=int, default=31, help="largest prime norm used (default 31)")
    args = ap.parse_args(argv)
    rep = run(args.norm_max)
    groups = {}
    for row in rep.rows:
        g = groups.setdefault(row["group"], [0, 0])
        g[0] += 1
        g[1] += 0 if row["ok"] else 1
    for g, (tot, bad) in sorted(groups.items()):
        print(f"group {g}: {tot - bad}/{tot} passed")
    if rep.failures:
        print(f"FAILURES: {rep.failures}")
        for row in rep.rows:
            if not row["ok"]:
                print("  FAIL", row["group"], row["name"], row["detail"])
    else:
        print(f"ALL CHECKS PASSED ({len(rep.rows)} checks)")
    if args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump({"total": len(rep.rows), "failures": rep.failures,
                       "groups": {g: {"total": t, "failed": b} for g, (t, b) in groups.items()},
                       "checks": rep.rows}, fh, indent=2)
    return 1 if rep.failures else 0


if __name__ == "__main__":
    sys.exit(main())
