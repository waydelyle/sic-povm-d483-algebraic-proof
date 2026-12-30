#!/usr/bin/env python3
"""Hardened Krawczyk CAP verifier v3. All bounds are Arb balls; all symmetry identities are exact integer checks.

Defects closed (1-6):
  1. Unitary checks are mandatory for every nontrivial generator in stabilizer_mats.
  2. Each unitary is linked to its symplectic matrix: U X U^-1 and U Z U^-1 are checked in exact integer arithmetic.
  3. The chart is ball valued (basis_rad, offset_rad), and Krawczyk holds for every chart in the hull.
  4. level1_krawczyk_root and level1_sic_enclosure are separate; the second needs norm and overlap errors < sic_tol.
  5. Basis invariance is relative, |U b - lam b|_inf / |b|_2 < tol, and U v(X) = lam v(X) is tested on the box itself.
     Tolerances in the certificate can only tighten the ceilings below.
  6. basis_rad > 0 alone proves nothing. The verifier applies the exact group projector Pi to every listed chart
     vector and requires Pi b_k to lie inside the hull of b_k. So the hull is proved to contain a chart of the exact V_G.

Why (6) gives exact symmetry. Let U be a listed Clifford unitary. Its conjugation action on X, Z is known exactly, with
phases as rational numbers of turns. If the n-th power of that action is the identity, U^n commutes with X and Z, so
U^n = c I by Schur. The declared eigenvalue is replaced by the exact n-th root of c next to it, and
Pi_U = (1/n) sum_k lam^-k U^k is the exact eigenprojector. If the actions of U_1, U_2 commute exactly, then
U_1 U_2 = c U_2 U_1 with c^n = 1; an Arb enclosure isolates c = 1, so the projectors commute and their product
projects onto the joint eigenspace V_G.

level2 closure: v in V_G exactly, |v| = 1, and all but one orbit at 1/(d+1) force the last orbit, because
sum_p |<v|D_p|v>|^2 = d |v|^4.

Unitary check types: perm (P v)[j] = v[mult j]; zauner_odd; clifford_kernel U_ij = e(phase_turns + E_ij/modulus)/sqrt(d);
matrix_unitary (decimal entries, tolerance based, so it can support level 1 only).
Exit code 0 iff the required level holds: --require root | enclosure (default) | unconditional.
"""

import argparse
import gzip
import json
import lzma
import math
import re
import sys
from fractions import Fraction
from typing import Any, Dict, List, Tuple
from flint import acb, acb_mat, arb, arb_mat, ctx

NUM_RE = re.compile(r"^-?[0-9]+(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?$")
MAX_ABS_EXP = 100000
STAB_TOL_CEILING = "1e-50"   # relative basis invariance, covariance of matrix_unitary
BOX_TOL_CEILING = "1e-50"    # U v(X) - lam v(X) on the whole box
SIC_TOL_CEILING = "1e-30"    # norm and squared-overlap errors on the whole box
MAX_ORDER = 64


def _reject_nonfinite_constant(val: str) -> None:
    raise ValueError(f"Non-finite JSON constant rejected: {val!r}")


def _parse_finite_float(text: str) -> float:
    val = float(text)
    if not math.isfinite(val):
        raise ValueError(f"Non-finite JSON float rejected: {text!r}")
    return val


def require_int(val: Any, name: str = "value", *, min_value: int = None, max_value: int = None) -> int:
    if isinstance(val, bool) or not isinstance(val, int):
        raise ValueError(f"{name} must be an exact integer (got {type(val).__name__})")
    if min_value is not None and val < min_value:
        raise ValueError(f"{name}={val} must be >= {min_value}")
    if max_value is not None and val > max_value:
        raise ValueError(f"{name}={val} must be <= {max_value}")
    return val


def parse_arb(s: Any, rad: arb = None) -> arb:
    if isinstance(s, int) and not isinstance(s, bool):
        val = arb(s)
    elif isinstance(s, str):
        text = s.strip()
        if not NUM_RE.fullmatch(text):
            raise ValueError(f"Invalid exact decimal string for Arb: {str(s)[:80]!r}")
        idx = max(text.find("e"), text.find("E"))
        if idx != -1:
            exp_val = int(text[idx + 1 :])
            if abs(exp_val) > MAX_ABS_EXP:
                raise ValueError(f"Exponent overflow in Arb string: {text[:80]!r}")
        val = arb(text)
    else:
        raise ValueError(f"Invalid exact decimal string for Arb: {str(s)[:80]!r}")
    if not val.is_finite():
        raise ValueError(f"Non-finite Arb value from input: {str(s)[:80]!r}")
    if rad is None or rad.is_zero():
        return val
    if not rad.is_finite() or rad < 0:
        raise ValueError("Invalid non-finite or negative Arb radius")
    out = val + arb(0, rad.abs_upper())
    if not out.is_finite():
        raise ValueError("Non-finite Arb ball after adding radius")
    return out


def parse_acb(pair: Any, rad: arb = None) -> acb:
    if not (isinstance(pair, (list, tuple)) and len(pair) == 2):
        raise ValueError("Expected [re, im] pair")
    return acb(parse_arb(pair[0], rad), parse_arb(pair[1], rad))


def arb_upper_str(x: arb, digits: int = 16) -> str:
    return x.abs_upper().str(digits, radius=False)


def umax(values) -> arb:
    """Largest upper bound of |x|. A non-finite entry raises instead of being skipped by a false comparison."""
    best = arb(0)
    for x in values:
        u = abs(x).abs_upper()
        if not u.is_finite():
            raise ValueError("Non-finite ball in a certified maximum")
        if u > best:
            best = u
    return best


def tolerance(cert: Dict[str, Any], key: str, ceiling: str) -> arb:
    cap = parse_arb(ceiling)
    val = parse_arb(cert.get(key, ceiling))
    if not val > 0:
        raise ValueError(f"{key} must be positive")
    return val if val < cap else cap


def norm2(vec: List[acb]) -> arb:
    return sum((z.real * z.real + z.imag * z.imag for z in vec), arb(0)).sqrt()


def build_wh_roots(d: int) -> List[acb]:
    return [(acb(2 * k) / d).exp_pi_i() for k in range(d)]


def generate_stabilizer_group(d: int, stabilizer_mats: List[List[int]]):
    if not isinstance(stabilizer_mats, list):
        raise ValueError("stabilizer_mats must be a list")
    gens: List[Tuple[int, int, int, int]] = []
    for M in stabilizer_mats:
        if not (isinstance(M, list) and len(M) == 4 and all(isinstance(t, int) and not isinstance(t, bool) for t in M)):
            raise ValueError(f"Invalid matrix entry: {M}")
        a, b, c, e = [t % d for t in M]
        det = (a * e - b * c) % d
        if det != 1:
            raise ValueError(f"Stabilizer matrix {M} has det={det} != 1 mod {d}")
        gens.append((a, b, c, e))

    group = {(1 % d, 0, 0, 1 % d)}
    queue = list(group)
    while queue:
        a1, b1, c1, e1 = queue.pop()
        for a2, b2, c2, e2 in gens:
            prod = (
                (a1 * a2 + b1 * c2) % d,
                (a1 * b2 + b1 * e2) % d,
                (c1 * a2 + e1 * c2) % d,
                (c1 * b2 + e1 * e2) % d,
            )
            if prod not in group:
                group.add(prod)
                queue.append(prod)
                if len(group) > 2000:
                    raise ValueError("Stabilizer group closure exceeded safety cap 2000")

    full_group = set(group)
    for a, b, c, e in group:
        full_group.add(((-a) % d, (-b) % d, (-c) % d, (-e) % d))
    return gens, group, full_group


def check_orbit_completeness(
    d: int,
    stabilizer_mats: List[List[int]],
    orbit_reps: List[List[int]],
) -> Tuple[Dict[str, Any], Dict[Tuple[int, int], int], List[Tuple[int, int, int, int]]]:
    require_int(d, "d", min_value=3)
    if not isinstance(orbit_reps, list):
        raise ValueError("orbit_reps must be a list")
    gens, group, full_group = generate_stabilizer_group(d, stabilizer_mats)

    covered = set()
    orbit_sizes = []
    duplicate_orbits = 0
    pq_to_orb: Dict[Tuple[int, int], int] = {}
    for oidx, rep in enumerate(orbit_reps):
        if not (isinstance(rep, list) and len(rep) == 2 and all(isinstance(t, int) and not isinstance(t, bool) for t in rep)):
            raise ValueError(f"Invalid orbit rep: {rep}")
        p0, q0 = rep[0] % d, rep[1] % d
        if p0 == 0 and q0 == 0:
            raise ValueError("Identity (0,0) must not appear in non-identity orbit reps")
        orb = set()
        for a, b, c, e in full_group:
            pt = ((a * p0 + b * q0) % d, (c * p0 + e * q0) % d)
            orb.add(pt)
            pq_to_orb[pt] = oidx
        if orb & covered:
            duplicate_orbits += 1
        covered.update(orb)
        orbit_sizes.append(len(orb))

    expected = d * d - 1
    complete = (len(covered) == expected) and (duplicate_orbits == 0) and (sum(orbit_sizes) == expected)
    report = {
        "stabilizer_order": len(group),
        "effective_orbit_group_order": len(full_group),
        "num_orbits": len(orbit_reps),
        "covered_displacements": len(covered),
        "expected_displacements": expected,
        "sum_orbit_sizes": sum(orbit_sizes),
        "duplicate_orbits": duplicate_orbits,
        "complete": complete,
    }
    return report, pq_to_orb, gens


# ---------- exact Clifford unitaries ----------
# A word (f, a, c) is e(f) X^a Z^c with f a Fraction in turns; Z X = omega X Z.

def wmul(d, u, v):
    return ((u[0] + v[0] + Fraction(u[2] * v[1], d)) % 1, (u[1] + v[1]) % d, (u[2] + v[2]) % d)


def wpow(d, u, n):
    out = (Fraction(0), 0, 0)
    for _ in range(n):
        out = wmul(d, out, u)
    return out


def aut_apply(d, phi, w):
    f, a, c = wmul(d, wpow(d, phi[0], w[1]), wpow(d, phi[1], w[2]))
    return ((f + w[0]) % 1, a, c)


def aut_compose(d, phi, psi):
    """phi after psi, as images of X and Z"""
    return (aut_apply(d, phi, psi[0]), aut_apply(d, phi, psi[1]))


class ExactUnitary:
    """perm, zauner_odd or clifford_kernel, with exactly verified conjugation action."""

    def __init__(self, d: int, chk: Dict[str, Any]):
        self.d, self.kind = d, chk["type"]
        ident = ((Fraction(0), 1, 0), (Fraction(0), 0, 1))
        if self.kind == "perm":
            m = require_int(chk["mult"], "perm.mult") % d
            inv = pow(m, -1, d)                              # raises unless invertible
            # P|k> = |k/m>
            # P X|k> = |(k+1)/m> = X^(1/m) P|k> and P Z|k> = w^k |k/m> = Z^m P|k>
            if any((m * (k * inv % d) - k) % d for k in range(d)):
                raise ValueError("perm covariance failed")
            self.mult, self.matrix = m, (inv, 0, 0, m)
            self.phi = ((Fraction(0), inv, 0), (Fraction(0), 0, m))
            self.declared = acb(1)
        else:
            if self.kind == "zauner_odd":
                if d % 2 == 0:
                    raise ValueError("zauner_odd requires odd d")
                k = require_int(chk.get("k", 1), "zauner_odd.k") % d
                h = (d + 1) // 2
                self.N, self.turns = d, Fraction(d - 1, 24)
                E = [[k * (h * i * i + i * j) % d for j in range(d)] for i in range(d)]
                M = (0, -pow(k, -1, d) % d, k, d - 1)
                self.k = k
                scott_j = require_int(chk.get("scott_j", 0), "zauner_odd.scott_j")
                self.declared = (acb(2 * scott_j) / 3).exp_pi_i()
            else:
                self.N = require_int(chk["modulus"], "clifford_kernel.modulus", min_value=1)
                phase_turns = chk["phase_turns"]
                if not (isinstance(phase_turns, list) and len(phase_turns) == 2):
                    raise ValueError("Bad clifford_kernel phase_turns")
                pt_num = require_int(phase_turns[0], "clifford_kernel.phase_turns[0]")
                pt_den = require_int(phase_turns[1], "clifford_kernel.phase_turns[1]", min_value=1)
                self.turns = Fraction(pt_num, pt_den)
                E = chk["exponents"]
                raw_m = chk["matrix"]
                if not (isinstance(raw_m, list) and len(raw_m) == 4):
                    raise ValueError("Bad clifford_kernel matrix")
                M = tuple(require_int(t, "clifford_kernel.matrix") % d for t in raw_m)
                eig_turns = chk["eigenvalue_turns"]
                if not (isinstance(eig_turns, list) and len(eig_turns) == 2):
                    raise ValueError("Bad clifford_kernel eigenvalue_turns")
                num = require_int(eig_turns[0], "clifford_kernel.eigenvalue_turns[0]")
                den = require_int(eig_turns[1], "clifford_kernel.eigenvalue_turns[1]", min_value=1)
                self.declared = (acb(2 * num) / den).exp_pi_i()
                if self.N < 1 or self.N % d or not isinstance(E, list) or len(E) != d or any(not isinstance(r, list) or len(r) != d for r in E) or len(M) != 4:
                    raise ValueError("Bad clifford_kernel data")
                if not all(isinstance(t, int) and not isinstance(t, bool) for r in E for t in r):
                    raise ValueError("Kernel exponents must be integers")
            self.E, self.matrix = E, M
            self.phi = self._covariance()
        self.order = self._order(ident)
        if self.kind != "perm":
            self._tables()
        # U^n = c I exactly; replace the declared eigenvalue by the exact n-th root of c next to it
        w = [acb(int(j == 0)) for j in range(d)]
        for _ in range(self.order):
            w = self.apply(w)
        t = self.declared ** self.order / w[0]
        if not abs(t - 1).abs_upper() < parse_arb(STAB_TOL_CEILING):
            raise ValueError(f"Declared eigenvalue is not an eigenvalue of {self.kind}")
        self.lam = self.declared / (t.log() / self.order).exp()

    def _covariance(self):
        """U X = e(x) X^a Z^c U and U Z = e(z) X^b Z^e U, entry by entry in integers modulo N. Then U is unitary by
        Schur, since both sides generate irreducible WH representations and every row has unit norm."""
        d, N, E, (a, b, c, e) = self.d, self.N, self.E, self.matrix
        if (a * e - b * c) % d != 1:
            raise ValueError("Declared matrix is not symplectic")
        s = N // d
        x = (E[0][1 % d] - s * c * (-a) - E[-a % d][0]) % N
        z = (E[0][0] - s * e * (-b) - E[-b % d][0]) % N
        for i in range(d):
            Ei, Ea, Eb = E[i], E[(i - a) % d], E[(i - b) % d]
            cx, cz = x + s * c * (i - a), z + s * e * (i - b)
            for j in range(d):
                if (Ei[(j + 1) % d] - cx - Ea[j]) % N or (Ei[j] + s * j - cz - Eb[j]) % N:
                    raise ValueError(f"{self.kind} does not implement the declared symplectic matrix")
        return ((Fraction(x, N), a, c), (Fraction(z, N), b, e))

    def _order(self, ident):
        cur = self.phi
        for n in range(1, MAX_ORDER + 1):
            if cur == ident:
                return n
            cur = aut_compose(self.d, self.phi, cur)
        raise ValueError(f"Projective order of {self.kind} exceeds {MAX_ORDER}")

    def _tables(self):
        d = self.d
        pre = (acb(2 * self.turns.numerator) / self.turns.denominator).exp_pi_i() / arb(d).sqrt()
        if self.kind == "zauner_odd":
            h, w = (d + 1) // 2, build_wh_roots(d)
            self.row = [pre * w[self.k * h * i * i % d] for i in range(d)]
        else:
            root = [(acb(2 * t) / self.N).exp_pi_i() * pre for t in range(self.N)]
            self.U = acb_mat([[root[t % self.N] for t in r] for r in self.E])

    def apply(self, v):
        d = self.d
        if self.kind == "perm":
            return [v[self.mult * j % d] for j in range(d)]
        if self.kind == "zauner_odd":                       # sum_j w^(k i j) v_j is the DFT at index -k i
            ft = acb.dft(v)
            return [self.row[i] * ft[-self.k * i % d] for i in range(d)]
        col = self.U * acb_mat([[t] for t in v])
        return [col[i, 0] for i in range(d)]

    def project(self, v):
        """(1/n) sum_k lam^-k U^k v"""
        acc, cur, inv = list(v), v, 1 / self.lam
        for _ in range(1, self.order):
            cur = [inv * t for t in self.apply(cur)]
            acc = [s + t for s, t in zip(acc, cur)]
        return [t / self.order for t in acc]


class DecimalUnitary:
    """matrix_unitary: decimal entries, all tests within tolerance. Never supports exact symmetry."""

    kind = "matrix_unitary"

    def __init__(self, d: int, chk: Dict[str, Any]):
        U, UH = acb_mat(d, d), acb_mat(d, d)
        if len(chk["U"]) != d or any(len(r) != d for r in chk["U"]):
            raise ValueError("matrix_unitary has wrong shape")
        for i in range(d):
            for j in range(d):
                U[i, j] = parse_acb(chk["U"][i][j])
                UH[j, i] = U[i, j].conjugate()
        raw_m = chk["matrix"]
        if not (isinstance(raw_m, list) and len(raw_m) == 4):
            raise ValueError("matrix_unitary has wrong matrix shape")
        a, b, c, e = self.matrix = tuple(require_int(t, "matrix_unitary.matrix") % d for t in raw_m)
        if (a * e - b * c) % d != 1:
            raise ValueError("Declared matrix is not symplectic")
        om = build_wh_roots(d)

        def D(p, q):
            T = acb_mat(d, d)
            for j in range(d):
                T[(j + p) % d, j] = om[q * j % d]
            return T

        P = U * UH
        errs = [P[i, j] - int(i == j) for i in range(d) for j in range(d)]
        for src, dst in (((1, 0), (a, c)), ((0, 1), (b, e))):
            T, S = U * D(*src) * UH, D(*dst)
            lam = sum((S[i, j].conjugate() * T[i, j] for i in range(d) for j in range(d)), acb(0)) / d
            errs += [T[i, j] - lam * S[i, j] for i in range(d) for j in range(d)]
        self.d, self.U, self.cov_err, self.lam = d, U, umax(errs), parse_acb(chk["eigenvalue"])

    def apply(self, v):
        col = self.U * acb_mat([[t] for t in v])
        return [col[i, 0] for i in range(self.d)]


def verify_symmetry(d, chart, gens, checks, v_box, tol, box_tol) -> Dict[str, Any]:
    ident, minus = (1, 0, 0, 1), (d - 1, 0, 0, d - 1)       # -I preserves |<v|D_p|v>| for every v
    need = {g for g in gens if g not in (ident, minus)}
    rep = {"passed": not need, "exact_symmetry_certified": not need, "missing_generators": [], "generators": []}
    if not need:
        return rep
    units = []
    for chk in checks:
        try:
            units.append((DecimalUnitary if chk["type"] == "matrix_unitary" else ExactUnitary)(d, chk))
        except (ValueError, KeyError, TypeError, IndexError, ZeroDivisionError) as exc:
            rep["generators"].append({"type": str(chk.get("type")), "rejected": f"{type(exc).__name__}: {exc}"})
    bad = bool(rep["generators"])
    _, cov, _ = generate_stabilizer_group(d, [list(u.matrix) for u in units])
    rep["missing_generators"] = [list(g) for g in sorted(need - cov)]

    zero_offset = all(z.real.is_zero() and z.imag.is_zero() for z in chart["offset_acb"])
    vecs = chart["basis_acb"] + ([] if zero_offset else [chart["offset_acb"]])
    norms = [norm2(v) for v in vecs]
    if not all(n > 0 for n in norms):
        raise ValueError("A chart vector is not certified nonzero")
    v_norm = norm2(v_box)
    ok = not bad and not rep["missing_generators"]
    exact = [u for u in units if isinstance(u, ExactUnitary)]
    for u in units:
        rel = []
        for v, n in zip(vecs, norms):
            rel.append(umax(p - u.lam * q for p, q in zip(u.apply(v), v)) / n)
        rel = umax(rel)
        box = umax(p - u.lam * q for p, q in zip(u.apply(v_box), v_box))
        box_ok = bool(box < box_tol and v_norm > 0 and box / v_norm < box_tol)
        cov_err = getattr(u, "cov_err", arb(0))
        good = bool(rel < tol and box_ok and cov_err < tol)
        ok = ok and good
        rep["generators"].append({
            "type": u.kind, "symplectic_matrix": list(u.matrix), "exact_covariance": u in exact,
            "projective_order": getattr(u, "order", None), "covariance_err": arb_upper_str(cov_err),
            "relative_basis_invariance_err": arb_upper_str(rel), "box_vector_invariance_err": arb_upper_str(box), "passed": good})
    rep["passed"] = ok

    # exact symmetry: joint projector maps every chart vector into its own hull
    _, cov_exact, _ = generate_stabilizer_group(d, [list(u.matrix) for u in exact])
    reason = None
    if not ok:
        reason = "symmetry checks failed"
    elif need - cov_exact:
        reason = "some generators have only decimal unitaries"
    else:
        probe = [acb(int(j == 0)) for j in range(d)]
        for i, u in enumerate(exact):
            for w in exact[:i]:
                if aut_compose(d, u.phi, w.phi) != aut_compose(d, w.phi, u.phi):
                    reason = "generators do not commute"
                    break
                uw, wu = u.apply(w.apply(probe)), w.apply(u.apply(probe))
                j = max(range(d), key=lambda t: float(abs(wu[t]).mid()))
                # c is an n-th root of unity, and |c - 1| >= 2 sin(pi/n) >= 4/n if c != 1
                if not abs(uw[j] / wu[j] - 1).abs_upper() < arb(1) / u.order:
                    reason = "commutator scalar is not 1"
    if reason is None:
        inside, dev = True, arb(0)
        for v in vecs:
            c = [acb(z.real.mid(), z.imag.mid()) for z in v]
            # project the hull centre, not the hull, so the image is a tight enclosure of one exact vector
            p = c
            for u in exact:
                p = u.project(p)
            inside = inside and all(z.real.contains(t.real) and z.imag.contains(t.imag) for z, t in zip(v, p))
            dev = umax([dev] + [s - t for s, t in zip(p, c)])
        rep["max_projection_shift_of_chart_centres"] = arb_upper_str(dev)
        if not inside:
            reason = "the hull does not contain the projected chart"
    rep["exact_symmetry_certified"] = reason is None
    rep["exact_symmetry_reason"] = reason or "Pi b_k lies in the hull of b_k for every k"
    return rep


def eval_vector_from_chart(chart: Dict[str, Any], x: List[arb]) -> List[acb]:
    d = chart["d"]
    m = len(x)
    x_col = arb_mat(m, 1)
    for k in range(m):
        x_col[k, 0] = x[k]
    re_col = chart["B_re"] * x_col
    im_col = chart["B_im"] * x_col
    offset = chart["offset_acb"]
    return [offset[j] + acb(re_col[j, 0], im_col[j, 0]) for j in range(d)]


def eval_F_and_DF(
    d: int,
    chart: Dict[str, Any],
    equations: List[Dict[str, Any]],
    x: List[arb],
    omega_pow: List[acb],
    need_jac: bool = True,
) -> Tuple[List[arb], arb_mat]:
    m = len(x)
    if len(equations) != m:
        raise ValueError(f"System is not square: {len(equations)} equations vs {m} variables")

    v = eval_vector_from_chart(chart, x)
    v_conj = [z.conjugate() for z in v]
    target_ov = arb(1) / (d + 1)

    F_vals: List[arb] = [arb(0)] * m
    C_re = arb_mat(m, d) if need_jac else arb_mat(0, 0)
    C_im = arb_mat(m, d) if need_jac else arb_mat(0, 0)

    needed_s = set()
    for eq in equations:
        if not isinstance(eq, dict):
            raise ValueError("Each equation entry must be a dict")
        if eq["type"] == "gram_g":
            if d % 2 == 0:
                raise ValueError("gram_g equations require odd dimension d")
            needed_s.add(require_int(eq["a"], "gram_g.a") % d)
            needed_s.add(require_int(eq["b"], "gram_g.b") % d)

    g_cache: Dict[int, List[acb]] = {}
    gc_cache: Dict[int, List[acb]] = {}
    for s in needed_s:
        row = [v[(j + s) % d] * v[(j - s) % d] for j in range(d)]
        g_cache[s] = row
        gc_cache[s] = [z.conjugate() for z in row]

    for idx_eq, eq in enumerate(equations):
        etype = eq["type"]
        if etype == "norm":
            F_vals[idx_eq] = sum((z.real * z.real + z.imag * z.imag) for z in v) - arb(1)
            if need_jac:
                for r in range(d):
                    C_re[idx_eq, r] = 2 * v[r].real
                    C_im[idx_eq, r] = 2 * v[r].imag

        elif etype == "wh_overlap":
            p = require_int(eq["p"], "wh_overlap.p") % d
            q = require_int(eq["q"], "wh_overlap.q") % d
            S = acb(0)
            for j in range(d):
                S += v_conj[(j + p) % d] * v[j] * omega_pow[(q * j) % d]
            F_vals[idx_eq] = (S.real * S.real + S.imag * S.imag) - target_ov
            if need_jac:
                Sc = S.conjugate()
                for r in range(d):
                    c = (
                        Sc * v_conj[(r + p) % d] * omega_pow[(q * r) % d]
                        + S * v_conj[(r - p) % d] * omega_pow[(-q * (r - p)) % d]
                    )
                    C_re[idx_eq, r] = 2 * c.real
                    C_im[idx_eq, r] = -2 * c.imag

        elif etype == "gram_g":
            a = require_int(eq["a"], "gram_g.a") % d
            b = require_int(eq["b"], "gram_g.b") % d
            part = eq["part"]
            ga = g_cache[a]
            gcb = gc_cache[b]
            G = acb(0)
            for j in range(d):
                G += ga[j] * gcb[j]
            if a == b:
                G -= arb(2 if a == 0 else 1) / (d + 1)
            F_vals[idx_eq] = G.real if part == "re" else G.imag
            if need_jac:
                gca = gc_cache[a]
                if part == "re":
                    for r in range(d):
                        c = (
                            v[(r - 2 * a) % d] * gcb[(r - a) % d]
                            + v[(r + 2 * a) % d] * gcb[(r + a) % d]
                            + v[(r - 2 * b) % d] * gca[(r - b) % d]
                            + v[(r + 2 * b) % d] * gca[(r + b) % d]
                        )
                        C_re[idx_eq, r] = c.real
                        C_im[idx_eq, r] = -c.imag
                elif part == "im":
                    for r in range(d):
                        c = (
                            v[(r - 2 * a) % d] * gcb[(r - a) % d]
                            + v[(r + 2 * a) % d] * gcb[(r + a) % d]
                            - v[(r - 2 * b) % d] * gca[(r - b) % d]
                            - v[(r + 2 * b) % d] * gca[(r + b) % d]
                        )
                        C_re[idx_eq, r] = c.imag
                        C_im[idx_eq, r] = c.real
                else:
                    raise ValueError(f"Invalid gram_g part: {part}")
        else:
            raise ValueError(f"Unknown equation type: {etype}")

    DF = (C_re * chart["B_re"] + C_im * chart["B_im"]) if need_jac else arb_mat(0, 0)
    return F_vals, DF


def certify_all_wh_overlaps_on_box(d: int, v_box: List[acb]) -> Tuple[Dict[str, Any], arb, arb]:
    norm_err = abs(sum((z.real * z.real + z.imag * z.imag) for z in v_box) - arb(1)).abs_upper()
    target = arb(1) / (d + 1)
    worst = arb(0)
    worst_pq = None
    tested = 0
    for p in range(d):
        arr = [v_box[(j + p) % d].conjugate() * v_box[j] for j in range(d)]
        dft_row = acb.dft(arr)
        for b_idx, val in enumerate(dft_row):
            if p == 0 and b_idx == 0:
                continue
            ov_sq = val.real * val.real + val.imag * val.imag
            err = abs(ov_sq - target).abs_upper()
            if not err.is_finite():
                raise ValueError(f"Non-finite overlap bound at p={p}, b={b_idx}")
            tested += 1
            if err > worst:
                worst = err
                worst_pq = [p, (-b_idx) % d]
    report = {
        "tested_nonidentity": tested,
        "expected_nonidentity": d * d - 1,
        "norm2_err_upper_on_X": arb_upper_str(norm_err),
        "max_wh_sq_err_upper_on_X": arb_upper_str(worst),
        "worst_pq": worst_pq,
        "all_tested": (tested == d * d - 1),
    }
    return report, norm_err, worst


def load_certificate_json(cert_path: str) -> Dict[str, Any]:
    if str(cert_path).endswith(".gz"):
        with gzip.open(cert_path, "rt", encoding="utf-8") as f:
            data = json.load(f, parse_constant=_reject_nonfinite_constant, parse_float=_parse_finite_float)
    elif str(cert_path).endswith(".xz"):
        with lzma.open(cert_path, "rt", encoding="utf-8") as f:
            data = json.load(f, parse_constant=_reject_nonfinite_constant, parse_float=_parse_finite_float)
    else:
        with open(cert_path, "r", encoding="utf-8") as f:
            data = json.load(f, parse_constant=_reject_nonfinite_constant, parse_float=_parse_finite_float)
    if not isinstance(data, dict):
        raise ValueError("Certificate JSON root must be an object")
    return data


def verify_certificate_v3(cert_path: str) -> Dict[str, Any]:
    cert = load_certificate_json(cert_path)
    prec_bits = require_int(cert.get("prec_bits", 800), "prec_bits", min_value=200)
    ctx.prec = prec_bits
    d = require_int(cert["d"], "d", min_value=3)
    m = require_int(cert["m"], "m", min_value=1)
    orbit_report, pq_to_orb, gens = check_orbit_completeness(d, cert["stabilizer_mats"], cert["orbit_reps"])

    # ball-valued chart
    raw = cert["chart"]
    if not isinstance(raw, dict):
        raise ValueError("chart must be an object")
    rads = [parse_arb(raw.get(k, "0")) for k in ("basis_rad", "offset_rad")]
    if any(t < 0 for t in rads):
        raise ValueError("Hull radii must be nonnegative")
    if not isinstance(raw.get("basis"), list) or len(raw["basis"]) != m or any(not isinstance(v, list) or len(v) != d for v in raw["basis"]):
        raise ValueError("Chart basis has wrong shape")
    basis = [[parse_acb(t, rads[0]) for t in v] for v in raw["basis"]]
    if raw.get("offset") is not None:
        if not isinstance(raw["offset"], list) or len(raw["offset"]) != d:
            raise ValueError("Offset has wrong length")
        offset = [parse_acb(t, rads[1]) for t in raw["offset"]]
    else:
        offset = [acb(0)] * d
    chart = {"d": d, "basis_acb": basis, "offset_acb": offset,
             "B_re": arb_mat([[basis[k][j].real for k in range(m)] for j in range(d)]),
             "B_im": arb_mat([[basis[k][j].imag for k in range(m)] for j in range(d)])}

    if not isinstance(cert.get("x0"), list):
        raise ValueError("x0 must be a list")
    x0 = [parse_arb(s) for s in cert["x0"]]
    r = parse_arb(cert["r"])
    equations = cert["equations"]
    if not isinstance(equations, list):
        raise ValueError("equations must be a list")
    if len(x0) != m or not r > 0:
        raise ValueError("Bad x0 or r")
    if not isinstance(cert.get("A"), list) or len(cert["A"]) != m or any(not isinstance(row, list) or len(row) != m for row in cert["A"]):
        raise ValueError("A has wrong shape")
    A = arb_mat([[parse_arb(t) for t in row] for row in cert["A"]])
    X = [t + arb(0, r.abs_upper()) for t in x0]
    v_X = eval_vector_from_chart(chart, X)

    unitary_checks = cert.get("stabilizer_unitary_checks", [])
    if not isinstance(unitary_checks, list):
        raise ValueError("stabilizer_unitary_checks must be a list")
    stab = verify_symmetry(d, chart, gens, unitary_checks, v_X,
                           tolerance(cert, "stabilizer_tol", STAB_TOL_CEILING), tolerance(cert, "box_tol", BOX_TOL_CEILING))

    # Krawczyk, uniformly over all charts in the hull
    om = build_wh_roots(d)
    F, _ = eval_F_and_DF(d, chart, equations, x0, om, need_jac=False)
    AF = A * arb_mat([[t] for t in F])
    Y0 = umax(AF[i, 0] for i in range(m))
    _, DF = eval_F_and_DF(d, chart, equations, X, om, need_jac=True)
    E = A * DF
    inf_norm = lambda T: umax(sum((abs(T[i, j]).abs_upper() for j in range(m)), arb(0)) for i in range(m))
    for i in range(m):
        E[i, i] = E[i, i] - 1
    Z1 = inf_norm(E)
    rhs = (Y0 + Z1 * r).abs_upper()
    kraw_ok = bool(Z1 < 1 and rhs < r.abs_lower())

    wh, norm_err, wh_err = certify_all_wh_overlaps_on_box(d, v_X)
    sic_tol = tolerance(cert, "sic_tol", SIC_TOL_CEILING)
    small = bool(wh["all_tested"] and norm_err < sic_tol and wh_err < sic_tol)

    has_norm = any(e["type"] == "norm" for e in equations)
    in_F = {pq_to_orb[(e["p"] % d, e["q"] % d)] for e in equations if e["type"] == "wh_overlap"} if orbit_report["complete"] else set()
    n_orb = orbit_report["num_orbits"]
    closure = bool(orbit_report["complete"] and stab["exact_symmetry_certified"] and has_norm and len(in_F) >= n_orb - 1)
    root = bool(orbit_report["complete"] and stab["passed"] and kraw_ok)
    enclosure = bool(root and small)
    return {
        "verifier": "verify_krawczyk_hardened_v3", "d": d, "m": m, "prec_bits": prec_bits,
        "orbit_completeness": orbit_report,
        "symmetry": stab,
        "chart_hull": {"basis_rad": raw.get("basis_rad", "0"), "offset_rad": raw.get("offset_rad", "0")},
        "krawczyk": {"A_inf_upper": arb_upper_str(inf_norm(A)), "DF_X_inf_upper": arb_upper_str(inf_norm(DF)),
                     "Y0_upper": arb_upper_str(Y0), "Z1_upper": arb_upper_str(Z1), "r": cert["r"],
                     "contraction_ratio_upper": arb_upper_str(rhs / r), "passed": kraw_ok},
        "all_wh_overlaps_on_X": wh,
        "sic_tol_used": arb_upper_str(sic_tol, 6),
        "overdetermination_audit": {
            "has_norm_eq": has_norm, "distinct_wh_orbits_in_F": len(in_F), "total_wh_orbits": n_orb,
            "algebraic_frame_closure": closure,
            "overdetermined_unproved_orbits": 0 if closure else max(0, n_orb - len(in_F) - int(has_norm))},
        "verdict": {"level1_krawczyk_root": root, "level1_sic_enclosure": enclosure,
                    "level2_unconditional_sic_existence": bool(enclosure and closure)},
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("certificate")
    ap.add_argument("--require", choices=["root", "enclosure", "unconditional"], default="enclosure")
    a = ap.parse_args()
    rep = verify_certificate_v3(a.certificate)
    print(json.dumps(rep, indent=2))
    key = {"root": "level1_krawczyk_root", "enclosure": "level1_sic_enclosure", "unconditional": "level2_unconditional_sic_existence"}
    return 0 if rep["verdict"][key[a.require]] else 1


if __name__ == "__main__":
    sys.exit(main())
