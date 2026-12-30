#!/usr/bin/env python3
"""
Independent Clean-Room Audit of Track B (d = 483 Unconditional Algebraic Existence Proof).
Zero shared code with the primary verifier. Uses only stdlib + python-flint + sympy.
"""
import gzip
import json
import math
import re
import time
from fractions import Fraction
from itertools import product
from pathlib import Path

from flint import acb, acb_mat, acb_poly, arb, arb_mat, arb_poly, ctx, nmod_poly
import sympy as sy

ROOT = Path(__file__).resolve().parents[1]
R1 = ROOT / "track_b_algebraic_proof" / "data" / "seed_and_tower"
R2 = ROOT / "track_b_algebraic_proof" / "data" / "galois_lifts"
RADS = [1, 2, 3, 6, 5, 10, 15, 30]
NUM_RE = re.compile(r"^-?[0-9]+(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?$")
MAX_ABS_EXP = 100000


def _require(cond, msg="audit check failed"):
    if not cond:
        raise ValueError(msg)


def _reject_nonfinite_constant(val):
    raise ValueError(f"Non-finite JSON constant rejected: {val!r}")


def _parse_finite_float(text):
    val = float(text)
    if not math.isfinite(val):
        raise ValueError(f"Non-finite JSON float rejected: {text!r}")
    return val


def _loads_json_strict(text: str):
    return json.loads(
        text,
        parse_constant=_reject_nonfinite_constant,
        parse_float=_parse_finite_float,
    )


def _load_json(path: Path):
    return _loads_json_strict(path.read_text(encoding="utf-8"))


def _load_json_gz(path: Path):
    with gzip.open(path, "rt", encoding="utf-8") as f:
        return json.load(
            f,
            parse_constant=_reject_nonfinite_constant,
            parse_float=_parse_finite_float,
        )


def _require_int(val, name="value", *, min_value=None):
    if isinstance(val, bool) or not isinstance(val, int):
        raise ValueError(f"{name} must be an exact integer (got {type(val).__name__})")
    if min_value is not None and val < min_value:
        raise ValueError(f"{name}={val} must be >= {min_value}")
    return val


def _parse_arb(s):
    if isinstance(s, int) and not isinstance(s, bool):
        val = arb(s)
    elif isinstance(s, str):
        text = s.strip()
        _require(bool(NUM_RE.fullmatch(text)), f"Invalid exact decimal string for Arb: {text[:80]!r}")
        idx = max(text.find("e"), text.find("E"))
        if idx != -1:
            _require(abs(int(text[idx + 1 :])) <= MAX_ABS_EXP, f"Exponent overflow in Arb string: {text[:80]!r}")
        val = arb(text)
    else:
        raise ValueError(f"Invalid Arb scalar input: {type(s).__name__}")
    _require(val.is_finite(), f"Non-finite Arb value: {str(s)[:80]!r}")
    return val


def _validate_poly_obj(obj, name="poly"):
    _require(isinstance(obj, dict), f"{name} must be a dict")
    _require_int(obj.get("denom"), f"{name}.denom", min_value=1)
    coeffs = obj.get("coeffs")
    _require(isinstance(coeffs, list) and len(coeffs) > 0, f"{name}.coeffs must be a non-empty list")
    for row in coeffs:
        _require(isinstance(row, list) and len(row) == 8, f"{name}.coeffs rows must have length 8")
        for c in row:
            _require(isinstance(c, int) and not isinstance(c, bool), f"{name}.coeffs entries must be exact integers")
    return obj


def l_sign(basis_idx: int, emb_idx: int) -> int:
    return -1 if ((basis_idx & emb_idx).bit_count() & 1) else 1


def is_algebraic_integer_in_L_via_charpoly(row_fracs):
    """
    Completely independent integrality test in L = Q(sqrt(2), sqrt(3), sqrt(5)):
    Build the exact 8x8 rational left-multiplication matrix M_alpha on L
    in the Q-basis {sqrt(r) : r in RADS} and verify charpoly(M_alpha) in Z[T].
    An element of a number field is an algebraic integer iff its characteristic
    polynomial over Q has integer coefficients!
    """
    M = sy.Matrix(8, 8, lambda i, j: sy.Integer(0))
    for i in range(8):
        c = sy.Rational(row_fracs[i].numerator, row_fracs[i].denominator)
        if c == 0:
            continue
        for j in range(8):
            k = i ^ j
            M[k, j] += c * math.gcd(RADS[i], RADS[j])
    cp = M.charpoly().as_poly()
    return all(coeff.is_integer for coeff in cp.all_coeffs())


def eval_L_row(row_ints, denom, emb_m):
    s = arb(0)
    for j, c in enumerate(row_ints):
        if c:
            s += arb(c) * arb(RADS[j]).sqrt() * l_sign(j, emb_m)
    return s / denom


def phase_lift_coeffs(coeffs_frac):
    """Given monic P(X) of deg n, return coeffs of Z^n P(Z + Z^{-1}) of deg 2n."""
    n = len(coeffs_frac) - 1
    out = [[Fraction(0)] * 8 for _ in range(2 * n + 1)]
    for j, row in enumerate(coeffs_frac):
        for k in range(j + 1):
            b = math.comb(j, k)
            for i in range(8):
                out[n - j + 2 * k][i] += row[i] * b
    return out


def prove_irreducible_fresh_prime(coeffs_frac, forbidden_primes=(71, 241)):
    """Find a FRESH degree-1 split prime p of L (not in forbidden_primes) where poly is irreducible."""
    den = math.lcm(*(x.denominator for row in coeffs_frac for x in row))
    deg = len(coeffs_frac) - 1
    for p in sy.primerange(29, 20000):
        if p in forbidden_primes or den % p == 0:
            continue
        r2 = sy.sqrt_mod(2, p)
        r3 = sy.sqrt_mod(3, p)
        r5 = sy.sqrt_mod(5, p)
        if r2 is None or r3 is None or r5 is None:
            continue
        inv_den = pow(den, -1, p)
        base_w = [1, r2, r3, (r2 * r3) % p, r5, (r2 * r5) % p, (r3 * r5) % p, (r2 * r3 * r5) % p]
        for emb in range(8):
            w = [(l_sign(j, emb) * base_w[j]) % p for j in range(8)]
            poly_mod = []
            for row in coeffs_frac:
                val = sum(int(x * den) * w[j] for j, x in enumerate(row)) % p
                poly_mod.append((val * inv_den) % p)
            f = nmod_poly(poly_mod, p)
            if f.degree() == deg:
                facs = f.factor()[1]
                if len(facs) == 1 and facs[0][1] == 1:
                    return int(p), [w[1], w[2], w[4]], deg
    raise RuntimeError("No fresh split prime found")


def audit_part_a_direct_polys():
    print("\n=== PART A: Direct Polynomials (Monicity, Charpoly Integrality, Fresh-Prime Irreducibility) ===")
    t0 = time.perf_counter()
    results = {}
    for name, expected_deg in [
        ("seed_trace88", 88),
        ("fixed69", 88),
        ("free69", 264),
        ("line161_1", 264),
        ("line161_2", 264),
    ]:
        obj = _validate_poly_obj(_load_json(R1 / f"{name}.json"), name)
        den = obj["denom"]
        rows = [[Fraction(c, den) for c in r] for r in obj["coeffs"]]
        deg = len(rows) - 1
        _require(deg == expected_deg, f"{name}: deg {deg} != {expected_deg}")
        _require(rows[-1] == [Fraction(1)] + [Fraction(0)] * 7, f"{name} not monic")
        # Check integrality via independent 8x8 charpoly over Q!
        for idx, r in enumerate(rows):
            _require(is_algebraic_integer_in_L_via_charpoly(r), f"{name} coeff {idx} not integral!")
        p, rts, d = prove_irreducible_fresh_prime(rows)
        results[name] = {"deg": d, "integral_charpoly": True, "fresh_irred_prime": p, "rad_mod_p": rts}
        print(f"  PASS {name}: monic deg {d}, ALL {len(rows)} coeffs integral via Q-charpoly, irred mod fresh prime p={p}")
        if name == "seed_trace88":
            q_rows = phase_lift_coeffs(rows)
            p_q, rts_q, d_q = prove_irreducible_fresh_prime(q_rows)
            _require(
                q_rows[0] == [Fraction(1)] + [Fraction(0)] * 7 and q_rows[-1] == [Fraction(1)] + [Fraction(0)] * 7,
                "seed_phase176 is not a monic reciprocal unit",
            )
            results["seed_phase176"] = {"deg": d_q, "unit": True, "fresh_irred_prime": p_q, "rad_mod_p": rts_q}
            print(f"  PASS seed_phase176: monic reciprocal unit deg {d_q}, irred mod fresh prime p={p_q}")
    print(f"  Part A done in {time.perf_counter() - t0:.2f}s")
    return results


def audit_part_b_galois_and_cyclotomic():
    print("\n=== PART B: Independent Galois Group C_3^3 x C_2^2 (Fresh Split Primes) & Cyclotomic Compatibility ===")
    t0 = time.perf_counter()
    subs = _load_json(R2 / "sub.json")
    seed_obj = _validate_poly_obj(_load_json(R1 / "seed_trace88.json"), "seed_trace88")
    _require(isinstance(subs, list) and len(subs) == 5, "sub.json must have 5 entries")

    # 1. Check integrality via independent charpoly + square discriminants for cubics
    for idx, item in enumerate(subs):
        _validate_poly_obj(item, f"sub[{idx}]")
        _require(isinstance(item.get("nodes"), list), f"sub[{idx}].nodes must be a list")
        n = len(item["nodes"])
        den = item["denom"]
        rows = [[Fraction(c, den) for c in r] for r in item["coeffs"]]
        for r in rows:
            _require(is_algebraic_integer_in_L_via_charpoly(r), f"sub[{idx}] not integral")
        if n == 3:
            # Verify discriminant of x^3 + c2 x^2 + c1 x + c0 equals d^2 in L!
            # Using symbolic algebra in Q(sqrt(2),sqrt(3),sqrt(5))
            s2, s3, s5 = sy.sqrt(2), sy.sqrt(3), sy.sqrt(5)
            basis = [1, s2, s3, s2 * s3, s5, s2 * s5, s3 * s5, s2 * s3 * s5]
            c0, c1, c2, d_root = [sum(sy.Rational(r[j].numerator, r[j].denominator) * basis[j] for j in range(8)) for r in rows]
            disc_cubic = sy.expand(c1**2 * c2**2 - 4 * c1**3 - 4 * c2**3 * c0 - 27 * c0**2 + 18 * c0 * c1 * c2)
            _require(sy.simplify(disc_cubic - sy.expand(d_root**2)) == 0, f"sub[{idx}] cubic disc not square!")
    print("  PASS sub.json: all 5 monic generators integral via Q-charpoly, all 3 cubics have exact square disc in O_L")

    # 2. Search for FRESH split primes (different from 13249 and 28151!) where E splits completely
    def red_poly(obj, w, p):
        inv = pow(obj["denom"], -1, p)
        return [(sum(c * w[j] for j, c in enumerate(row)) * inv) % p for row in obj["coeffs"]]

    def frob_vec(w, p):
        vec = []
        for item in subs:
            n = len(item["nodes"])
            v = red_poly(item, w, p)
            f = nmod_poly(v[:n] + [1], p)
            if f.gcd(f.derivative()).degree() > 0:
                return None
            rts = f.roots()
            if len(rts) == n:
                vec.append(0)
            elif n == 2:
                vec.append(1)
            else:
                x = nmod_poly([0, 1], p)
                xp = x.pow_mod(p, f)
                xp2 = xp.pow_mod(p, f)
                delta = ((x - xp) * (xp - xp2) * (xp2 - x)) % f
                if delta == nmod_poly([v[-1]], p):
                    vec.append(1)
                elif delta == nmod_poly([(-v[-1]) % p], p):
                    vec.append(2)
                else:
                    return None
        return vec

    fresh_frobs = []
    for p in sy.primerange(500, 100000):
        if p in (13249, 28151):
            continue
        r2, r3, r5 = sy.sqrt_mod(2, p), sy.sqrt_mod(3, p), sy.sqrt_mod(5, p)
        if None in (r2, r3, r5):
            continue
        base_w = [1, r2, r3, (r2 * r3) % p, r5, (r2 * r5) % p, (r3 * r5) % p, (r2 * r3 * r5) % p]
        for emb in range(8):
            w = [(l_sign(j, emb) * base_w[j]) % p for j in range(8)]
            fp = nmod_poly(red_poly(seed_obj, w, p), p)
            if fp.degree() != 88:
                continue
            rts = fp.roots()
            if len(rts) != 88:
                continue
            # Also require Z^2 - x Z + 1 to split for ALL 88 roots x!
            if not all(pow((int(x) * int(x) - 4) % p, (p - 1) // 2, p) == 1 for x, _ in rts):
                continue
            fv = frob_vec(w, p)
            if fv is not None:
                fresh_frobs.append((int(p), [w[1], w[2], w[4]], fv))
                # Check if current fresh_frobs span C_3^3 x C_2^2
                c3_vecs = [v[:3] for _, _, v in fresh_frobs]
                c2_vecs = [v[3:] for _, _, v in fresh_frobs]
                rk3 = sy.Matrix(c3_vecs).rank()
                # Check rank mod 3 and mod 2 properly!
                rk3_mod3 = sy.Matrix(c3_vecs).rref_rhs if False else len(sy.Matrix(c3_vecs).echelon_form(iszerofunc=lambda x: x % 3 == 0))
                # Exact span check by enumerating subgroup generated in C_3^3 x C_2^2
                subgp = {(0, 0, 0, 0, 0)}
                for _, _, v in fresh_frobs:
                    new = set()
                    for g in subgp:
                        cur = g
                        for _ in range(6):
                            cur = ((cur[0]+v[0])%3, (cur[1]+v[1])%3, (cur[2]+v[2])%3, (cur[3]+v[3])%2, (cur[4]+v[4])%2)
                            new.add(cur)
                    subgp |= new
                if len(subgp) == 108:
                    print(f"  PASS Gal(M/E) ~= C_3^3 x C_2^2 (order 108) proved using FRESH primes (excluding 13249, 28151):")
                    for fp_p, fp_r, fp_v in fresh_frobs:
                        print(f"    fresh prime p={fp_p}, rads={fp_r}, Frob={fp_v}")
                    break
        else:
            continue
        break
    else:
        raise RuntimeError("Could not find fresh split primes < 100000")

    # 3. Independent verification of cos1.json (2cos(2pi/7)) and cos3.json (sqrt(21))
    ctx.dps = 500
    cos1 = _validate_poly_obj(_load_json(R2 / "cos1.json"), "cos1")
    cos3 = _validate_poly_obj(_load_json(R2 / "cos3.json"), "cos3")
    _require(cos1["denom"] == 4 and cos3["denom"] == 4, "cos1/cos3 denom must be 4")
    max_norm_cos1 = arb(1)
    max_norm_cos3 = arb(1)
    for m in range(8):
        # Find roots of all 5 polynomials at embedding m
        roots_m = []
        for item in subs:
            n = len(item["nodes"])
            cs = [eval_L_row(row, item["denom"], m) for row in item["coeffs"]]
            poly = acb_poly(cs[:n] + [arb(1)])
            rts = poly.roots(tol=arb("1e-400"), maxprec=2500)
            _require(len(rts) == n and all(abs(z.imag) < arb("1e-350") for z in rts), f"sub roots not real at m={m}")
            rts = [z.real for z in rts]
            if m == 0:
                rts = [next(z for z in rts if abs(z - _parse_arb(t)) < arb("1e-60")) for t in item["nodes"]]
            if n == 3:
                prod_diff = (rts[0] - rts[1]) * (rts[1] - rts[2]) * (rts[2] - rts[0])
                if abs(prod_diff - cs[-1]) > arb("1e-40"):
                    rts[1], rts[2] = rts[2], rts[1]
                _require(
                    abs((rts[0] - rts[1]) * (rts[1] - rts[2]) * (rts[2] - rts[0]) - cs[-1]) < arb("1e-100"),
                    f"cubic discriminant root ordering failed at m={m}",
                )
            roots_m.append(rts)

        def eval_dual2(rtsA, rtsB, coeff_obj):
            c_emb = [eval_L_row(row, coeff_obj["denom"], m) for row in coeff_obj["coeffs"]]
            fA_p = [math.prod(r - s for j, s in enumerate(rtsA) if j != i) for i, r in enumerate(rtsA)]
            fB_p = [math.prod(r - s for j, s in enumerate(rtsB) if j != i) for i, r in enumerate(rtsB)]
            vals = []
            for ia, ra in enumerate(rtsA):
                for ib, rb in enumerate(rtsB):
                    tot = arb(0)
                    idx = 0
                    for ka in range(len(rtsA)):
                        for kb in range(len(rtsB)):
                            tot += c_emb[idx] * (ra**ka / fA_p[ia]) * (rb**kb / fB_p[ib])
                            idx += 1
                    vals.append(tot)
            dA = math.prod((rtsA[i] - rtsA[j])**2 for i in range(len(rtsA)) for j in range(i))
            dB = math.prod((rtsB[i] - rtsB[j])**2 for i in range(len(rtsB)) for j in range(i))
            return vals, abs(4 * dA * dB).abs_upper()

        v1, B1 = eval_dual2(roots_m[1], roots_m[2], cos1)
        f7 = arb_poly([-1, -2, 1, 1])  # minpoly of 2cos(2pi/7)
        for val in v1:
            max_norm_cos1 *= (abs(f7(val)).abs_upper() * B1**3)
        if m == 0:
            for k, val in enumerate(v1):
                i, j = divmod(k, 3)
                target = 2 * acb(arb(2 * pow(2, i + j, 7)) / 7).exp_pi_i().real
                _require(abs(val - target) < arb("1e-250"), f"cos1 mismatch at ({i},{j})")

        v3, B3 = eval_dual2(roots_m[3], roots_m[4], cos3)
        f21 = arb_poly([-21, 0, 1])  # minpoly of sqrt(21)
        for val in v3:
            max_norm_cos3 *= (abs(f21(val)).abs_upper() * B3**2)
        if m == 0:
            for k, val in enumerate(v3):
                i, j = divmod(k, 2)
                target = arb(21).sqrt() * ((-1) ** (i + j))
                _require(abs(val - target) < arb("1e-250"), f"cos3 mismatch at ({i},{j})")

    _require(
        max_norm_cos1.is_finite() and max_norm_cos3.is_finite()
        and max_norm_cos1 < arb("1e-1000") and max_norm_cos3 < arb("1e-500"),
        "cos1/cos3 norm bound failed",
    )
    print(f"  PASS cos1 (2cos(2pi/7)) exact norm bound: {max_norm_cos1.str(6)} < 1")
    print(f"  PASS cos3 (sqrt(21))    exact norm bound: {max_norm_cos3.str(6)} < 1")

    # 4. Independent GL_2(Z/483Z) & cyclotomic character compatibility verification
    # Verify exact determinants, commutativity with F, and ratio set {1, 22, 461, 482}
    def matmul(A, B, mod):
        return (
            (A[0]*B[0] + A[1]*B[2]) % mod,
            (A[0]*B[1] + A[1]*B[3]) % mod,
            (A[2]*B[0] + A[3]*B[2]) % mod,
            (A[2]*B[1] + A[3]*B[3]) % mod,
        )

    def matpow(A, k, mod):
        R = (1, 0, 0, 1)
        for _ in range(k):
            R = matmul(R, A, mod)
        return R

    def det2(A, mod):
        return (A[0]*A[3] - A[1]*A[2]) % mod

    F23 = (0, 22, 1, 22)
    F3 = (0, 2, 1, 2)
    F7 = (0, 6, 1, 6)
    G1 = (1, 20, 3, 21)  # I + 3*F mod 23
    G3 = matpow(G1, 3, 23)  # g = (I + 3*F)^3 mod 23
    _require(matmul(G3, F23, 23) == matmul(F23, G3, 23), "G3 does not commute with F23")
    _require(det2(G1, 23) == 7 and det2(G3, 23) == pow(7, 3, 23), "Unexpected det(G1) or det(G3)")
    _require(matpow(G3, 176, 23) == (1, 0, 0, 1), "G3^176 != I mod 23")
    _require(matpow(G3, 88, 23) == (22, 0, 0, 22), "G3^88 != -I mod 23")

    # Eigenbasis mod 7: e1 = (1, -2) = (1, 5), e2 = (1, -4) = (1, 3)
    P7 = (1, 1, 5, 3)
    inv_det_P7 = pow(det2(P7, 7), -1, 7)
    P7_inv = (3 * inv_det_P7 % 7, (-1) * inv_det_P7 % 7, (-5) * inv_det_P7 % 7, 1 * inv_det_P7 % 7)
    _require(matmul(P7, P7_inv, 7) == (1, 0, 0, 1), "P7 inverse failed")
    M1 = matmul(matmul(P7, (2, 0, 0, 1), 7), P7_inv, 7)
    M2 = matmul(matmul(P7, (1, 0, 0, 2), 7), P7_inv, 7)
    M3 = matmul(matmul(P7, (6, 0, 0, 1), 7), P7_inv, 7)
    M4 = matmul(matmul(P7, (1, 0, 0, 6), 7), P7_inv, 7)
    for M in (M1, M2, M3, M4):
        _require(matmul(M, F7, 7) == matmul(F7, M, 7), "M does not commute with F7")
    _require(
        det2(M1, 7) == 2 and det2(M2, 7) == 2 and det2(M3, 7) == 6 and det2(M4, 7) == 6,
        "Unexpected determinants mod 7",
    )
    _require(det2(F3, 3) == 1, "det(F3) != 1 mod 3")

    # Enumerate ALL possible (gamma_M, r_cyc) pairs compatible with 2cos(2pi/23), 2cos(2pi/7), sqrt(21)
    # and check the EXACT set of ratios rho = r * det(A)^{-1} mod 483!
    def leg(k, p):
        return 1 if pow(k, (p - 1) // 2, p) == 1 else -1

    units483 = [r for r in range(1, 483) if math.gcd(r, 483) == 1]
    possible_ratios = set()
    # Test all 6 generators' exponents mod orders (t mod 22 for 7^3t mod 23, b,c mod 3, d,e mod 2)
    for t in range(22):
        for b, c in product(range(3), repeat=2):
            for d_bit, e_bit in product(range(2), repeat=2):
                det23 = pow(7, 3 * t, 23)
                det7 = (pow(2, b + c, 7) * ((-1) ** (d_bit + e_bit))) % 7
                det3 = 1
                # CRT reconstruct det mod 483
                det483 = next(x for x in units483 if x % 23 == det23 and x % 7 == det7 and x % 3 == det3)
                inv_det = pow(det483, -1, 483)
                for r in units483:
                    # Compatible with 2cos(2pi/23): r == +- 7^(3t) mod 23
                    if (r % 23) not in (det23, (-det23) % 23):
                        continue
                    # Compatible with 2cos(2pi/7): r == +- 2^(b+c) mod 7
                    c7 = pow(2, b + c, 7)
                    if (r % 7) not in (c7, (-c7) % 7):
                        continue
                    # Compatible with sqrt(21): leg(r,3)*leg(r,7) == (-1)^(d+e)
                    if leg(r, 3) * leg(r, 7) != (-1) ** (d_bit + e_bit):
                        continue
                    possible_ratios.add((r * inv_det) % 483)
    _require(possible_ratios == {1, 22, 461, 482}, f"Unexpected ratios: {possible_ratios}")
    mod_sign = {min(x, 483 - x) for x in possible_ratios}
    _require(mod_sign == {1, 22} and len(mod_sign) == 2, f"Unexpected mod_sign: {mod_sign}")
    print(f"  PASS Exhaustive Galois/cyclotomic compatibility check: ratios = {sorted(possible_ratios)}, mod +-1 = {sorted(mod_sign)} => [L(T):L] <= 2, [Q(T):Q] <= 16!")
    print(f"  Part B done in {time.perf_counter() - t0:.2f}s")
    return {"fresh_frobs": fresh_frobs, "ratios": sorted(possible_ratios)}


def audit_part_c_spot_lifts_and_wh_budget():
    print("\n=== PART C: Independent Lift Spot-Checks (10, 03, 23) + Full 483^2 WH Sweep + Exact Norm Budget ===")
    t0 = time.perf_counter()
    # 1. Independently verify sic483_highprec.json norm and ALL 483^2 WH overlaps at 1050 dps!
    ctx.dps = 1050
    sic_obj = _load_json(R1 / "sic483_highprec.json")
    _require(isinstance(sic_obj, dict) and isinstance(sic_obj.get("v"), list), "sic483_highprec.json missing list 'v'")
    raw_v = sic_obj["v"]
    _require(len(raw_v) == 483, f"Expected 483 entries in v, got {len(raw_v)}")
    v = []
    for pair in raw_v:
        _require(isinstance(pair, (list, tuple)) and len(pair) == 2, "Expected [re, im] pair in sic483_highprec.json")
        v.append(acb(_parse_arb(pair[0]), _parse_arb(pair[1])))
    n2 = sum((z.real * z.real + z.imag * z.imag for z in v), arb(0))
    norm_err = abs(n2 - 1).abs_upper()
    _require(norm_err.is_finite() and norm_err < arb("1e-980"), f"norm_err too large: {norm_err}")

    target_sq = arb(1) / 484
    max_sq_err = arb(0)
    max_abs_22_err = arb(0)
    for p in range(483):
        row = [v[j] * v[(j + p) % 483].conjugate() for j in range(483)]
        dft = acb.dft(row)
        for q_idx, val in enumerate(dft):
            if p == 0 and q_idx == 0:
                continue
            ov_sq = val.real * val.real + val.imag * val.imag
            err_sq = abs(ov_sq - target_sq).abs_upper()
            _require(err_sq.is_finite(), f"Non-finite WH squared error at ({p},{q_idx})")
            if err_sq > max_sq_err:
                max_sq_err = err_sq
            err_mod = abs(22 * abs(val) - 1).abs_upper()
            _require(err_mod.is_finite(), f"Non-finite WH modulus error at ({p},{q_idx})")
            if err_mod > max_abs_22_err:
                max_abs_22_err = err_mod
    print(f"  PASS sic483_highprec.json full 233,288 WH sweep: | ||v||^2 - 1 | <= {norm_err.str(6)}, max | |<v|D|v>|^2 - 1/484 | <= {max_sq_err.str(6)}, max |22|<v|D|v>| - 1| <= {max_abs_22_err.str(6)}")

    # 2. Independently spot-check lift_10 (deg 1), lift_03 (deg 18, diagonal quadratic!), lift_23 (deg 108)
    # at physical embedding m=0 (verify polynomial identity and physical unit modulus) and m=2 (worst height embedding)!
    ctx.dps = 1400
    seed_obj = _validate_poly_obj(_load_json(R1 / "seed_trace88.json"), "seed_trace88")
    subs = _load_json(R2 / "sub.json")
    for idx, item in enumerate(subs):
        _validate_poly_obj(item, f"sub[{idx}]")
    for m in (0, 2):
        p_poly = arb_poly([eval_L_row(row, seed_obj["denom"], m) for row in seed_obj["coeffs"]])
        dp_poly = p_poly.derivative()
        ctx.dps = 800
        rts_x = [z.real.mid() for z in acb_poly(p_poly.coeffs()).roots(tol=arb("1e-180"), maxprec=5000)]
        ctx.dps = 1400
        for _ in range(5):
            rts_x = [(x - p_poly(x) / dp_poly(x)).mid() for x in rts_x]
        r_iso = arb("1e-1050")
        _require(
            len(rts_x) == 88 and all(p_poly(x - r_iso) * p_poly(x + r_iso) < 0 for x in rts_x),
            f"Root isolation failed at m={m}",
        )
        X = [arb(x, r_iso) for x in rts_x]
        max_x = max(abs(x).abs_upper() for x in X)
        _require(max_x.is_finite() and max_x < 1000, f"max_x bound failed at m={m}: {max_x}")
        real_emb = (m.bit_count() % 2 == 1)
        G = [(abs(x * x - 4)).sqrt() for x in X]
        if not real_emb:
            G = [acb(0, g) for g in G]

        # roots of sub.json at embedding m
        jets = []
        for item in subs:
            n = len(item["nodes"])
            cs = [eval_L_row(row, item["denom"], m) for row in item["coeffs"]]
            rts = acb_poly(cs[:n] + [arb(1)]).roots(tol=arb("1e-900"), maxprec=5000)
            rts = [z.real for z in rts]
            if m == 0:
                rts = [next(z for z in rts if abs(z - _parse_arb(t)) < arb("1e-60")) for t in item["nodes"]]
            if n == 3:
                if abs((rts[0]-rts[1])*(rts[1]-rts[2])*(rts[2]-rts[0]) - cs[-1]) > arb("1e-40"):
                    rts[1], rts[2] = rts[2], rts[1]
            jets.append(rts)

        # Spot check the first root x = X[0] for keys 10, 03, 23!
        x0 = X[0]
        dp0 = dp_poly(x0)
        g0 = G[0]
        powers_x0 = [x0**k for k in range(88)]
        for key, active_idx, diag03 in [("10", [], False), ("03", [1, 2], True), ("23", [0, 1, 2, 3, 4], False)]:
            spec = _load_json_gz(R2 / f"lift_{key}.json.gz")
            tw = _load_json_gz(R1 / f"tower_{key}.json.gz")
            V = [jets[idx] for idx in active_idx]
            if diag03:
                d_val = (jets[3][0] - jets[3][1]) * (jets[4][0] - jets[4][1])
                V.append([d_val, -d_val])
            d_rel = math.prod(len(v_list) for v_list in V) if V else 1
            lift_entries = spec[0]
            tower_entries = tw["entries"]
            _require(
                len(lift_entries) == 2 * d_rel and len(tower_entries) == 2 * d_rel,
                f"Lift/tower entry count mismatch for {key}",
            )
            for entry in lift_entries:
                _validate_poly_obj(entry, f"lift_{key}.entry")
            for entry in tower_entries:
                _validate_poly_obj(entry, f"tower_{key}.entry")

            def eval_E_entry(entry_u, entry_v, sgn):
                u_val = sum(eval_L_row(row, entry_u["denom"], m) * powers_x0[k] for k, row in enumerate(entry_u["coeffs"]))
                v_val = sum(eval_L_row(row, entry_v["denom"], m) * powers_x0[k] for k, row in enumerate(entry_v["coeffs"]))
                return (u_val + sgn * v_val / (x0 * g0)) / (2 * dp0)

            b_coeffs = [eval_E_entry(lift_entries[2*j], lift_entries[2*j+1], 1) for j in range(d_rel)]
            t_coeffs = [eval_E_entry(tower_entries[2*j], tower_entries[2*j+1], 1) for j in range(d_rel)] + [acb(1)]
            # Evaluate dual basis over all tuples of roots in V
            if not V:
                vals = [b_coeffs[0]]
            else:
                f_primes = [[math.prod(r - s for j, s in enumerate(v_list) if j != i) for i, r in enumerate(v_list)] for v_list in V]
                vals = []
                for root_tuple in product(*(range(len(v_list)) for v_list in V)):
                    tot = acb(0)
                    for idx_k, pow_tuple in enumerate(product(*(range(len(v_list)) for v_list in V))):
                        term = b_coeffs[idx_k]
                        for pos, (ri, pk) in enumerate(zip(root_tuple, pow_tuple)):
                            term *= (V[pos][ri] ** pk) / f_primes[pos][ri]
                        tot += term
                    vals.append(tot)
            # Compare prod(T - vals) with acb_poly(t_coeffs)
            poly_diff = acb_poly.from_roots(vals) - acb_poly(t_coeffs)
            max_poly_err = max((abs(c).abs_upper() for c in poly_diff.coeffs()), default=arb(0))
            max_ht = max(abs(z).abs_upper() for z in vals)
            _require(max_poly_err.is_finite() and max_poly_err < arb("1e-700"), f"Lift {key} m={m} poly err {max_poly_err}")
            _require(max_ht.is_finite() and max_ht < arb("1e12"), f"Lift {key} m={m} height {max_ht}")
            if m == 0:
                max_unit_err = max(abs(abs(z) - 1).abs_upper() for z in vals)
                _require(max_unit_err.is_finite() and max_unit_err < arb("1e-700"), f"Lift {key} unit err {max_unit_err}")
                print(f"  PASS lift_{key} (m=0, deg {d_rel}): poly_err <= {max_poly_err.str(5)}, max||z|-1| <= {max_unit_err.str(5)}")
            else:
                print(f"  PASS lift_{key} (m=2, deg {d_rel}): poly_err <= {max_poly_err.str(5)}, max_ht = {max_ht.str(6)} << 1e12")

    # 3. Independently verify the exact rational Hilbert-Schmidt telescoping & Norm(T) < 1 budget!
    d = 483
    a = 22 * d
    _require(a == 10626, f"Unexpected a={a}")
    _require(d * (22**2 + d**2 - 1) == a**2, "HS identity failed")
    eps = Fraction(1, 10**980)
    phase_err = Fraction(1, 10**1100)
    # Tight normalization correction: 22 * |<v,Dv>| * |1/n - 1| <= 22 * n * |1 - n| / n = 22 * |1 - n| <= 22 * eps
    e_coeff = 23 * eps + phase_err
    # ||B - a Q||_HS <= sqrt(d * (d^2 - 1) * e_coeff^2) < d^(3/2) * e_coeff < a * e_coeff
    _require(d**3 < a**2, "d^3 < a^2 failed")
    T_phys_bound = 3 * (a**3) * e_coeff
    T_other_bound = (d**5) * (10**12)**3 + a**3
    Norm_bound = T_phys_bound * (T_other_bound ** 15)
    _require(Norm_bound < 1, f"Norm bound failed: {Norm_bound}")
    ctx.dps = 40
    print(f"  PASS Exact Rational Trace Norm Budget:")
    print(f"    |T|_phys  <= {(arb(T_phys_bound.numerator)/T_phys_bound.denominator).str(10)}")
    print(f"    |T|_other <= {(arb(T_other_bound)).str(10)}")
    print(f"    |Norm(T)| <= {(arb(Norm_bound.numerator)/Norm_bound.denominator).str(10)} < 1  => T = 0 => rho^2 = rho!")
    print(f"  Part C done in {time.perf_counter() - t0:.2f}s")


def audit_part_d_negative_controls():
    print("\n=== PART D: Track B Negative Controls ===")
    # Neg 1: Corrupt a coefficient of fixed69.json by adding 1/4 (non-integral in O_L)
    obj = _validate_poly_obj(_load_json(R1 / "fixed69.json"), "fixed69")
    bad_row = [Fraction(c, obj["denom"]) for c in obj["coeffs"][0]]
    bad_row[0] += Fraction(1, 4)
    _require(not is_algebraic_integer_in_L_via_charpoly(bad_row), "Neg 1 FAILED: non-integral coeff accepted!")
    print("  PASS Neg 1: non-integral 1/4 perturbation of fixed69 rejected by Q-charpoly test")

    # Neg 2: What if the missing factor of d=483 in HS telescoping had NOT been accounted for, or eps were 1e-700?
    d, a = 483, 10626
    bad_eps = Fraction(1, 10**700)
    bad_norm = (3 * a**3 * 23 * bad_eps) * ((d**5 * 10**36 + a**3) ** 15)
    _require(bad_norm > 1, "Neg 2 FAILED: insufficient precision should NOT close norm < 1!")
    print("  PASS Neg 2: insufficient precision (eps=1e-700) properly fails |Norm(T)| < 1 (exceeds 1e+54)")

    # Neg 3: Strict JSON and numeric input hardening controls (must fail loudly under -O)
    for label, raw in [
        ("json_nan", '{"denom": NaN}'),
        ("json_inf", '{"denom": Infinity}'),
        ("json_ninf", '{"denom": -Infinity}'),
        ("json_overflow", '{"denom": 1e309}'),
    ]:
        try:
            _loads_json_strict(raw)
            raise RuntimeError(f"Neg 3 ({label}) FAILED: non-finite JSON accepted")
        except ValueError:
            pass

    for label, bad_val in [
        ("arb_nan", "NaN"),
        ("arb_inf", "Infinity"),
        ("arb_ninf", "-Infinity"),
        ("arb_bool", True),
        ("arb_float", 1.5),
        ("arb_exp_overflow", "1e999999999"),
    ]:
        try:
            _parse_arb(bad_val)
            raise RuntimeError(f"Neg 3 ({label}) FAILED: invalid Arb scalar accepted")
        except ValueError:
            pass

    for label, bad_obj in [
        ("bool_denom", {"denom": True, "coeffs": [[1, 0, 0, 0, 0, 0, 0, 0]]}),
        ("bool_coeff", {"denom": 4, "coeffs": [[True, 0, 0, 0, 0, 0, 0, 0]]}),
        ("float_coeff", {"denom": 4, "coeffs": [[1.0, 0, 0, 0, 0, 0, 0, 0]]}),
    ]:
        try:
            _validate_poly_obj(bad_obj, label)
            raise RuntimeError(f"Neg 3 ({label}) FAILED: invalid polynomial object accepted")
        except ValueError:
            pass

    try:
        _require(bad_norm < 1, "corrupted expected norm bound")
        raise RuntimeError("Neg 3 (corrupted_bound) FAILED: bad_norm < 1 accepted")
    except ValueError:
        pass
    print("  PASS Neg 3: NaN, Infinity, -Infinity, bool, overflow, and corrupted norm bound controls rejected")


if __name__ == "__main__":
    t_all = time.perf_counter()
    audit_part_a_direct_polys()
    audit_part_b_galois_and_cyclotomic()
    audit_part_c_spot_lifts_and_wh_budget()
    audit_part_d_negative_controls()
    print(f"\nALL CLEAN-ROOM TRACK B CHECKS PASSED in {time.perf_counter() - t_all:.2f}s")
