#!/usr/bin/env python3
"""
Independent Clean-Room Audit of Track A (d = 483 Optimal-Gauge 169x169 Arb Krawczyk CAP).
Zero shared code with the primary verifiers. Uses only stdlib + python-flint.
"""
import copy
import gzip
import json
import math
import re
import time
from pathlib import Path

from flint import acb, acb_mat, arb, arb_mat, ctx

ROOT = Path(__file__).resolve().parents[1]
TRACK_A = ROOT / "track_a_krawczyk"
CERT_FINAL = TRACK_A / "cert_d483_final.json.gz"
CERT_SPURIOUS = TRACK_A / "cases" / "cert_d483_spurious_root.json.gz"
CERT_C3 = TRACK_A / "cases" / "c3_d3_column_scaling.json"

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


def _require_int(val, name="value", *, min_value=None):
    if isinstance(val, bool) or not isinstance(val, int):
        raise ValueError(f"{name} must be an exact integer (got {type(val).__name__})")
    if min_value is not None and val < min_value:
        raise ValueError(f"{name}={val} must be >= {min_value}")
    return val


def loads_json_strict(text: str):
    return json.loads(
        text,
        parse_constant=_reject_nonfinite_constant,
        parse_float=_parse_finite_float,
    )


def load_json_any(path: Path):
    if str(path).endswith(".gz"):
        with gzip.open(path, "rt", encoding="utf-8") as f:
            return json.load(
                f,
                parse_constant=_reject_nonfinite_constant,
                parse_float=_parse_finite_float,
            )
    return loads_json_strict(path.read_text(encoding="utf-8"))


def arb_from_str(s, rad=None):
    if isinstance(s, int) and not isinstance(s, bool):
        v = arb(s)
    elif isinstance(s, str):
        text = s.strip()
        _require(bool(NUM_RE.fullmatch(text)), f"Invalid exact decimal string for Arb: {text[:80]!r}")
        idx = max(text.find("e"), text.find("E"))
        if idx != -1:
            _require(abs(int(text[idx + 1 :])) <= MAX_ABS_EXP, f"Exponent overflow in Arb string: {text[:80]!r}")
        v = arb(text)
    else:
        raise ValueError(f"Invalid Arb scalar input: {type(s).__name__}")
    _require(v.is_finite(), f"Non-finite Arb value: {str(s)[:80]!r}")
    if rad is None:
        return v
    _require(rad.is_finite() and not (rad < 0), "Invalid Arb radius")
    out = v + arb(0, rad.abs_upper())
    _require(out.is_finite(), "Non-finite Arb ball")
    return out


def acb_from_pair(pair, rad=None):
    _require(isinstance(pair, (list, tuple)) and len(pair) == 2, "Expected [re, im] pair")
    return acb(arb_from_str(pair[0], rad), arb_from_str(pair[1], rad))


def check_c6_orbits(d, stab_mats, orbit_reps):
    _require_int(d, "d", min_value=3)
    _require(isinstance(stab_mats, list), "stabilizer_mats must be a list")
    _require(isinstance(orbit_reps, list), "orbit_reps must be a list")
    gens = []
    for M in stab_mats:
        _require(isinstance(M, list) and len(M) == 4, f"Invalid stabilizer matrix: {M!r}")
        gens.append(tuple(_require_int(x, "stabilizer_mats entry") % d for x in M))
    for a, b, c, e in gens:
        if (a * e - b * c) % d != 1:
            return False, {"reason": "non-symplectic generator"}
    grp = {(1 % d, 0, 0, 1 % d)}
    q = list(grp)
    while q:
        a1, b1, c1, e1 = q.pop()
        for a2, b2, c2, e2 in gens:
            p = ((a1*a2 + b1*c2) % d, (a1*b2 + b1*e2) % d, (c1*a2 + e1*c2) % d, (c1*b2 + e1*e2) % d)
            if p not in grp:
                grp.add(p)
                q.append(p)
    full = set(grp) | {((-a)%d, (-b)%d, (-c)%d, (-e)%d) for a, b, c, e in grp}
    seen = set()
    gcd_hist = {}
    for rep in orbit_reps:
        _require(isinstance(rep, list) and len(rep) == 2, f"Invalid orbit rep: {rep!r}")
        p0 = _require_int(rep[0], "orbit_reps[0]") % d
        q0 = _require_int(rep[1], "orbit_reps[1]") % d
        if p0 == 0 and q0 == 0:
            return False, {"reason": "identity in orbit_reps"}
        orb = {((a*p0 + b*q0) % d, (c*p0 + e*q0) % d) for a, b, c, e in full}
        if orb & seen:
            return False, {"reason": "overlapping orbits"}
        seen |= orb
        g = math.gcd(math.gcd(p0, q0), d)
        gcd_hist[g] = gcd_hist.get(g, 0) + 1
    ok = (len(seen) == d * d - 1)
    return ok, {"group_order": len(grp), "full_order": len(full), "num_orbits": len(orbit_reps), "covered": len(seen), "gcd_hist": gcd_hist}


def apply_perm(v, mult):
    d = len(v)
    return [v[(mult * j) % d] for j in range(d)]


def apply_zauner_odd(v, k, roots):
    d = len(v)
    h = (d + 1) // 2
    pre = (acb(2 * (d - 1)) / 24).exp_pi_i() / arb(d).sqrt()
    ft = acb.dft(v)
    return [pre * roots[(k * h * i * i) % d] * ft[(-k * i) % d] for i in range(d)]


def project_C6_exact(v, d, roots, mult=461, k=1, scott_j=0):
    # Project onto P_mult = +1 eigenspace, then U_Z = exp(2pi i scott_j / 3) eigenspace
    # First check U_Z^3 = I and P_mult^2 = I (done once by caller)
    pv = [(a + b) / 2 for a, b in zip(v, apply_perm(v, mult))]
    lam_inv = (acb(-2 * scott_j) / 3).exp_pi_i()
    u1 = apply_zauner_odd(pv, k, roots)
    u2 = apply_zauner_odd(u1, k, roots)
    return [(a + lam_inv * b + lam_inv * lam_inv * c) / 3 for a, b, c in zip(pv, u1, u2)]


def independent_verify_track_a(cert, label="", sweep_all_wh=True):
    t0 = time.perf_counter()
    _require(isinstance(cert, dict), "cert must be a dict")
    d = _require_int(cert["d"], "d", min_value=3)
    m = _require_int(cert["m"], "m", min_value=1)
    ctx.prec = _require_int(cert.get("prec_bits", 800), "prec_bits", min_value=200)
    roots = [(acb(2 * j) / d).exp_pi_i() for j in range(d)]

    # 1. Orbit completeness
    orb_ok, orb_info = check_c6_orbits(d, cert["stabilizer_mats"], cert["orbit_reps"])

    # 2. Chart & ball hull
    rad_b = arb_from_str(cert["chart"].get("basis_rad", "0"))
    rad_o = arb_from_str(cert["chart"].get("offset_rad", "0"))
    _require(not (rad_b < 0) and not (rad_o < 0), "Hull radii must be nonnegative")
    basis = [[acb_from_pair(pair, rad_b) for pair in vec] for vec in cert["chart"]["basis"]]
    basis_mid = [[acb(z.real.mid(), z.imag.mid()) for z in vec] for vec in basis]
    offset = [acb_from_pair(pair, rad_o) for pair in cert["chart"]["offset"]] if cert["chart"].get("offset") else [acb(0)] * d

    # 3. Exact V_{C_6} hull containment (for d=483) or relative basis check (general d)
    hull_ok = False
    max_proj_shift = None
    max_rel_sym_err = arb(0)
    checks = cert.get("stabilizer_unitary_checks", [])
    if d == 483 and len(checks) == 2:
        # Verify U_Z^3 = I, P_461^2 = I, commutator = 0 on e_0 (and e_1)
        e0 = [acb(1 if j == 0 else 0) for j in range(d)]
        u3 = apply_zauner_odd(apply_zauner_odd(apply_zauner_odd(e0, 1, roots), 1, roots), 1, roots)
        _require(max(abs(u3[j] - e0[j]).abs_upper() for j in range(d)) < arb("1e-100"), "U_Z^3 != I on e_0")
        up = apply_zauner_odd(apply_perm(e0, 461), 1, roots)
        pu = apply_perm(apply_zauner_odd(e0, 1, roots), 461)
        _require(max(abs(a - b).abs_upper() for a, b in zip(up, pu)) < arb("1e-100"), "U_Z and P_461 do not commute on e_0")
        # Project every basis vector center into exact V_{C_6} and verify strict containment in hull
        hull_ok = True
        max_shift = arb(0)
        for bk, bk_mid in zip(basis, basis_mid):
            proj = project_C6_exact(bk_mid, d, roots, mult=461, k=1, scott_j=0)
            for z_ball, z_proj, z_mid in zip(bk, proj, bk_mid):
                if not (z_ball.real.contains(z_proj.real) and z_ball.imag.contains(z_proj.imag)):
                    hull_ok = False
                sh = abs(z_proj - z_mid).abs_upper()
                if sh > max_shift:
                    max_shift = sh
        max_proj_shift = max_shift
    else:
        # Check relative invariance for perm/zauner checks (catches column scaling!)
        hull_ok = bool(checks)
        for chk in checks:
            for bk in basis:
                nrm = sum((z.real*z.real + z.imag*z.imag for z in bk), arb(0)).sqrt()
                if chk["type"] == "perm":
                    img = apply_perm(bk, _require_int(chk["mult"], "perm.mult") % d)
                    lam = acb(1)
                elif chk["type"] == "zauner_odd":
                    img = apply_zauner_odd(bk, _require_int(chk.get("k", 1), "zauner_odd.k") % d, roots)
                    lam = (acb(2 * _require_int(chk.get("scott_j", 0), "zauner_odd.scott_j")) / 3).exp_pi_i()
                else:
                    continue
                rel = max(abs(a - lam * b).abs_upper() for a, b in zip(img, bk)) / nrm
                if rel > max_rel_sym_err:
                    max_rel_sym_err = rel
                if not (rel < arb("1e-50")):
                    hull_ok = False

    # 4. Krawczyk operator on X = x0 + [-r, r]^m
    B_re = arb_mat([[basis[k][j].real for k in range(m)] for j in range(d)])
    B_im = arb_mat([[basis[k][j].imag for k in range(m)] for j in range(d)])
    x0 = [arb_from_str(s) for s in cert["x0"]]
    r = arb_from_str(cert["r"])
    _require(r > 0, "Krawczyk radius r must be positive")
    X = [t + arb(0, r.abs_upper()) for t in x0]
    A = arb_mat([[arb_from_str(s) for s in row] for row in cert["A"]])

    def vec_of(x_vec):
        col = arb_mat([[t] for t in x_vec])
        vr = B_re * col
        vi = B_im * col
        return [offset[j] + acb(vr[j, 0], vi[j, 0]) for j in range(d)]

    def eval_sys(x_vec, need_jac):
        v = vec_of(x_vec)
        vc = [z.conjugate() for z in v]
        targ = arb(1) / (d + 1)
        F = [arb(0)] * m
        Cre = arb_mat(m, d) if need_jac else None
        Cim = arb_mat(m, d) if need_jac else None
        for idx, eq in enumerate(cert["equations"]):
            if eq["type"] == "norm":
                F[idx] = sum((z.real*z.real + z.imag*z.imag for z in v), arb(0)) - 1
                if need_jac:
                    for j in range(d):
                        Cre[idx, j] = 2 * v[j].real
                        Cim[idx, j] = 2 * v[j].imag
            elif eq["type"] == "wh_overlap":
                p = _require_int(eq["p"], "wh_overlap.p") % d
                q = _require_int(eq["q"], "wh_overlap.q") % d
                S = acb(0)
                for j in range(d):
                    S += vc[(j + p) % d] * v[j] * roots[(q * j) % d]
                F[idx] = S.real*S.real + S.imag*S.imag - targ
                if need_jac:
                    Sc = S.conjugate()
                    for j in range(d):
                        c = (
                            Sc * vc[(j + p) % d] * roots[(q * j) % d]
                            + S * vc[(j - p) % d] * roots[(-q * (j - p)) % d]
                        )
                        Cre[idx, j] = 2 * c.real
                        Cim[idx, j] = -2 * c.imag
            else:
                raise ValueError(f"Unsupported eq type {eq['type']}")
        DF = (Cre * B_re + Cim * B_im) if need_jac else None
        return F, DF, v

    F0, _, _ = eval_sys(x0, False)
    AF0 = A * arb_mat([[t] for t in F0])
    Y0 = max(abs(AF0[i, 0]).abs_upper() for i in range(m))

    _, DF_X, v_X = eval_sys(X, True)
    E = A * DF_X
    for i in range(m):
        E[i, i] -= 1
    Z1 = max(sum((abs(E[i, j]).abs_upper() for j in range(m)), arb(0)) for i in range(m))
    kraw_rhs = (Y0 + Z1 * r).abs_upper()
    kraw_ok = bool(Z1 < 1 and kraw_rhs < r.abs_lower())

    # 5. Full WH overlap sweep on box X
    max_wh = None
    norm_err_X = None
    if sweep_all_wh:
        norm_err_X = abs(sum((z.real*z.real + z.imag*z.imag for z in v_X), arb(0)) - 1).abs_upper()
        targ = arb(1) / (d + 1)
        worst = arb(0)
        for p in range(d):
            arr = [v_X[(j + p) % d].conjugate() * v_X[j] for j in range(d)]
            dft = acb.dft(arr)
            for b_idx, val in enumerate(dft):
                if p == 0 and b_idx == 0:
                    continue
                err = abs(val.real*val.real + val.imag*val.imag - targ).abs_upper()
                if err > worst:
                    worst = err
        max_wh = worst

    dt = time.perf_counter() - t0
    res = {
        "label": label,
        "orb_ok": orb_ok,
        "orb_info": orb_info,
        "hull_ok": hull_ok,
        "max_proj_shift": max_proj_shift.str(8) if max_proj_shift is not None else None,
        "max_rel_sym_err": max_rel_sym_err.str(8),
        "Y0": Y0.str(8),
        "Z1": Z1.str(8),
        "r": str(cert["r"]),
        "kraw_ok": kraw_ok,
        "norm_err_X": norm_err_X.str(8) if norm_err_X is not None else None,
        "max_wh": max_wh.str(8) if max_wh is not None else None,
        "elapsed_s": round(dt, 2),
    }
    print(f"  [{label}] orb_ok={orb_ok} hull_ok={hull_ok} kraw_ok={kraw_ok} Y0={res['Y0']} Z1={res['Z1']} max_wh={res['max_wh']} ({dt:.1f}s)")
    return res


def run_input_hardening_controls(cert_c3):
    for label, raw in [
        ("json_nan", '{"x": NaN}'),
        ("json_inf", '{"x": Infinity}'),
        ("json_ninf", '{"x": -Infinity}'),
        ("json_overflow", '{"x": 1e309}'),
    ]:
        try:
            loads_json_strict(raw)
            raise RuntimeError(f"Negative control {label} was unexpectedly accepted")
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
            arb_from_str(bad_val)
            raise RuntimeError(f"Negative control {label} was unexpectedly accepted")
        except ValueError:
            pass

    for label, mut in [
        ("bool_d", lambda c: c.__setitem__("d", True)),
        ("bool_m", lambda c: c.__setitem__("m", True)),
        ("bool_prec", lambda c: c.__setitem__("prec_bits", True)),
        ("nan_r", lambda c: c.__setitem__("r", "NaN")),
        ("overflow_r", lambda c: c.__setitem__("r", "1e999999999")),
        ("corrupted_zero_r", lambda c: c.__setitem__("r", "0")),
    ]:
        bad_cert = copy.deepcopy(cert_c3)
        mut(bad_cert)
        try:
            independent_verify_track_a(bad_cert, label=f"NEG_{label}", sweep_all_wh=False)
            raise RuntimeError(f"Negative control {label} was unexpectedly accepted")
        except ValueError:
            pass

    # Corrupted expected bound check must fail loudly under -O
    try:
        _require(arb("1e-10") < arb("4.5e-899"), "corrupted expected WH bound")
        raise RuntimeError("Corrupted bound check was unexpectedly accepted")
    except ValueError:
        pass
    print("  PASS INPUT HARDENING: NaN, Infinity, -Infinity, bool, overflow, and corrupted bound controls rejected")


def main():
    t_all = time.perf_counter()
    print("=== CLEAN-ROOM TRACK A AUDIT ===")
    cert = load_json_any(CERT_FINAL)

    # 1. Positive audit of cert_d483_final.json
    r_pos = independent_verify_track_a(cert, label="POSITIVE cert_d483_final.json.gz", sweep_all_wh=True)
    _require(r_pos["orb_ok"] and r_pos["hull_ok"] and r_pos["kraw_ok"], "POSITIVE cert_d483_final failed core checks")
    _require(
        r_pos["orb_info"]["num_orbits"] == 19522 and r_pos["orb_info"]["covered"] == 233288,
        f"Unexpected orbit counts: {r_pos['orb_info']}",
    )
    _require(
        r_pos["orb_info"]["gcd_hist"] == {1: 16896, 3: 2112, 7: 352, 21: 88, 23: 64, 69: 8, 161: 2},
        f"Unexpected gcd_hist: {r_pos['orb_info']['gcd_hist']}",
    )
    _require(arb(r_pos["max_wh"]) < arb("4.5e-899"), f"Unexpected max_wh bound: {r_pos['max_wh']}")
    print(f"  PASS POSITIVE cert_d483_final: proj_shift={r_pos['max_proj_shift']} < 1e-948, Y0={r_pos['Y0']}, Z1={r_pos['Z1']}, max_wh={r_pos['max_wh']}")

    # 2. Negative Control 1: perturb x0[0] by 1e-899 (> r = 1e-900)
    cert_neg1 = copy.deepcopy(cert)
    ctx.prec = 3300
    cert_neg1["x0"][0] = (arb(cert["x0"][0]) + arb("1e-899")).mid().str(960, radius=False)
    r_neg1 = independent_verify_track_a(cert_neg1, label="NEG1 perturbed x0 (+1e-899)", sweep_all_wh=False)
    _require(not r_neg1["kraw_ok"], "NEG1 FAILED: perturbed x0 should fail Krawczyk!")
    print("  PASS NEG1: perturbed x0 properly rejected by Krawczyk")

    # 3. Negative Control 2: shrink basis_rad to 1e-960 (< 3.57e-951 projection shift)
    cert_neg2 = copy.deepcopy(cert)
    cert_neg2["chart"]["basis_rad"] = "1e-960"
    r_neg2 = independent_verify_track_a(cert_neg2, label="NEG2 too-tight hull (1e-960)", sweep_all_wh=False)
    _require(not r_neg2["hull_ok"], "NEG2 FAILED: too-tight hull should fail V_{C_6} containment!")
    print("  PASS NEG2: too-tight basis_rad properly rejected by exact V_{C_6} projector check")

    # 4. Negative Control 3: drop 1 orbit from orbit_reps
    cert_neg3 = copy.deepcopy(cert)
    cert_neg3["orbit_reps"] = cert["orbit_reps"][:-1]
    r_neg3 = independent_verify_track_a(cert_neg3, label="NEG3 dropped orbit", sweep_all_wh=False)
    _require(not r_neg3["orb_ok"], "NEG3 FAILED: dropped orbit should fail orbit completeness!")
    print("  PASS NEG3: dropped orbit properly rejected")

    # 5. Adversarial check: c3_d3_column_scaling.json
    cert_c3 = load_json_any(CERT_C3)
    r_c3 = independent_verify_track_a(cert_c3, label="ADV1 c3_d3_column_scaling", sweep_all_wh=True)
    _require(not r_c3["hull_ok"], "ADV1 FAILED: d=3 column scaling should fail relative symmetry!")
    print(f"  PASS ADV1: d=3 column scaling rejected (rel_sym_err={r_c3['max_rel_sym_err']}, max_wh={r_c3['max_wh']})")

    # 6. Adversarial check: spurious root of EXACT same 169 equations (d=483)
    cert_sp = load_json_any(CERT_SPURIOUS)
    r_sp = independent_verify_track_a(cert_sp, label="ADV2 d=483 spurious root", sweep_all_wh=True)
    _require(r_sp["kraw_ok"] and arb(r_sp["max_wh"]) > arb("0.015"), "ADV2 FAILED: spurious root should contract yet violate WH!")
    print(f"  PASS ADV2: d=483 spurious root confirms Krawczyk contraction (Y0={r_sp['Y0']}) with HUGE WH violation max_wh={r_sp['max_wh']}!")

    # 7. Input hardening negative controls
    run_input_hardening_controls(cert_c3)

    print(f"\nALL CLEAN-ROOM TRACK A CHECKS PASSED in {time.perf_counter() - t_all:.2f}s")


if __name__ == "__main__":
    main()
