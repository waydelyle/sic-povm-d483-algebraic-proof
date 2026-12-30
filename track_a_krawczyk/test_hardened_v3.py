#!/usr/bin/env python3
"""Self-contained positive and adversarial test suite for verify_krawczyk_hardened_v3.py."""
from concurrent.futures import ThreadPoolExecutor
import copy
import json
import math
import os
import re
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
V3 = os.path.join(HERE, "verify_krawczyk_hardened_v3.py")
CASES = os.path.join(HERE, "cases")

c1 = os.path.join(CASES, "c1_d5_missing_checks.json")
c2 = os.path.join(CASES, "c2_d5_identity_perm.json")
c3 = os.path.join(CASES, "c3_d3_column_scaling.json")
c4 = os.path.join(CASES, "c4_d4_positive_exact_hull.json")
x7 = os.path.join(CASES, "x7_d4_fake_hull_v3.json")
x8 = os.path.join(CASES, "x8_d3_scaling_loose_tolerances_claimed_hull.json")
x9 = os.path.join(CASES, "x9_d4_perturbed_center.json")
x10 = os.path.join(CASES, "x10_d4_dropped_orbit.json")
x11 = os.path.join(CASES, "x11_d4_wrong_symplectic_matrix.json")
x12 = os.path.join(CASES, "x12_d4_decimal_unitary_only.json")
SP = os.path.join(CASES, "cert_d483_spurious_root.json.gz")
FIN = os.path.join(HERE, "cert_d483_final.json.gz")

NUM_RE = re.compile(r"^-?[0-9]+(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?$")
MAX_ABS_EXP = 100000

T, F = True, False  # (level1 root, level1 SIC enclosure, level2 unconditional)
TEST_CASES = [
    ("1_d5_e0_missing_checks", c1, (F, F, F)),
    ("2_d5_e0_identity_perm", c2, (F, F, F)),
    ("3_d3_column_scaling", c3, (F, F, F)),
    ("4_d4_positive_control", c4, (T, T, T)),
    ("5_d483_spurious_root", SP, (T, F, F)),
    ("6_d483_final_optimal_gauge", FIN, (T, T, F)),
    ("x7_d4_claimed_hull_misses_V_G", x7, (T, T, F)),
    ("x8_d3_scaling_with_loose_tolerances", x8, (F, F, F)),
    ("x9_d4_perturbed_center", x9, (F, F, F)),
    ("x10_d4_dropped_orbit", x10, (F, F, F)),
    ("x11_d4_wrong_symplectic_matrix", x11, (F, F, F)),
    ("x12_d4_decimal_unitary_only", x12, (T, T, F)),
]


def _require(cond, msg="check failed"):
    if not cond:
        raise ValueError(msg)


def _reject_nonfinite_constant(val):
    raise ValueError(f"Non-finite JSON constant rejected: {val!r}")


def _parse_finite_float(text):
    val = float(text)
    if not math.isfinite(val):
        raise ValueError(f"Non-finite JSON float rejected: {text!r}")
    return val


def _loads_strict(text):
    return json.loads(
        text,
        parse_constant=_reject_nonfinite_constant,
        parse_float=_parse_finite_float,
    )


def _validate_numeric_str(val, name):
    _require(isinstance(val, str) and bool(NUM_RE.fullmatch(val.strip())), f"{name} must be finite decimal string")
    text = val.strip()
    idx = max(text.find("e"), text.find("E"))
    if idx != -1:
        _require(abs(int(text[idx + 1 :])) <= MAX_ABS_EXP, f"{name} exponent overflow")


def _validate_report(rep):
    _require(isinstance(rep, dict), "report must be a dict")
    verdict = rep.get("verdict")
    _require(isinstance(verdict, dict), "verdict must be a dict")
    for k in ("level1_krawczyk_root", "level1_sic_enclosure", "level2_unconditional_sic_existence"):
        _require(isinstance(verdict.get(k), bool), f"verdict.{k} must be bool")
    kraw = rep.get("krawczyk")
    _require(isinstance(kraw, dict), "krawczyk must be a dict")
    for k in ("A_inf_upper", "DF_X_inf_upper", "Y0_upper", "Z1_upper", "contraction_ratio_upper"):
        _validate_numeric_str(kraw.get(k), f"krawczyk.{k}")
    wh = rep.get("all_wh_overlaps_on_X")
    _require(isinstance(wh, dict), "all_wh_overlaps_on_X must be a dict")
    for k in ("norm2_err_upper_on_X", "max_wh_sq_err_upper_on_X"):
        _validate_numeric_str(wh.get(k), f"all_wh_overlaps_on_X.{k}")


def _py_flags():
    return ["-B", "-O"] if not __debug__ else ["-B"]


def run(path):
    t0 = time.time()
    p = subprocess.run(
        [sys.executable, *_py_flags(), V3, path, "--require", "unconditional"],
        capture_output=True,
        text=True,
    )
    try:
        rep = _loads_strict(p.stdout)
    except (json.JSONDecodeError, ValueError) as exc:
        raise RuntimeError(f"{path}: {p.stderr[-800:]}") from exc
    _validate_report(rep)
    return p.returncode, rep, round(time.time() - t0, 1)


def run_input_hardening_controls():
    with open(c4, "r", encoding="utf-8") as f:
        base_text = f.read()
    base = _loads_strict(base_text)

    # 1. Raw JSON non-finite constants and float overflow
    raw_bad = [
        ("json_nan", base_text.replace('"prec_bits": 800', '"prec_bits": NaN', 1)),
        ("json_inf", base_text.replace('"prec_bits": 800', '"prec_bits": Infinity', 1)),
        ("json_ninf", base_text.replace('"prec_bits": 800', '"prec_bits": -Infinity', 1)),
        ("json_overflow", base_text.replace('"prec_bits": 800', '"prec_bits": 1e309', 1)),
    ]

    # 2. Structured corruptions: bools, non-finite strings, exponent overflow, corrupted bound/radius
    def mutate(fn):
        obj = copy.deepcopy(base)
        fn(obj)
        return json.dumps(obj)

    struct_bad = [
        ("bool_d", mutate(lambda o: o.__setitem__("d", True))),
        ("bool_prec", mutate(lambda o: o.__setitem__("prec_bits", True))),
        ("bool_orbit_rep", mutate(lambda o: o["orbit_reps"][0].__setitem__(0, True))),
        ("str_nan_r", mutate(lambda o: o.__setitem__("r", "NaN"))),
        ("str_inf_r", mutate(lambda o: o.__setitem__("r", "Infinity"))),
        ("str_ninf_x0", mutate(lambda o: o["x0"].__setitem__(0, "-Infinity"))),
        ("str_exp_overflow", mutate(lambda o: o.__setitem__("r", "1e999999999"))),
        ("corrupted_zero_r", mutate(lambda o: o.__setitem__("r", "0"))),
        ("corrupted_neg_rad", mutate(lambda o: o["chart"].__setitem__("basis_rad", "-1e-205"))),
    ]

    with tempfile.TemporaryDirectory() as td:
        for label, payload in raw_bad + struct_bad:
            fpath = os.path.join(td, f"{label}.json")
            with open(fpath, "w", encoding="utf-8") as f:
                f.write(payload)
            p = subprocess.run(
                [sys.executable, *_py_flags(), V3, fpath, "--require", "root"],
                capture_output=True,
                text=True,
            )
            _require(p.returncode != 0, f"Negative control {label} was unexpectedly accepted")

        # Corrupted expected bound: tighten sic_tol far below actual error on c4 and ensure enclosure fails
        tight_path = os.path.join(td, "corrupted_bound_tight_tol.json")
        tight_obj = copy.deepcopy(base)
        tight_obj["r"] = "1e-5"
        with open(tight_path, "w", encoding="utf-8") as f:
            json.dump(tight_obj, f)
        p = subprocess.run(
            [sys.executable, *_py_flags(), V3, tight_path, "--require", "unconditional"],
            capture_output=True,
            text=True,
        )
        _require(p.returncode != 0, "Corrupted large radius r=1e-5 unexpectedly passed unconditional")

    # Corrupted report bound string must be rejected by _validate_report
    try:
        _validate_report(
            {
                "verdict": {
                    "level1_krawczyk_root": True,
                    "level1_sic_enclosure": True,
                    "level2_unconditional_sic_existence": True,
                },
                "krawczyk": {
                    "A_inf_upper": "1",
                    "DF_X_inf_upper": "1",
                    "Y0_upper": "NaN",
                    "Z1_upper": "0",
                    "contraction_ratio_upper": "0",
                },
                "all_wh_overlaps_on_X": {
                    "norm2_err_upper_on_X": "0",
                    "max_wh_sq_err_upper_on_X": "0",
                },
            }
        )
        raise RuntimeError("Corrupted report Y0_upper='NaN' was accepted")
    except ValueError:
        pass
    print(f"ok   input_hardening_controls: {len(raw_bad) + len(struct_bad) + 2} negative controls rejected")


def main():
    jobs = sorted(TEST_CASES, key=lambda j: -os.path.getsize(j[1]))
    with ThreadPoolExecutor(4) as pool:
        done = dict(zip([j[0] for j in jobs], pool.map(lambda j: run(j[1]), jobs)))

    ok = True
    for name, path, exp in TEST_CASES:
        code, rep, sec = done[name]
        got = tuple(rep["verdict"].values())
        good = got == exp and code == (0 if exp[2] else 1)
        ok = ok and good
        print(
            f"{'ok  ' if good else 'FAIL'} {name}: root,enclosure,level2 = {got}, "
            f"max WH err {rep['all_wh_overlaps_on_X']['max_wh_sq_err_upper_on_X']}, "
            f"symmetry {rep['symmetry']['passed']}, exact {rep['symmetry']['exact_symmetry_certified']}, {sec}s"
        )

    run_input_hardening_controls()
    print("ALL 12/12 CASES + HARDENING CONTROLS AS EXPECTED" if ok else "MISMATCH")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
