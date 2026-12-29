#!/usr/bin/env python3
"""Self-contained positive and adversarial test suite for verify_krawczyk_hardened_v3.py."""
from concurrent.futures import ThreadPoolExecutor
import json
import os
import subprocess
import sys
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


def run(path):
    t0 = time.time()
    p = subprocess.run(
        [sys.executable, "-B", V3, path, "--require", "unconditional"],
        capture_output=True,
        text=True,
    )
    try:
        rep = json.loads(p.stdout)
    except json.JSONDecodeError as exc:
        raise RuntimeError(f"{path}: {p.stderr[-800:]}") from exc
    return p.returncode, rep, round(time.time() - t0, 1)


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

    print("ALL 12/12 CASES AS EXPECTED" if ok else "MISMATCH")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
