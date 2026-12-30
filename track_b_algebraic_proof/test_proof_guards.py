"""Small negative controls. Only in-memory witness copies are changed."""

from pathlib import Path
import os, sys, subprocess
from unittest.mock import patch

for name in "OMP_NUM_THREADS OPENBLAS_NUM_THREADS MKL_NUM_THREADS VECLIB_MAXIMUM_THREADS".split():
    os.environ[name] = "4"

SCRIPT_DIR = Path(__file__).resolve().parent
CHECKER = SCRIPT_DIR / "verify_unconditional_d483.py"


def _require(cond, msg="guard check failed"):
    if not cond:
        raise ValueError(msg)


def expect_failure(f, index):
    try:
        f()
    except AssertionError as exc:
        _require(exc.args == (index,), repr(exc))
        return
    raise RuntimeError("Corrupt witness was accepted")


def expect_value_error(fn, label):
    try:
        fn()
    except ValueError:
        return
    raise RuntimeError(f"Negative control {label} was unexpectedly accepted")


def check_input_hardening(proof):
    for label, raw in [
        ("json_nan", '{"denom": NaN}'),
        ("json_inf", '{"denom": Infinity}'),
        ("json_ninf", '{"denom": -Infinity}'),
        ("json_overflow", '{"denom": 1e309}'),
    ]:
        expect_value_error(lambda raw=raw: proof._loads_json(raw), label)

    for label, bad_val in [
        ("arb_nan", "NaN"),
        ("arb_inf", "Infinity"),
        ("arb_ninf", "-Infinity"),
        ("arb_bool", True),
        ("arb_float", 1.25),
        ("arb_exp_overflow", "1e999999999"),
    ]:
        expect_value_error(lambda v=bad_val: proof._parse_arb(v), label)

    for label, bad_entry in [
        ("bool_denom", {"denom": True, "coeffs": [[1, 0, 0, 0, 0, 0, 0, 0]]}),
        ("zero_denom", {"denom": 0, "coeffs": [[1, 0, 0, 0, 0, 0, 0, 0]]}),
        ("bool_coeff", {"denom": 4, "coeffs": [[True, 0, 0, 0, 0, 0, 0, 0]]}),
        ("float_coeff", {"denom": 4, "coeffs": [[1.0, 0, 0, 0, 0, 0, 0, 0]]}),
    ]:
        expect_value_error(lambda e=bad_entry: proof._validate_poly_entry(e, label), label)

    expect_value_error(lambda: proof._require_int(True, "degree", min_value=1), "bool_degree")
    expect_value_error(
        lambda: _require(proof.Fraction(2, 1) < 1, "corrupted norm bound >= 1"),
        "corrupted_norm_bound",
    )
    print("PASS: strict JSON, Arb, integer, and corrupted-bound controls rejected")


def main():
    in_process = "--in-process" in sys.argv[1:]
    if not in_process:
        test = subprocess.run(
            [sys.executable, "-B", "-O", str(CHECKER)], capture_output=True, text=True
        )
        _require(
            test.returncode != 0 and "enabled assertions" in test.stderr,
            f"Expected -O rejection, got rc={test.returncode}, stderr={test.stderr!r}",
        )
        print("PASS: disabled assertions rejected")
        if not __debug__:
            res = subprocess.run(
                [sys.executable, "-B", str(Path(__file__).resolve()), "--in-process"],
                capture_output=True,
                text=True,
            )
            if res.stdout:
                print(res.stdout, end="")
            if res.stderr:
                print(res.stderr, end="", file=sys.stderr)
            _require(
                res.returncode == 0,
                f"Unoptimized guard subprocess failed with rc={res.returncode}",
            )
            return

    if str(SCRIPT_DIR) not in sys.path:
        sys.path.insert(0, str(SCRIPT_DIR))
    import verify_unconditional_d483 as proof

    check_input_hardening(proof)
    os.chdir(proof.R)
    proof.init_seed()
    original = proof.file
    table = original("seed_table")

    def data(name):
        return table if name == "seed_table" else original(name)

    with patch.object(proof, "file", data):
        # Alter an imaginary sign without changing its square or any real shift.
        row = table["entries"][89]
        row["coeffs"] = [[-x for x in r] for r in row["coeffs"]]
        expect_failure(proof.shifts, 0)
        print("PASS: B_1 sign reversal rejected at B shift j=0")
        table = original("seed_table")
        rows = table["entries"]
        rows[176], rows[177] = rows[177], rows[176]
        expect_failure(proof.shifts, 1)
        print("PASS: swapped C_1 and C_2 rejected at C shift k=1")


if __name__ == "__main__":
    main()
