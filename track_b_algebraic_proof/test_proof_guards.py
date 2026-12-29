"""Small negative controls. Only in-memory witness copies are changed."""

from pathlib import Path
import os, sys, subprocess
from unittest.mock import patch

for name in "OMP_NUM_THREADS OPENBLAS_NUM_THREADS MKL_NUM_THREADS VECLIB_MAXIMUM_THREADS".split():
    os.environ[name] = "4"
import verify_unconditional_d483 as proof


def expect_failure(f, index):
    try:
        f()
    except AssertionError as exc:
        assert exc.args == (index,), repr(exc)
        return
    raise RuntimeError("Corrupt witness was accepted")


def main():
    checker = Path(proof.__file__)
    test = subprocess.run(
        [sys.executable, "-B", "-O", str(checker)], capture_output=True, text=True
    )
    assert test.returncode != 0 and "enabled assertions" in test.stderr
    print("PASS: disabled assertions rejected")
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
