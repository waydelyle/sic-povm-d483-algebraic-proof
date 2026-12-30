"""Standalone d=483 SIC-POVM algebraic existence proof verifier. Run with python-flint."""

import argparse, os, sys, re, json, math, time, gzip, hashlib
from pathlib import Path
from fractions import Fraction
from itertools import product
from math import gcd, comb, lcm

if not __debug__:
    raise RuntimeError("Proof requires enabled assertions")
for var in "OMP_NUM_THREADS OPENBLAS_NUM_THREADS MKL_NUM_THREADS VECLIB_MAXIMUM_THREADS".split():
    os.environ[var] = "4"
import flint
from flint import (
    arb,
    acb,
    arb_mat,
    acb_mat,
    arb_poly,
    acb_poly,
    fmpz_poly,
    fmpz_mat,
    nmod_poly,
    ctx,
)
import sympy as sy
from sympy import primerange, sqrt_mod

pairs = product
HERE = Path(__file__).resolve().parent
R = HERE / "data" / "seed_and_tower"
R2 = HERE / "data" / "galois_lifts"
rad = [1, 2, 3, 6, 5, 10, 15, 30]
keys = "10 20 01 02 11 12 03 21 22 13 23".split()
names = ["fixed69", "free69", "line161_1", "line161_2"]
report = {"status": "running", "flint": flint.__version__, "elapsed_ns": {}}
NUM_RE = re.compile(r"^-?[0-9]+(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?$")
MAX_ABS_EXP = 100000


def _reject_nonfinite_constant(val):
    raise ValueError(f"Non-finite JSON constant rejected: {val!r}")


def _parse_finite_float(text):
    val = float(text)
    if not math.isfinite(val):
        raise ValueError(f"Non-finite JSON float rejected: {text!r}")
    return val


def _loads_json(text):
    return json.loads(
        text,
        parse_constant=_reject_nonfinite_constant,
        parse_float=_parse_finite_float,
    )


def _load_json(path):
    with open(path, "r", encoding="utf-8") as stream:
        return json.load(
            stream,
            parse_constant=_reject_nonfinite_constant,
            parse_float=_parse_finite_float,
        )


def _load_json_gz(path):
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        return json.load(
            stream,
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
        if not NUM_RE.fullmatch(text):
            raise ValueError(f"Invalid exact decimal string for Arb: {text[:80]!r}")
        idx = max(text.find("e"), text.find("E"))
        if idx != -1 and abs(int(text[idx + 1 :])) > MAX_ABS_EXP:
            raise ValueError(f"Exponent overflow in Arb string: {text[:80]!r}")
        val = arb(text)
    else:
        raise ValueError(f"Invalid Arb scalar input: {type(s).__name__}")
    if not val.is_finite():
        raise ValueError(f"Non-finite Arb value from input: {str(s)[:80]!r}")
    return val


def _validate_poly_entry(obj, name="poly"):
    if not isinstance(obj, dict):
        raise ValueError(f"{name} must be a dict")
    _require_int(obj.get("denom"), f"{name}.denom", min_value=1)
    coeffs = obj.get("coeffs")
    if not isinstance(coeffs, list) or not coeffs:
        raise ValueError(f"{name}.coeffs must be a non-empty list")
    for row in coeffs:
        if not isinstance(row, list) or len(row) != 8:
            raise ValueError(f"{name}.coeffs rows must have length 8")
        for c in row:
            if isinstance(c, bool) or not isinstance(c, int):
                raise ValueError(f"{name}.coeffs entries must be exact integers")
    return obj


def stage(name, f):
    print("Checking", name, flush=True)
    start = time.perf_counter_ns()
    f()
    report["elapsed_ns"][name] = time.perf_counter_ns() - start
    print("PASS", name, report["elapsed_ns"][name] / 1e9, flush=True)


def read(path):
    obj = _load_json(path)
    if not isinstance(obj, dict) or not isinstance(obj.get("v"), list):
        raise ValueError(f"{path}: expected dict with list 'v'")
    out = []
    for pair in obj["v"]:
        if not (isinstance(pair, (list, tuple)) and len(pair) == 2):
            raise ValueError(f"{path}: expected [re, im] pair")
        out.append(acb(_parse_arb(pair[0]), _parse_arb(pair[1])))
    return out


def roots(d):
    return [(acb(2 * i) / d).exp_pi_i() for i in range(d)]


def orbit(d, p, q):
    for h in [1, 461] if d == 483 else [1]:
        for _ in range(3):
            yield h * p % d, h * q % d
            p, q = -q, p - q


def inner(v, w, p, q):
    d = len(v)
    shift = (d + 1) // 2 * p
    return sum(
        v[(j + p) % d].conjugate() * x * w[q * (j + shift) % d] for j, x in enumerate(v)
    )


def seed_orbits():
    seen = set()
    labels = []
    for a in range(23):
        for b in range(23):
            if not (a or b) or (a, b) in seen:
                continue
            labels.append((a, b))
            for x, y in orbit(23, a, b):
                seen.update([(x, y), (-x % 23, -y % 23)])
    return labels


def seed_data():
    s = read("seed23_highprec.json")
    w = roots(23)
    return {l: inner(s, w, *l) * arb(24).sqrt() for l in seed_orbits()}


def ax():
    samples = _load_json("axis_relations.json")["algebraic_relations"][0]["samples"]
    out = []
    for sample in samples:
        if not (isinstance(sample, list) and len(sample) == 2):
            raise ValueError("axis_relations sample must have length 2")
        out.append((_require_int(sample[0], "sample[0]"), _require_int(sample[1], "sample[1]")))
    return out


def pack(rows):
    den = lcm(*(x.denominator for row in rows for x in row))
    a = [[int(x * den) for x in row] for row in rows]
    return a, den


def readpoly(file):
    p = _validate_poly_entry(_load_json(file + ".json"), file)
    return [[Fraction(x, p["denom"]) for x in row] for row in p["coeffs"]]


def phase(p):
    # x^n P(x+1/x)
    n = len(p) - 1
    out = [[0] * 8 for _ in range(2 * n + 1)]
    for j, row in enumerate(p):
        for k in range(j + 1):
            for i, c in enumerate(row):
                out[n - j + 2 * k][i] += c * comb(j, k)
    return out


def transform(p, q):
    return ((5 * p + 379 * q) * 21 % 23, (44 * p + 51 * q) * 12 % 23)


def sign(j, m):
    return (-1) ** ((j & m).bit_count())


def check_irred(p):
    a, d = pack(p)
    assert all(any(row[j] for row in a) for j in [1, 2, 4])
    # If a prime of degree 1 gives an irreducible reduction of full degree, so is P over L.
    for ell in primerange(11, 30000):
        if d % ell == 0:
            continue
        roots = [sqrt_mod(i, ell) for i in (2, 3, 5)]
        if None in roots:
            continue
        x, y, z = map(int, roots)
        w = [1, x, y, x * y, z, x * z, y * z, x * y * z]
        for m in range(8):
            ww = [sign(j, m) * t % ell for j, t in enumerate(w)]
            r = nmod_poly(
                [
                    sum(c * t for c, t in zip(row, ww)) * pow(d, -1, ell) % ell
                    for row in a
                ],
                ell,
            )
            fac = r.factor()[1]
            if len(fac) == 1 and fac[0][1] == 1 and r.degree() == len(a) - 1:
                return dict(
                    prime=int(ell), roots=[ww[j] for j in (1, 2, 4)], degree=r.degree()
                )
    raise ValueError


def embeds(p):
    return [
        [
            sum(
                (arb(c.numerator) * arb(r).sqrt() * sign(m, j) / c.denominator)
                for j, (r, c) in enumerate(zip(rad, row))
            )
            for row in p
        ]
        for m in range(8)
    ]


def check_integer(row):
    def ok(z):
        a, b, c, e = z
        return all(x.denominator == 1 for x in [a, b - e, c, 2 * e])

    return ok([x - y for x, y in zip(row[:4], row[4:])]) and ok(
        [2 * y for y in row[4:]]
    )


def table(v):
    n = len(v)
    m = 69 if n == 483 else 23
    h = n // m
    w = roots(m)
    data = {}
    for p in range(m):
        f = acb.dft(
            [
                sum(v[j] * v[(j + p * h) % n].conjugate() for j in range(i, n, m))
                for i in range(m)
            ]
        )
        for q in range(m):
            data[p * h, q * h] = (
                f[-q] * w[(h * p * q * ((m + 1) // 2)) % m] * arb(n + 1).sqrt()
            )
    return data


def typ3(p, q):
    if p % 3 == q % 3 == 0:
        return 0
    return 1 if (p + q) % 3 == 0 else 2


def typ7(p, q):
    if p % 7 == q % 7 == 0:
        return 0
    if (2 * p + q) % 7 == 0:
        return 1
    if (4 * p + q) % 7 == 0:
        return 2
    return 3


def types():
    return {
        (i, j): [
            o
            for o in pairs(range(21), repeat=2)
            if o < tuple(-v % 21 for v in o) and (typ3(*o), typ7(*o)) == (i, j)
        ]
        for i, j in pairs(range(3), range(4))
        if i + j
    }


def load_obs():
    with gzip.open("tower_obs.json.gz", "rt", encoding="utf-8") as stream:
        return [
            {
                a: [acb(_parse_arb(x), _parse_arb(y)) for x, y in b]
                for a, b in _loads_json(line).items()
            }
            for line in stream
        ]


def get_nodes():
    s = seed_data()
    nodes = [2 * s[transform(p // 21, q // 21)].real for p, q in ax()]
    f = arb_poly.from_roots(nodes)

    def divided(t):
        b = arb(1)
        a = [b]
        for k in range(87, 0, -1):
            b = f[k] + t * b
            a.append(b)
        return a[::-1]

    return nodes, f, arb_mat([divided(t) for t in nodes])


def gen_GL():
    # Centralizer a*I + b*F, F(p,q)=(-q,p-q).
    for a, b in pairs(range(23), repeat=2):
        x, y = 1, 0
        seen = set()
        for k in range(528):
            seen.add((x, y))
            x, y = (a * x - b * y) % 23, (b * x + (a - b) * y) % 23
        if len(seen) == 528:
            return a, b


def cycle():
    a, b = gen_GL()
    x, y = 1, 0
    seq = []
    for k in range(176):
        seq.append((x, y))
        x, y = (a * x - b * y) % 23, (b * x + (a - b) * y) % 23
    return seq


def observations():
    s = read("seed23_highprec.json")
    w = roots(23)
    return [inner(s, w, *l) * arb(24).sqrt() for l in cycle()]


def check():
    ctx.dps = 1680
    info = _load_json_gz("cycle.json.gz")
    A = [dP] + list(map(read4, info["entries"]))
    assert len(A) == 90
    # A[k] = 4 P'(x) sigma(x)^k, P monic.
    for k in range(2, 89):
        assert divides(A[k] * dP - A[k - 1] * A[1])
    c = one * 0
    for k in range(89):
        c = c + A[k] * Multi([fmpz_poly([t[k]]) for t in P.v])
    assert c.iszero()
    # B=4P' * 4 Im(z) Im(sigma z)
    assert divides(A[-1] * A[-1] - (dP * dP * 4 - A[1] * A[1]) * fmpz_poly([4, 0, -1]))
    Z = observations()
    obs = [2 * t.real for t in Z]
    p = arb_poly(embeds(readpoly("seed_trace88"))[0])
    dp = p.derivative()

    def poly(t):
        return arb_poly(
            [
                sum(c * arb(r).sqrt() for c, r in zip(row, rad)) / t["denom"]
                for row in t["coeffs"]
            ]
        )

    a, b = map(poly, [info["entries"][0], info["entries"][-1]])
    r = arb("1e-1100")
    nodes = []
    for t, y in zip(obs, Z):
        assert p(t - r) * p(t + r) < 0
        x = arb(t, r)
        v = (1 - x * x / 4).sqrt() * (1 if y.imag > 0 else -1)
        nodes.append(acb(x / 2, v))
    gap = min(abs(x - y).abs_lower() for i, x in enumerate(nodes) for y in nodes[:i])
    assert gap > arb("1e-8")
    err = arb(0)
    for z, next_z in zip(nodes, nodes[1:] + nodes[:1]):
        x = z.real * 2
        val = acb(a(x) / (2 * dp(x)), b(x) / (4 * z.imag * dp(x)))
        err = max(err, abs(val - next_z).abs_upper())
    print("generator", gen_GL(), "gap", gap.str(8), "error", err.str(8))
    assert err < arb("1e-800")


class Multi:
    def __init__(self, v):
        self.v = v

    def __add__(self, y):
        return Multi([a + b for a, b in zip(self.v, y.v)])

    def __sub__(self, y):
        return Multi([a - b for a, b in zip(self.v, y.v)])

    def __mul__(self, y):
        if type(y) is not Multi:
            return Multi([a * y for a in self.v])
        z = [fmpz_poly() for _ in rad]
        for i, a in enumerate(self.v):
            for j, b in enumerate(y.v):
                z[i ^ j] += a * b * gcd(rad[i], rad[j])
        return Multi(z)

    def rev(self, n):
        return Multi([fmpz_poly([a[k] for k in range(n, -1, -1)]) for a in self.v])

    def trunc(self, n):
        return Multi([a.truncate(n) for a in self.v])

    def iszero(self):
        return all(a.is_zero() for a in self.v)


def read4(t):
    _validate_poly_entry(t, "read4")
    assert 4 % t["denom"] == 0
    return Multi(
        [fmpz_poly(list(col)) * (4 // t["denom"]) for col in zip(*t["coeffs"])]
    )


def inverse():
    h = P.rev(88)
    t = one
    e = 4
    n = 1
    while n < 96:
        n *= 2
        t = (t * (one * (2 * e) - h * t)).trunc(n)
        e = e**2
    assert (h * t).trunc(n).v == (one * e).v
    return t, e


def divides(A):
    assert all(t.degree() <= 183 for t in A.v)
    q = (A.rev(183) * inv).trunc(96).rev(95)
    return (A * e - q * P).iszero()


one = Multi([fmpz_poly([1])] + [fmpz_poly()] * 7)
D = fmpz_poly([0, 0, 4, 0, -1])


def init_seed():
    global P, dP, inv, e
    P = read4(poly("seed_trace88"))
    dP = Multi([a.derivative() for a in P.v])
    inv, e = inverse()
    p = readpoly("seed_trace88")
    assert (
        len(p) == 89 and p[-1] == [1] + [0] * 7 and all(check_integer(row) for row in p)
    )
    report["irreducible"] = [check_irred(p), check_irred(phase(p))]
    assert gen_GL() == (1, 3)
    labels = {l: j for j, u in enumerate(cycle()) for l in orbit(23, *u)}
    assert len(labels) == 528
    for (x, y), j in labels.items():
        assert labels[-x % 23, -y % 23] == (j + 88) % 176
        assert labels[(x - 3 * y) % 23, (3 * x - 2 * y) % 23] == (j + 1) % 176
    check()


def reciprocity(key):
    spec = _load_json_gz("tower_" + key + ".json.gz")
    m = _require_int(spec["degree"], f"tower_{key}.degree", min_value=1)
    assert m == math.prod(shape(key)) and len(spec["entries"]) == 2 * m
    c = list(map(read4, spec["entries"]))
    U = c[::2] + [dP * 2]
    V = c[1::2] + [one * 0]
    assert divides(U[0] * U[0] * D + V[0] * V[0] - dP * dP * (4 * D))
    for j in range(1, m // 2 + 1):
        k = m - j
        assert divides((U[0] * U[k] - dP * U[j] * 2) * D + V[0] * V[k])
        assert divides(V[0] * U[k] - U[0] * V[k] - dP * V[j] * 2)
    print(key, m, "passed")


def seedcheck():
    ctx.dps = 1510
    info = _load_json_gz("seed_table.json.gz")
    T = list(map(read4, info["entries"]))
    A = T[:88]
    B = T[88:176]
    C = [dP * 2] + T[176:]
    D0 = fmpz_poly([4, 0, -1])
    for a, b in zip(A, B):
        assert divides((a * a - dP * dP * 4) * D0 + b * b)
    for j in range(1, 12):
        assert divides(C[1] * C[j] - dP * (C[j - 1] + C[min(11, j + 1)]))
    assert not divides(C[1] - dP * 2)
    assert 24 + 528 == 23 * 24
    print("exact units and cosines verified")
    Z = observations()
    w = roots(23)
    im = min(abs(z.imag).abs_lower() for z in Z)
    Cvals = [2 * z.real for z in w[1:12]]
    gap = min(abs(x - y).abs_lower() for i, x in enumerate(Cvals) for y in Cvals[:i])
    assert im > arb("0.0844332924679") and gap > arb("0.1469492890617")
    report["seed"] = {"min_abs_imag": im.str(22), "min_cosine_gap": gap.str(22)}
    p = arb_poly(embeds(readpoly("seed_trace88"))[0])
    dp = p.derivative()
    r = arb("1e-1040")
    X = []
    for t in Z[:88]:
        x = 2 * t.real
        assert p(x - r) * p(x + r) < 0
        X.append(arb(x, r))
    assert min(abs(x - y).abs_lower() for i, x in enumerate(X) for y in X[:i]) > arb(
        "1e-8"
    )
    W = arb_mat([[x**k for k in range(88)] for x in X])
    R = [arb(t).sqrt() for t in rad]
    E = arb_mat(
        [
            [sum(c * b for c, b in zip(row, R)) / t["denom"] for row in t["coeffs"]]
            for t in info["entries"]
        ]
    )
    M = W * E.transpose()
    err = arb(0)
    for i, x in enumerate(X):
        b = (4 - x * x).sqrt() * (1 if Z[i].imag > 0 else -1)
        for j in range(88):
            val = acb(M[i, j], M[i, j + 88] / b) / (2 * dp(x))
            err = max(err, abs(val - Z[i + j]).abs_upper())
        for k in range(1, 12):
            err = max(
                err,
                abs(
                    M[i, 175 + k] / dp(x) - 2 * w[(k * pow(7, i, 23)) % 23].real
                ).abs_upper(),
            )
    print("table error", err.str(8))
    assert err < arb("3e-996")
    report["seed"]["match"] = err.str(14)
    lab = {l: j for j, u in enumerate(cycle()) for l in orbit(23, *u)}
    assert len(lab) == 528
    # sqrt(24) = 2 sqrt(6).
    s = Multi([fmpz_poly([2 if j == 3 else 0]) for j in range(8)])

    def pair(l):
        if l == (0, 0):
            return dP * s * 2, one * 0
        j = lab[l]
        return A[j % 88], B[j % 88] * (1 if j < 88 else -1)

    # Twist exponent includes division by 2. Each unordered pair contributes its cosine.
    G = [one * 0 for _ in range(12)]
    H = [one * 0 for _ in range(12)]
    for i, j in pairs(range(23), repeat=2):
        u = (i, j)
        v = ((1 - i) % 23, -j % 23)
        if u > v:
            continue
        a, b = pair(u)
        c, d = pair(v)
        k = (12 * j) % 23
        k = min(k, 23 - k)
        h = 1 if u == v else 2
        G[k] = G[k] + (a * c * D0 - b * d) * h
        H[k] = H[k] + (a * d + b * c) * h
    print("built twisted sums")
    # Numerators (G/D0 + i H/sqrt(D0)) / (2dP)^2, cosine C / (2dP)
    g = sum([a * c for a, c in zip(G, C)], one * 0) - A[0] * s * dP * dP * (92 * D0)
    h = sum([a * c for a, c in zip(H, C)], one * 0) - B[0] * s * dP * dP * 92

    def longdiv(t):
        assert all(a.degree() < 272 for a in t.v)
        q = (t.rev(271) * inv).trunc(96).rev(183)
        return divides(t * e - q * P)

    print("degrees", max(a.degree() for a in g.v), max(a.degree() for a in h.v))
    assert longdiv(g) and longdiv(h)
    print("exact twisted convolution verified")


def zero_mod(t):
    # Peel high powers in blocks. inv is the exact scaled inverse of reversed P mod X^128.
    degree = max(a.degree() for a in t.v)
    while degree > 183:
        q = (t.rev(degree) * inv).trunc(96).rev(degree - 88)
        t = t * e - q * P
        nxt = max(a.degree() for a in t.v)
        assert nxt <= degree - 96
        degree = nxt
    return divides(t)


def shifts():
    cyc = file("cycle")["entries"]
    assert len(cyc) == 89
    powers = [dP] + list(map(read4, cyc[:87]))
    bc = read4(cyc[-1])
    entries = list(map(read4, file("seed_table")["entries"]))
    assert len(entries) == 187
    A, B, C = entries[:88], entries[88:176], entries[176:]
    delta = fmpz_poly([4, 0, -1])
    assert divides(A[0] - dP * fmpz_poly([0, 1])) and divides(B[0] - dP * delta)
    rows = entries + [dP]
    assert all(t.degree() < 88 for v in rows + powers for t in v.v)

    def matrix8(seq):
        return [
            fmpz_mat([[r.v[i][k] for k in range(88)] for r in seq]) for i in range(8)
        ]

    L, H = matrix8(rows), matrix8(powers)
    data = [
        sum(
            (L[i] * H[i ^ j] * gcd(rad[i], rad[i ^ j]) for i in range(8)),
            fmpz_mat(len(rows), 88),
        )
        for j in range(8)
    ]
    # vals[r] represents dP(X) times rows[r](sigma(X)).
    vals = [
        Multi([fmpz_poly([t[r, k] for k in range(88)]) for t in data])
        for r in range(len(rows))
    ]
    scale = dP * dP * delta
    for j in range(88):
        assert divides(vals[j] * dP - vals[-1] * A[(j + 1) % 88])
        sgn = 1 if j < 87 else -1
        assert zero_mod(vals[88 + j] * scale - B[(j + 1) % 88] * bc * vals[-1] * sgn), j
    for k in range(1, 12):
        s = min(7 * k % 23, -7 * k % 23)
        assert divides(vals[175 + k] * dP - C[s - 1] * vals[-1]), k
    report["shifts"] = dict(A=88, B=88, C=11)


def spectra():
    ctx.dps = 970
    w = roots(23)
    rows = readpoly("seed_trace88")
    data = embeds(rows)
    info = {}
    phases = {}
    for letter, m in [("a", 5), ("c", 3), ("d", 6), ("e", 0)]:
        s = []
        for line in open("sicfiducial_23" + letter + ".txt"):
            a, b = re.findall(r"[+-]\.\d+e[+-]\d+", line)
            s.append(acb(arb(a), arb(b)))
        t = table(s)
        realvals = sorted(2 * sign(m, 3) * z.real for l, z in t.items() if l != (0, 0))
        P = arb_poly(data[m])
        r = arb("1e-31")
        for k in range(0, 528, 6):
            x = arb(realvals[k].mid().str(60, radius=False))
            assert realvals[k + 5] - x < arb("1e-34")
            assert -2 + r < x < 2 - r
            if k > 0:
                assert x - realvals[k - 6] > 2 * r
            assert P(x - r) * P(x + r) < 0
        info[letter] = dict(
            mask=m,
            trace_centers=[t.mid().str(60, radius=False) for t in realvals[::6]],
            radius="1e-31",
            gap=min(realvals[k] - realvals[k - 6] for k in range(6, 528, 6)).str(8),
        )
        phases[letter] = []
        for x in info[letter]["trace_centers"]:
            a = sign(m, 3) * arb(arb(x), r) / 2
            b = (1 - a * a).sqrt()
            phases[letter].extend([acb(a, b), acb(a, -b)])
    # A displacement contributes a 23rd root of unity. Include conjugation.
    with ctx.workdps(85):
        w = roots(23)
        for j, x in enumerate("acde"):
            for y in "acde"[:j]:
                lower = min(
                    abs(u * t - v).abs_lower()
                    for u in phases[x]
                    for t in w
                    for v in phases[y]
                )
                assert lower > arb("1e-9")
                report.setdefault("orbit_separation", {})[x + y] = lower.str(14)
    for m in (1, 2, 4, 7):
        assert any(
            abs(t) > arb(2) ** 88 * math.comb(88, k) for k, t in enumerate(data[m])
        )
    report["spectra"] = info


def isolate(data):
    nodes, _, _ = get_nodes()
    P = arb_poly(embeds(readpoly("seed_trace88"))[0])
    rad0 = arb("1e-1490")
    assert min(abs(x - y) for i, x in enumerate(nodes) for y in nodes[:i]) > 2 * rad0
    assert all(P(x - rad0) * P(x + rad0) < 0 for x in nodes)
    X = [arb(x, rad0) for x in nodes]
    df = P.derivative()
    den = [df(x) for x in X]
    A = [(2 - x * x) / 2 for x in X]
    B = [
        (1 - t * t).sqrt() * (1 if d["00"][0].imag > 0 else -1) for d, t in zip(data, A)
    ]
    assert all(
        abs(acb(a, b) - d["00"][0]) < arb("1e-1400") for a, b, d in zip(A, B, data)
    )
    return X, den, B


def certify(key, data, X, den, B):
    spec = _load_json_gz("tower_" + key + ".json.gz")
    assert spec["radicals"] == rad
    m = _require_int(spec["degree"], f"tower_{key}.degree", min_value=1)
    assert len(spec["entries"]) == 2 * m
    W = arb_mat([[x**k for k in range(88)] for x in X])
    C = []
    R = [arb(r).sqrt() for r in rad]
    for entry in spec["entries"]:
        _validate_poly_entry(entry, f"tower_{key}.entry")
        C.append(
            [
                sum(c * b for c, b in zip(row, R)) / entry["denom"]
                for row in entry["coeffs"]
            ]
        )
    values = W * arb_mat(C).transpose()
    radius = arb("1e-640")
    err = arb(0)
    sep = arb(2)
    lower = arb(1)
    for i, d in enumerate(data):
        observed = d[key]
        assert len(observed) == m
        coeff = acb_poly.from_roots(observed)
        # Exact relative coefficient at the enclosed algebraic root.
        z = [
            acb(
                values[i, 2 * j] / (2 * den[i]),
                values[i, 2 * j + 1] / (4 * den[i] * B[i]),
            )
            for j in range(m)
        ]
        delta = sum(abs(z[j] - coeff[j]).abs_upper() for j in range(m)) * 2**m
        err = max(err, delta)
        for j, t in enumerate(observed):
            assert abs(t) + radius < 2
            prod = radius
            for k, y in enumerate(observed):
                if j != k:
                    gap = abs(t - y).abs_lower()
                    assert gap > 2 * radius
                    prod *= gap - radius
                    sep = min(sep, gap)
            assert delta < prod
            lower = min(lower, prod.abs_lower())
    return dict(
        degree=m,
        disks=88 * m,
        perturbation_upper=err.str(9),
        boundary_lower=lower.str(9),
        gap=sep.str(8) if m > 1 else None,
    )


def rouche():
    ctx.dps = 1860
    data = load_obs()
    assert len(data) == 88
    X, den, B = isolate(data)
    out = {}
    for k in keys:
        reciprocity(k)
        item = certify(k, data, X, den, B)
        assert arb(item["perturbation_upper"]) * 10**740 < arb(item["boundary_lower"])
        out[k] = item
    report["rouche"] = out


def poly(name):
    return _validate_poly_entry(_load_json(R / (name + ".json")), name)


def file(name):
    obj = _load_json_gz(R / (name + ".json.gz"))
    if isinstance(obj, dict) and isinstance(obj.get("entries"), list):
        for entry in obj["entries"]:
            _validate_poly_entry(entry, f"{name}.entry")
    return obj


def evals(m):
    return [sign(k, m) * arb(r).sqrt() for k, r in enumerate(rad)]


def embed(t, m):
    b = evals(m)
    return [sum(i * y for i, y in zip(row, b)) / t["denom"] for row in t["coeffs"]]


def allentries():
    return sum([file("tower_" + k)["entries"] for k in keys], [])


def maxabs(seq):
    return max(abs(x).abs_upper() for x in seq)


def make(m, entries, dps, run=True):
    ctx.dps = dps
    p = arb_poly(embed(poly("seed_trace88"), m))
    dp = p.derivative()
    # coarse isolators, then interval-checked sign changes at full precision
    ctx.dps = 850
    X = acb_poly(p.coeffs()).roots(tol=arb("1e-200"), maxprec=5000)
    assert len(X) == 88
    X = [x.real.mid() for x in X]
    ctx.dps = dps
    r = arb("1e-" + str(dps - 450))
    for j in range(5):
        X = [(x - p(x) / dp(x)).mid() for x in X]
    assert all(p(x - r) * p(x + r) < 0 for x in X)
    assert min(abs(x - y).abs_lower() for i, x in enumerate(X) for y in X[:i]) > 2 * r
    X = [arb(x, r) for x in X]
    assert all(
        abs(x) > 0 and ((abs(x) < 2) if m.bit_count() % 2 == 0 else (abs(x) > 2))
        for x in X
    )
    dpv = [dp(x) for x in X]
    c = arb_poly(embed(file("seed_table")["entries"][176], m))
    Y = [c(x) / d for x, d in zip(X, dpv)]
    C = [2 * acb(arb(2 * k) / 23).exp_pi_i().real for k in range(1, 12)]
    assert min(abs(x - y).abs_lower() for i, x in enumerate(C) for y in C[:i]) > arb(
        "0.01"
    )
    idx = [[i for i, y in enumerate(Y) if abs(y - t) < arb("1e-30")] for t in C]
    assert all(len(ii) == 8 for ii in idx)
    G = [(abs(x * x - 4)).sqrt() * x for x in X]
    den = [math.prod((8 * dpv[i] * G[i]) ** 2 for i in ii).abs_upper() for ii in idx]
    W = arb_mat([[x**k for k in range(88)] for x in X])
    A = arb_mat([embed(e, m) for e in entries])
    vals = (A * W.transpose()).tolist()
    R = [1 / (2 * d) for d in dpv]
    S = [1 / g for g in G]
    real = m.bit_count() % 2 == 1
    out = []
    direct = [[] for _ in range(4)]
    for h, (u, v) in enumerate(zip(vals[::2], vals[1::2])):
        a = [x * r for x, r in zip(u, R)]
        b = [x * r * s for x, r, s in zip(v, R, S)]
        if h < 10:
            ix = 0 if h == 0 else (h - 1) // 3 + 1
            direct[ix].append((a, b))
        for ii in idx:
            f = math.prod(
                arb_poly([a[i] ** 2 + (-1 if real else 1) * b[i] ** 2, -2 * a[i], 1])
                for i in ii
            )
            out.append(f.coeffs()[:16])
    print(
        "m",
        m,
        dps,
        "den",
        max(den).str(4),
        "max",
        maxabs(v for row in out for v in row).str(4),
        "rad",
        max(v.rad() for row in out for v in row).str(4),
        flush=True,
    )
    if not run:
        return
    # direct phase polynomial norm down to L
    for ix, rows in enumerate(direct):

        def part(i):
            a = arb_poly([row[0][i] for row in rows] + [1])
            b = arb_poly([row[1][i] for row in rows])
            return a * a + (-1 if real else 1) * b * b

        N = math.prod(part(i) for i in range(88))
        tar = poly(names[ix])
        d = tar["denom"]
        U = arb_poly(embed(tar, m))
        V = arb_poly()
        for k, x in enumerate(U.coeffs()):
            V += arb_poly([1, 0, 1]) ** k * arb_poly([0, 1]) ** (U.degree() - k) * x
        err = maxabs((N - V).coeffs() or [arb(0)])
        print("direct", names[ix], err.str(4), flush=True)
        assert err < arb("1e-12")
        report.setdefault("direct", {}).setdefault(names[ix], []).append(err.str(12))
    return out, den


def integrality():
    E = allentries()
    assert len(E) == 440
    assert all(4 % e["denom"] == 0 and len(e["coeffs"]) == 88 for e in E)
    for n in names:
        t = poly(n)
        assert all(
            check_integer([Fraction(x, t["denom"]) for x in r]) for r in t["coeffs"]
        )
    data = [
        make(m, E, prec)
        for m, prec in enumerate([1580, 2290, 3860, 1580, 2140, 1580, 1580, 2300])
    ]
    ctx.dps = 3330
    bound = math.prod(max(den) for out, den in data)
    print("common norm bound", bound.str(6))
    eps = arb("1e-930")
    assert 22 * sum(arb(r).sqrt() for r in rad) / 4 < 200
    norm = ((200 * eps) ** 8 * bound) ** 11
    assert norm < 1
    report["fiber"] = {"denominator_product": bound.str(16), "norm": norm.str(16)}
    C = [2 * acb(arb(2 * k) / 23).exp_pi_i().real for k in range(1, 12)]
    Dual = arb_mat(
        [
            [(C[min(j * k % 23, -j * k % 23) - 1] - 2) / 23 for j in range(1, 12)]
            for k in range(1, 12)
        ]
    )
    W = arb_mat(
        [
            [sign(j, m) / (2 * arb(r).sqrt()) for m in range(8)]
            for j, r in enumerate(rad)
        ]
    )
    # columns over L and real 23-cyclotomic field, with common divisor 4
    passed = 0
    for k in range(220):
        coeff = Dual * arb_mat(
            [sum([out[11 * k + j] for out, _ in data], []) for j in range(11)]
        )
        A = W * arb_mat(
            [
                [coeff[i, 16 * m + l] for i in range(11) for l in range(16)]
                for m in range(8)
            ]
        )
        for col in A.transpose().tolist():
            q = []
            for x in col:
                n = (x.mid() + arb("0.5")).floor().unique_fmpz()
                assert n is not None and abs(x - n) < eps, (
                    k,
                    x.str(12),
                    x.rad().str(5),
                )
                q.append(Fraction(int(n), 4))
            assert check_integer(q)
            passed += 1
        if k % 20 == 19:
            print("passed", k + 1, passed, flush=True)
    assert passed == 38720
    report["fiber"]["vectors"] = passed


def F(x, y, n=21):
    return (-y % n, (x - y) % n)


def g(x, y):
    for _ in range(3):
        x, y = (x - 3 * y) % 23, (3 * x - 2 * y) % 23
    return x, y


def axes():
    x, y = 1, 0
    for _ in range(176):
        yield x, y
        x, y = g(x, y)
    assert (x, y) == (1, 0)


def o(i, j, a, b, c, d, e):
    x, y = [(0, 0), (1, 2), (1, 0)][i]
    for _ in range(a):
        x, y = F(x, y, 3)
    l = 2**b * (-1) ** d if j in (1, 3) else 0
    r = 2**c * (-1) ** e if j in (2, 3) else 0
    return ((7 * x + 15 * (l + r)) % 21, (7 * y - 15 * (2 * l + 4 * r)) % 21)


def shape(key):
    i, j = map(int, key)
    return [
        3 if i == 2 else 1,
        3 if j in (1, 3) else 1,
        3 if j in (2, 3) else 1,
        2 if i and j in (1, 3) or not i and j == 3 else 1,
        2 if i and j in (2, 3) else 1,
    ]


def offsets(key):
    return [o(*map(int, key), *l) for l in pairs(*(range(n) for n in shape(key)))]


def getdata():
    data = load_obs()
    labels = ax()
    L = {}
    for u, row in zip(labels, data):
        p, q = [a % 23 for a in u]
        for h in range(3):
            L[p, q] = row, h, 1
            L[-p % 23, -q % 23] = row, h, -1
            p, q = F(p, q, 23)
    assert len(L) == 528
    tt = types()

    def readrow(key):
        idx = {
            t: i
            for i, v in enumerate(tt[tuple(map(int, key))])
            for t in [v, (-v[0] % 21, -v[1] % 21)]
        }

        def at(row, h, s):
            def atoffset(v):
                for _ in range((-h) % 3):
                    v = F(*v)
                z = row[key][idx[v]]
                return z if s == 1 else z.conjugate()

            return [atoffset(v) for v in offsets(key)]

        return [at(*L[l]) for l in axes()]

    return readrow


def sub():
    items = _load_json(R2 / "sub.json")
    if not isinstance(items, list):
        raise ValueError("sub.json must be a list")
    for idx, item in enumerate(items):
        _validate_poly_entry(item, f"sub[{idx}]")
        if not isinstance(item.get("nodes"), list):
            raise ValueError(f"sub[{idx}].nodes must be a list")
        for node in item["nodes"]:
            _parse_arb(node)
    return items


def small(m):
    arr = []
    for j, l in enumerate(sub()):
        n = len(l["nodes"])
        a = embed(l, m)
        p = acb_poly(a[:n] + [1])
        v = p.roots(tol=arb("1e-" + str(ctx.dps - 90)), maxprec=ctx.prec * 2)
        if m == 0:
            v = [
                next(z for z in v if abs(z - _parse_arb(t)) < arb("1e-60")) for t in l["nodes"]
            ]
        if n == 3:
            if abs((v[0] - v[1]) * (v[1] - v[2]) * (v[2] - v[0]) - a[-1]) > arb(
                "1e-40"
            ):
                v[1], v[2] = v[2], v[1]
            assert abs((v[0] - v[1]) * (v[1] - v[2]) * (v[2] - v[0]) - a[-1]) < arb(
                "1e-40"
            )
        arr.append(v)
    return arr


def red(t, w, p):
    return [
        sum(a * b for a, b in zip(row, w)) * pow(t["denom"], -1, p) % p
        for row in t["coeffs"]
    ]


def frob(t, w, p):
    n = len(t["nodes"])
    v = red(t, w, p)
    f = nmod_poly(v[:n] + [1], p)
    if (
        not f.discriminant()
        if hasattr(f, "discriminant")
        else f.gcd(f.derivative()).degree() > 0
    ):
        return None
    if len(f.roots()) == n:
        return 0
    if n == 2:
        return 1
    x = nmod_poly([0, 1], p)
    y = x.pow_mod(p, f)
    z = y.pow_mod(p, f)
    d = ((x - y) * (y - z) * (z - x)) % f
    if d == nmod_poly([v[-1]], p):
        return 1
    assert d == nmod_poly([-v[-1] % p], p)
    return 2


def factors(key, jets):
    V = [v for n, v in zip(shape(key), jets) if n > 1]
    if key == "03":
        a, b = jets[-2:]
        d = (a[0] - a[1]) * (b[0] - b[1])
        V[-1] = [d, -d]
    return V


def split(key):
    return {"03": 2, "21": 2, "22": 2, "23": 3, "13": 2}.get(key, 0)


def kron(A, B):
    return [[a * b for a in row for b in v] for row in A for v in B]


def matrix(V, back):
    H = [[arb(1)]]
    for v in V:
        assert all(z.imag.contains(0) for z in v)
        v = [z.real for z in v]
        rows = []
        for k, x in enumerate(v):
            f = arb_poly.from_roots(v[:k] + v[k + 1 :])
            rows.append(f.coeffs() if back else [x**i / f(x) for i in range(len(v))])
        H = kron(H, rows)
    return arb_mat(H)


def seedrows():
    data = seed_data()
    Z = {l: z for u, z in data.items() for l in orbit(23, *u)}
    Z.update({(-a % 23, -b % 23): z.conjugate() for (a, b), z in list(Z.items())})
    return [Z[transform(x * 11 % 23, y * 11 % 23)] for x, y in axes()]


def checkprimes():
    candidates = _load_json(R2 / "primes.json")
    selected = [candidates[i] for i in [0, 1, 2]]
    cols = []
    for p, w, h, b in selected:
        _require_int(p, "prime", min_value=24)
        for val in w:
            _require_int(val, "prime.w")
        for val in h:
            _require_int(val, "prime.h")
        assert sy.isprime(p) and p > 23 and w[0] == 1
        assert all(
            w[i] * w[j] % p == w[i ^ j] * gcd(rad[i], rad[j]) % p
            for i, j in product(range(8), repeat=2)
        )
        f = nmod_poly(red(poly("seed_trace88"), w, p), p)
        assert f.degree() == 88 and len(f.roots()) == 88
        assert all(
            pow((int(x) ** 2 - 4) % p, (p - 1) // 2, p) == 1 for x, _ in f.roots()
        )
        for l, k in zip(sub(), h):
            v = red(l, w, p)
            n = len(l["nodes"])
            q = nmod_poly(v[:n] + [1], p)
            assert q.gcd(q.derivative()).degree() == 0
            assert len(q.roots()) == (0 if k else n)
            assert frob(l, w, p) == k
        print("Frobenius", p, [w[i] for i in (1, 2, 4)], h)
        cols.append(h)
        report.setdefault("frobenius", []).append([p, w, h])
    assert int(sy.Matrix([v[:3] for v in cols]).det()) % 3
    assert int(sy.Matrix([v[3:] for v in cols[:2]]).det()) % 2


def checksmall():
    for t in sub():
        assert all(
            check_integer([Fraction(x, t["denom"]) for x in row]) for row in t["coeffs"]
        )
    for t in sub()[:3]:
        a, b, c, d = t["coeffs"]

        def mul(*args):
            v = [1] + [0] * 7
            for u in args:
                v = [
                    sum(v[i] * u[j ^ i] * gcd(rad[i], rad[i ^ j]) for i in range(8))
                    for j in range(8)
                ]
            return v

        e = t["denom"]
        assert all(
            x - 4 * e * y - 4 * z - 27 * e * e * s + 18 * e * h - e * e * q == 0
            for x, y, z, s, h, q in zip(
                mul(c, c, b, b),
                mul(b, b, b),
                mul(c, c, c, a),
                mul(a, a),
                mul(a, b, c),
                mul(d, d),
            )
        )
    print("integral generators, square cubic discriminants")


def checkroots():
    ctx.dps = 470
    for m in range(8):
        J = small(m)
        for t, V in zip(sub(), J):
            n = len(V)
            p = arb_poly(embed(t, m)[:n] + [1])
            # realness also follows from disjoint conjugation-invariant real projections
            assert len(V) == n and all(abs(v.imag) < arb("1e-310") for v in V)
            assert min(
                abs(x.real - y.real).abs_lower() for i, x in enumerate(V) for y in V[:i]
            ) > arb("1e-8")
            assert all(
                p(v.real - arb("1e-200")) * p(v.real + arb("1e-200")) < 0 for v in V
            )
            if m == 0:
                assert all(
                    abs(x - _parse_arb(y)) < arb("1e-160") for x, y in zip(V, t["nodes"])
                )
        for ix in [1, 3]:
            t = _validate_poly_entry(_load_json(R2 / ("cos" + str(ix) + ".json")), f"cos{ix}")
            assert t["denom"] == 4
            V = J[ix : ix + 2]
            M = matrix(V, False)
            u = (M * arb_mat([[x] for x in embed(t, m)])).tolist()
            f = arb_poly([-1, -2, 1, 1] if ix == 1 else [-21, 0, 1])
            B = abs(4 * disc(V)).abs_upper()
            res = maxabs(f(x[0]) for x in u) * B ** f.degree()
            assert res < arb("1e-40")
            report.setdefault("characters", {}).setdefault(str(ix), []).append(
                res.str(12)
            )
            if m == 0:
                for k, (z,) in enumerate(u):
                    i, j = divmod(k, len(V[0]))
                    y = (
                        2 * acb(arb(2 * pow(2, i + j, 7)) / 7).exp_pi_i().real
                        if ix == 1
                        else arb(21).sqrt() * (-1) ** (i + j)
                    )
                    assert abs(z - y) < arb("1e-200")
    print("all real generators and cyclotomic actions proved")


def checkaction():
    A = list(axes())
    assert len(set(A)) == 176
    assert A[88:] == [(-x % 23, -y % 23) for x, y in A[:88]]
    assert len({v for u in A for v in orbit(23, *u)}) == 528
    assert pow(7, 3, 23) == (g(1, 0)[0] * g(0, 1)[1] - g(1, 0)[1] * g(0, 1)[0]) % 23
    assert all(g(*F(x, y, 23)) == F(*g(x, y), 23) for x, y in A)
    assert F(1, 2, 3) == (1, 2) and F(1, -2, 7) == (2, 3) and F(1, -4, 7) == (4, 5)
    for key in keys:
        i, j = map(int, key)
        sh = shape(key)

        def canon(t):
            return min(t, tuple(-x % 21 for x in t))

        B = {canon(o(i, j, *a)): a for a in product(*(range(n) for n in sh))}
        assert len(B) == math.prod(sh)
        for a in product(range(3), range(3), range(3), range(2), range(2)):
            w = [x % n for x, n in zip(a, sh)]
            if key == "03":
                w[3] = a[3] ^ a[4]
            assert B[canon(o(i, j, *a))] == tuple(w)
    print("offset action consistent")


def disc(V):
    return math.prod(
        math.prod((x - y) ** 2 for i, x in enumerate(v) for y in v[:i]) for v in V
    )


def context(m, prec):
    ctx.dps = prec
    p = arb_poly(embed(poly("seed_trace88"), m))
    dp = p.derivative()
    if m == 0:
        Z = seedrows()
        X = [2 * z.real for z in Z[:88]]
        sg = [1 if z.imag > 0 else -1 for z in Z[:88]]
        assert len(Z) == 176
        lab = {l: j for j, u in enumerate(cycle()) for l in orbit(23, *u)}
        assert [lab[transform(11 * x % 23, 11 * y % 23)] for x, y in axes()] == [
            (5 + 3 * i) % 176 for i in range(176)
        ]
    else:
        ctx.dps = 840
        X = [
            z.real.mid()
            for z in acb_poly(p.coeffs()).roots(tol=arb("1e-190"), maxprec=5000)
        ]
        ctx.dps = prec
        sg = [1] * 88
    for _ in range(5):
        X = [(x - p(x) / dp(x)).mid() for x in X]
    r = arb("1e-" + str(prec - 380))
    assert len(X) == 88 and all(p(x - r) * p(x + r) < 0 for x in X)
    assert min(abs(x - y).abs_lower() for i, x in enumerate(X) for y in X[:i]) > 2 * r
    X = [arb(x, r) for x in X]
    assert maxabs(X) < 1000
    report.setdefault("axis_trace_bound", []).append(maxabs(X).str(14))
    real = m.bit_count() % 2 == 1
    assert all((abs(x) > 2 if real else abs(x) < 2) and abs(x) > 0 for x in X)
    G = [(abs(x * x - 4)).sqrt() * j for x, j in zip(X, sg)]
    if not real:
        G = [acb(0, g) for g in G]
    if m == 0:
        exact = [(x + g) / 2 for x, g in zip(X, G)]
        exact += [z.conjugate() for z in exact]
        assert maxabs(z - u for z, u in zip(exact, Z, strict=True)) < arb("1e-1200")
        obs = observations()
        assert maxabs(z - obs[(5 + 3 * i) % 176] for i, z in enumerate(exact)) < arb(
            "1e-1000"
        )
        assert min(
            abs(x - y).abs_lower() for i, x in enumerate(exact) for y in exact[:i]
        ) > arb("1e-8")
    R = [1 / (2 * dp(x)) for x in X]
    S = [1 / (x * g) for x, g in zip(X, G)]
    W = arb_mat([[x**i for i in range(88)] for x in X])
    jets = small(m)
    return W, R, S, jets


def evaluate(m, ct, key, obs=None):
    W, R, S, jets = ct
    spec = _load_json_gz(R2 / ("lift_" + key + ".json.gz"))
    for block in spec:
        for entry in block:
            _validate_poly_entry(entry, f"lift_{key}.entry")
    base = file("tower_" + key)["entries"]
    assert len(spec) == 1 + bool(split(key))
    V = factors(key, jets)
    d = math.prod(map(len, V))
    assert all(len(L) == len(base) == 2 * d for L in spec)
    allE = sum(spec + [base], [])
    assert all(4 % e["denom"] == 0 and len(e["coeffs"]) == 88 for e in allE)
    U = (W * arb_mat([embed(e, m) for e in allE]).transpose()).tolist()
    dd = abs(acb(disc(V))).abs_upper()

    def denomin(i):
        return abs(4 / (R[i] * S[i])).abs_upper() * dd

    n = split(key)
    h = math.prod(map(len, V[-n:])) if n else 1
    l = d // h

    def mult(B, mat):
        vals = (acb_mat(B) * acb_mat(mat.transpose())).tolist()
        return vals

    M = matrix(V, False)
    N = matrix(V[:-n], False) if n else None
    bnd = [arb(1), arb(1)]
    height = arb(0)
    match = arb(0)
    if m == 0:
        target = obs(key)
    for sgn in [1, -1]:
        rows = [
            [(a + b * t * sgn) * r for a, b in zip(u[::2], u[1::2])]
            for u, r, t in zip(U, R, S)
        ]
        vals = mult([u[:d] for u in rows], M)
        if n:
            parts = mult(
                [u[d + j * l : d + (j + 1) * l] for u in rows for j in range(h)], N
            )
        for i, (u, v) in enumerate(zip(rows, vals)):
            height = max(height, maxabs(v))
            if m == 0:
                match = max(
                    match,
                    maxabs(
                        x - y
                        for x, y in zip(
                            v, target[i + (0 if sgn == 1 else 88)], strict=True
                        )
                    ),
                )
            if n:
                a = [
                    acb_poly([parts[i * h + j][k] for j in range(h)] + [1])
                    for k in range(l)
                ]
                err = maxabs(
                    z
                    for k, q in enumerate(a)
                    for z in (acb_poly.from_roots(v[k * h : k * h + h]) - q).coeffs()
                    + [acb(0)]
                )
                bnd[0] *= err * denomin(i) ** h
                B = math.prod(a)
            else:
                B = acb_poly.from_roots(v)
            err = maxabs((B - acb_poly(u[-d:] + [1])).coeffs() + [acb(0)])
            bnd[1] *= err * denomin(i) ** l
    print(
        "row",
        m,
        key,
        "h",
        h,
        "ht",
        height.str(4),
        "obs",
        match.str(4),
        "norms",
        *[t.str(4) for t in bnd],
        flush=True,
    )
    if m == 0:
        assert match < arb("1e-1100")
        report.setdefault("physical_match", {})[key] = match.str(14)
    return bnd, height


def lifts(work=keys, prec=1980):
    totals = {k: [arb(1), arb(1)] for k in work}
    for m in range(8):
        ct = context(m, prec)
        obs = getdata() if m == 0 else None
        for key in work:
            bnd, height = evaluate(m, ct, key, obs)
            assert height < arb("1e12")
            report.setdefault("heights", {}).setdefault(key, []).append(height.str(12))
            for j in range(2):
                totals[key][j] *= bnd[j]
    for key, (a, b) in totals.items():
        print("total", key, a.str(6), b.str(6))
        assert (not split(key) or a < 1) and b < 1
        report.setdefault("lift", {})[key] = dict(
            inner=a.str(16) if split(key) else None, full=b.str(16)
        )
    print("PASSED")


def coverage():
    ctx.dps = 1030
    Z = seedrows()
    obs = getdata()
    entries = {}
    for key in keys + ["00"]:
        offs = offsets(key)
        n = math.prod(shape(key))
        assert len(set(offs)) == n
        table = obs(key) if key != "00" else [[-z * z] for z in Z]
        for xy, row in zip(axes(), table, strict=True):
            assert maxabs(abs(z) - 1 for z in row) < arb("1e-980")
            if len(row) > 1:
                assert min(
                    abs(z - y).abs_lower() for i, z in enumerate(row) for y in row[:i]
                ) > arb("1e-6")
            for off, z in zip(offs, row, strict=True):
                assert (typ3(*off), typ7(*off)) == tuple(map(int, key))
                x, y = xy
                a, b = off
                for _ in range(3):
                    for s in [1, -1] if key != "00" else [1]:
                        u = (
                            (21 * (11 * x % 23) + 23 * s * a) % 483,
                            (21 * (11 * y % 23) + 23 * s * b) % 483,
                        )
                        assert u not in entries
                        entries[u] = z
                    x, y = F(x, y, 23)
                    a, b = F(a, b)
        print(key, len(entries))
    for i, j in product(range(21), repeat=2):
        entries[23 * i, 23 * j] = acb(1 if i or j else 22)
    assert len(entries) == 483**2
    v = read(R / "sic483_highprec.json")
    norm = abs(sum(abs(z) ** 2 for z in v) - 1)
    print("norm", norm.str(5))
    assert norm < arb("1e-980")
    w = roots(483)
    err = arb(0)
    for p in range(483):
        ft = acb.dft([z * v[(j + p) % 483].conjugate() for j, z in enumerate(v)])
        for q in range(483):
            diff = abs(22 * ft[-q] * w[(242 * p * q) % 483] - entries[p, q]).abs_upper()
            assert diff < arb("1e-980")
            err = max(err, diff)
    print("full WH mismatch <=", err.str(8), "PASSED")
    report["coverage"] = {
        "count": len(entries),
        "norm_error": norm.str(14),
        "WH_mismatch": err.str(14),
    }


def finish():
    d = 483
    a = 22 * d

    def leg(k, p):
        return 1 if pow(k, (p - 1) // 2, p) == 1 else -1

    ratios = {
        k
        for k in range(d)
        if gcd(k, d) == 1
        and k % 23 in (1, 22)
        and k % 7 in (1, 6)
        and leg(k, 3) * leg(k, 7) == 1
    }
    assert ratios == {1, 22, 461, 482}
    assert len({min(k, d - k) for k in ratios}) * 8 == 16
    assert (22**2 + d * d - 1) * d == a * a and (1000 + 1) ** 2 < 10**12
    Q = Fraction
    eps = Q(1, 10**980)
    phase_error = Q(1, 10**1100)
    assert Q(1, 10**1200) * (2 + Q(1, 10**1200)) < phase_error
    # For n=<v,v>, unitary D gives |<v,Dv>| <= n.  The two endpoints
    # maximize 22*n*|1/n-1| on [1-eps,1+eps] since this is 22*|1-n|.
    assert 1 - eps > 0
    normalization = max(22 * n * abs(1 / n - 1) for n in [1 - eps, 1 + eps])
    assert normalization == 22 * eps
    error = 23 * eps + phase_error
    assert normalization + eps + phase_error == error
    # O_0 = 22 and tr(Q)=1 identically.  Parseval counts all d^2 terms.
    assert abs(22 - 22 * Q(1)) == 0
    # Any root and its reciprocal conjugate must coincide by sample separation.
    delta = eps + phase_error
    assert delta + (2 * delta + delta**2) / (1 - delta) + delta < Q(1, 10**6)
    assert d * d * d * error**2 < (a * error) ** 2
    # HS norms of B and aQ are a. Telescope the trace of the cube.
    phys = 3 * a**3 * error
    other = d**5 * (10**12) ** 3 + a**3
    norm = phys * other**15
    assert phys < Q(1, 10**965) and other < 10**50 and norm < Q(1, 10**215) < 1

    def decimal(v):
        return (arb(v.numerator) / v.denominator).str(20)

    report["trace"] = dict(
        ratios=sorted(ratios),
        degree_upper=16,
        a=a,
        eps="1e-980",
        phase_error="1e-1100",
        normalization=decimal(normalization),
        identity_error=0,
        coefficient_error=decimal(error),
        hs=decimal(a * error),
        physical=decimal(phys),
        other=other,
        norm=decimal(norm),
        physical_exact=str(phys),
        norm_exact=str(norm),
    )
    # T integral with norm below one forces T=0. Hermitian B/a then has
    # sum lambda^2(1-lambda)=0 and |lambda|<=1, hence rank one by trace.
    assert Q(22, a) == Q(1, d) and Q(d, a) ** 2 == Q(1, d + 1)
    report["conclusion"] = dict(
        rank=1, WH_squared="1/484", effects=d * d, trace_defect=0
    )
    print("Physical, other, norm:", decimal(phys), other, decimal(norm))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        type=Path,
        default=HERE / "unconditional_proof_summary.run.json",
        help="run report path (default: untracked unconditional_proof_summary.run.json"
        " beside this script; the tracked reference summary is not modified)",
    )
    # Resolve before the working directory changes below.
    path = parser.parse_args().output.resolve()
    if not path.parent.is_dir():
        parser.error("output directory does not exist: " + str(path.parent))
    start = time.perf_counter_ns()
    os.chdir(R)
    try:
        witnesses = [
            R / (name + ".json")
            for name in names
            + ["seed_trace88", "axis_relations", "sic483_highprec", "seed23_highprec"]
        ]
        witnesses += [R / ("sicfiducial_23" + letter + ".txt") for letter in "acde"]
        witnesses += [
            R / (name + ".json.gz")
            for name in ["cycle", "seed_table", "tower_obs"]
            + ["tower_" + k for k in keys]
        ]
        witnesses += [
            R2 / (name + ".json") for name in ["sub", "cos1", "cos3", "primes"]
        ]
        witnesses += [R2 / ("lift_" + k + ".json.gz") for k in keys]
        report["sha256"] = {
            str(p.relative_to(HERE)): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in witnesses
        }
        for f in [
            init_seed,
            seedcheck,
            shifts,
            spectra,
            rouche,
            integrality,
            checksmall,
            checkprimes,
            checkroots,
            checkaction,
            lifts,
            coverage,
            finish,
        ]:
            stage(f.__name__, f)
        report["status"] = "passed"
    except BaseException as exc:
        report.update(status="failed", failure=repr(exc))
        raise
    finally:
        report["total_ns"] = time.perf_counter_ns() - start
        path.write_text(json.dumps(report, indent=2) + "\n")
    print("PASS: unconditional d=483 existence", report["total_ns"] / 1e9, "seconds")


if __name__ == "__main__":
    main()
