# Explicit Conjecture-Free Algebraic Existence Proof and 950-Digit Krawczyk CAP for a Dimension-483 Weyl-Heisenberg SIC-POVM

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

This repository provides an **explicit, exact algebraic construction and independently checkable certificate** ($\rho_{483}^2 = \rho_{483}$, conjecture-free and computer-assisted) for a Weyl-Heisenberg covariant SIC-POVM in composite aligned dimension $d = 483 = 3 \times 7 \times 23$, together with an **optimal-gauge 950-digit interval Krawczyk certification**, an overdetermination analysis, and **two zero-shared-code clean-room audit scripts**. Existence of SIC-POVMs in all dimensions was already claimed in earlier work (see below); the contribution here is the explicit certificate at $d = 483$.

Archived release: [`doi:10.5281/zenodo.25767927`](https://doi.org/10.5281/zenodo.25767927).

![Unconditional Existence Proof Budget](figures/fig3_unconditional_existence_proof_budget.png)

## Literature Context (December 2026) and Scope

**Existence in every dimension was already claimed before this work.** Radchenko and Wheeler (`hexagon:2610.00186v1`, Section 9.2) prove the existence assertion of Zauner's conjecture in all dimensions, which includes $d = 483$. Lean 4 formalizations of existence in every dimension were published by Ozols ([marozols/SIC-existence](https://github.com/marozols/SIC-existence)) and in [Hertaspace/sic-povm-lean](https://github.com/Hertaspace/sic-povm-lean). This repository does not claim a first existence result.

What it provides is an **explicit, exact algebraic construction and independently checkable certificate at $d = 483$**: explicit minimal polynomials, explicit Galois-tower lift tables of degree $[M:L] = 19{,}008$ over $L = \mathbb{Q}(\sqrt{2}, \sqrt{3}, \sqrt{5})$, an exact rank-1 projector $\rho_{483}^2 = \rho_{483}$, and reproducible verification scripts. The argument uses neither the Stark conjectures nor the Radchenko and Wheeler existence argument.

**Verification scope.** `verify_unconditional_d483.py` performs the full 13-stage Track B check. `cleanroom_audit_track_b.py` shares no code with it and performs independent spot-checks: 3 of the 11 lifts, at 2 of the 8 embeddings of $L$, at one seed root each, alongside its own polynomial, Galois group, overlap sweep, and norm budget checks. It is a partial audit, not a second complete proof check.

Related work:

- **Varadarajan** (`arXiv:2612.04533`) is the closest methodological precedent. It gives explicit exact Weyl-Heisenberg SICs in $d = 59, 71, 83, 89$, proved with an algebraic integer norm bound and without the Stark conjectures.
- **Radchenko and Wheeler** (`arXiv:2609.21892`) prove that Stark-Shintani ray class invariants of real quadratic fields are algebraic. Their later preprint (`hexagon:2610.00186v1`) contains the all-dimension existence result above.
- **Appleby, Flammia, and Kopp** (`arXiv:2609.39192`) prove the rank-$r$ twisted convolution identity and the existence of ghost $r$-SICs.
- **Khodaiemehr** (`arXiv:2611.01524`) studies the Galois reduction from ghost SICs to SICs.
- **Yamasaki** ([`10.5281/zenodo.24599010`](https://doi.org/10.5281/zenodo.24599010)) gives exact certificates for power-of-two dimensions $d = 2^s$ up to 256.
- **Bengtsson, Grassl, and McConnell** (`arXiv:2403.02872`, March 2024) construct SICs from Stark units for $d = n^2 + 3 = 4p$.
- **Appleby, Bengtsson, Dumitru, and Flammia** (`arXiv:1707.09911`, 2017) define the $d \to d(d-2)$ alignment used here for $23 \to 483$.
- **Kopp** (`arXiv:1807.05877`, 2018) gives the first exact SIC in the seed dimension $d = 23$.
- **Scott and Grassl** (`arXiv:0910.5784`, 2009) give the numerical classification from which the $d = 23$ orbit labels are taken.

### Upstream Numerical Witness Cross-Link

This construction upgrades the upstream 175-digit numerical witness archived at [waydelyle/sic-povm-d483-175digits](https://github.com/waydelyle/sic-povm-d483-175digits) (Zenodo DOI [`10.5281/zenodo.25764429`](https://doi.org/10.5281/zenodo.25764429)). The upstream file `sic483.json` (SHA-256 `858e8262945d3bf17d7f9b37383cc0b1a9c73afa866afc98a82faa47c2189112`) is the historical reference witness; all self-contained proof inputs (`sic483_highprec.json`, all 41 Track B exact algebraic witness files, and all Track A certificates and test cases) are included and verified locally in this repository.

---

## Verified Proof Receipts

### Track B: Unconditional Exact Algebraic Existence Proof (`track_b_algebraic_proof/`)

| Proof Stage / Quantity | Certified Result |
|---|---|
| Base field & seed multiplet | $L = \mathbb{Q}(\sqrt{2}, \sqrt{3}, \sqrt{5})$ ($[L:\mathbb{Q}] = 8$), cyclic degree-176 phase field $E = L(z)$, exact existence for $\{23\mathrm{a}, 23\mathrm{c}, 23\mathrm{d}, 23\mathrm{e}\}$ |
| Exact seed shifts in $L[X]/P$ | $88/88$ A-shifts, $88/88$ B-shifts, $11/11$ C-shifts + exact FLINT twisted convolution |
| Full Galois tower | $\mathrm{Gal}(M/E) \cong C_3^3 \times C_2^2$ (order $108$), total degree $[M:L] = 19{,}008$ |
| Mixed phase reconstruction | $19{,}360$ root disks ($11$ CRT types, degrees $1$ to $108$), Rouche separation $> 10^{746}$, $38{,}720/38{,}720$ fiber coordinates integral (norm margin $< 3 \times 10^{-13678}$) |
| Irreducibility & integrality | `verify_unconditional_d483.py` proves irreducibility of `seed_trace88` & `seed_phase176` mod $71$ and exact integrality/norm coincidence for `fixed69`, `free69`, `line161_1`, `line161_2`; `cleanroom_audit_track_b.py` additionally proves $8 \times 8$ charpoly integrality and irreducibility of all 6 polynomials mod fresh split primes $239$ and $769$ |
| Cyclotomic compatibility | Ratios $r \in \{1, 22, 461, 482\} \bmod 483 \implies [L(T):L] \le 2$, $[\mathbb{Q}(T):\mathbb{Q}] \le 16$ (a conservative upper bound, not claimed tight) |
| Physical cubic trace defect | $|T|_{\mathrm{phys}} \le 8.279 \times 10^{-967}$ (via $\|B - aQ\|_{\mathrm{HS}} \le d^{3/2} e < a e$, $a = 10{,}626$) |
| Remaining 15 conjugates | $|T|_\sigma \le 2.629 \times 10^{49}$ |
| Algebraic norm collapse | $|\mathrm{Norm}_{\mathbb{Q}(T)/\mathbb{Q}}(T)| \le 1.637 \times 10^{-225} < 1 \implies T = 0$ identically |
| Spectral conclusion | $\mathrm{tr}(\rho) = \mathrm{tr}(\rho^2) = \mathrm{tr}(\rho^3) = 1$, $\rho = \rho^\dagger \implies \rho^2 = \rho$ (rank 1), all $233{,}288$ non-identity WH squared overlaps $= 1/484$ |

### Track A: Optimal-Gauge 950-Digit Krawczyk CAP (`track_a_krawczyk/`)

Track A certifies a root of a square subsystem and encloses its overlaps. It does not prove SIC existence on its own, and the Track A root is not formally proved identical to the Track B algebraic fiducial.

| Quantity | Certified Bound (`verify_krawczyk_hardened_v3.py`, 3,300-bit Arb) |
|---|---|
| Symmetry & orbit partition | $C_6 = \langle U_Z, P_{461} \rangle$, $m = 169$, $19{,}522$ disjoint orbits covering all $233{,}288$ non-identity labels |
| Optimal phase gauge $\mathrm{Im}\langle w, v \rangle = 0$ | Full Jacobian $\kappa_2 = 2.087$ (down from $11.82$); selected $169 \times 169$ $\kappa_\infty = 1{,}008.2$ (down from $14{,}245.6$ for the initial selection in the old gauge) |
| Exact $V_{C_6}$ chart hull (`basis_rad = 1e-948`) | Max projector shift $\le 3.576 \times 10^{-951} < 10^{-948}$ (strict containment) |
| Krawczyk bounds ($r = 10^{-900}$) | $Y_0 \le 3.697 \times 10^{-945}$, $Z_1 \le 9.409 \times 10^{-893}$, $(Y_0 + Z_1 r)/r \le 3.697 \times 10^{-45} \ll 1$ |
| Full WH enclosure on $X$ | $|\|v(x)\|^2 - 1| \le 1.675 \times 10^{-898}$, $\max_{u \ne 0} ||\langle v | D(u) | v \rangle|^2 - 1/484| \le 4.464 \times 10^{-899}$ |
| Verifier adversarial suite | 12/12 positive, negative, and adversarial cases pass (`cert_d483_spurious_root.json.gz` confirms Level-2 cannot close from square Krawczyk alone) |

---

## Repository Layout

```text
.
├── README.md
├── LICENSE
├── .zenodo.json
├── requirements.txt
├── SHA256SUMS
├── paper/
│   └── algebraic_existence_proof.md            # Full mathematical write-up
├── figures/
│   ├── fig1_d483_krawczyk_and_overdetermination.png
│   ├── fig2_d483_galois_tower_and_spectrum.png
│   └── fig3_unconditional_existence_proof_budget.png
├── track_a_krawczyk/
│   ├── cert_d483_final.json.gz                 # 950-digit exact-hull Krawczyk certificate
│   ├── verify_krawczyk_hardened_v3.py          # Hardened Arb Krawczyk verifier v3
│   ├── test_hardened_v3.py                     # 12-case positive & adversarial test suite
│   ├── cases/                                  # Small test certificates + d=483 spurious root
│   └── *.json                                  # Conditioning, radius, and verifier summaries
├── track_b_algebraic_proof/
│   ├── verify_unconditional_d483.py            # 13-stage standalone existence proof checker
│   ├── test_proof_guards.py                    # Negative-control guard tests
│   ├── WITNESS_MANIFEST.sha256                 # SHA-256 manifest of all 41 algebraic witnesses
│   ├── unconditional_proof_summary.json        # Captured 13-stage reference output (tracked)
│   └── data/
│       ├── seed_and_tower/                     # 26 seed, minimal polynomial, and tower witnesses
│       └── galois_lifts/                       # 15 subextension, character, and Galois lift witnesses
└── verification/
    ├── cleanroom_audit_track_a.py              # Zero-shared-code Track A clean-room auditor
    └── cleanroom_audit_track_b.py              # Zero-shared-code Track B spot-check auditor
```

---

## Quick Reproduction

### 1. Environment Setup

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

Verify repository integrity first:

```bash
shasum -a 256 -c SHA256SUMS
```

### 2. Track A: 950-Digit Krawczyk Verification & Clean-Room Audit

```bash
# Hardened verifier v3 on the 950-digit optimal-gauge exact-hull certificate (~45-60s)
python3 -B track_a_krawczyk/verify_krawczyk_hardened_v3.py \
  track_a_krawczyk/cert_d483_final.json.gz --require enclosure

# Full 12-case positive + adversarial test suite (~60s)
python3 -B track_a_krawczyk/test_hardened_v3.py

# Zero-shared-code clean-room Track A audit + negative controls (~120s)
python3 -B verification/cleanroom_audit_track_a.py
```

### 3. Track B: 13-Stage Unconditional Algebraic Proof & Clean-Room Audit

```bash
# Full 13-stage unconditional algebraic existence proof (~4.5-5 min; requires assertions enabled)
python3 -B track_b_algebraic_proof/verify_unconditional_d483.py

# Negative-control proof guards (-O rejection, B_1 sign flip, C_1/C_2 swap)
python3 -B track_b_algebraic_proof/test_proof_guards.py

# Zero-shared-code clean-room Track B spot-check audit (charpoly integrality, fresh primes 239/769,
# fresh Galois split primes, cyclotomic compatibility, lift spot-checks, rational norm budget)
python3 -B verification/cleanroom_audit_track_b.py
```

The 13-stage verifier writes its run report to `track_b_algebraic_proof/unconditional_proof_summary.run.json`, which is ignored by git. Use `--output PATH` to write it elsewhere. The tracked reference output `unconditional_proof_summary.json` is left unchanged, so `shasum -a 256 -c SHA256SUMS` still passes after every command above.

---

## Citation

If you use this construction, certificate, or verification code, please cite the archived release, [`doi:10.5281/zenodo.25767927`](https://doi.org/10.5281/zenodo.25767927), together with the upstream 175-digit witness (`10.5281/zenodo.25764429`).
