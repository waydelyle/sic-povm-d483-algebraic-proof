# Explicit Conjecture-Free Algebraic Existence Proof and 950-Digit Krawczyk Certification for a Dimension-483 Weyl-Heisenberg SIC-POVM

**Author:** Wayde Lyle (Independent, Isle of Man)  
**Date:** December 2026  
**Repository:** `https://github.com/waydelyle/sic-povm-d483-algebraic-proof` (Zenodo DOI `10.5281/zenodo.25767927`)  
**Upstream Numerical Witness:** `https://github.com/waydelyle/sic-povm-d483-175digits` (Zenodo DOI `10.5281/zenodo.25764429`)

---

## Abstract

We present an explicit, exact algebraic construction and independently checkable certificate, conjecture-free and computer-assisted, for a Weyl-Heisenberg covariant Symmetric Informationally Complete Positive Operator-Valued Measure (SIC-POVM) in composite aligned dimension $d = 483 = 3 \times 7 \times 23$, paired with an optimal-gauge 950-digit interval Krawczyk computer-assisted proof (CAP) and overdetermination analysis of the $C_6$-symmetric fiducial chart. Existence of SIC-POVMs in all dimensions was already claimed by Radchenko and Wheeler (`hexagon:2610.00186v1`, Section 9.2) and formalized in Lean 4 by Ozols (`marozols/SIC-existence`) and in `Hertaspace/sic-povm-lean`. The contribution here is the explicit certificate at $d = 483$, not a first existence result.

In Track B (exact algebraic proof), we construct exact algebraic unit phases $O_u$ for all $d^2 - 1 = 233{,}288$ non-identity displacements in a Galois tower $M / E / L / \mathbb{Q}$ of degree $[M:L] = 19{,}008$ over $L = \mathbb{Q}(\sqrt{2}, \sqrt{3}, \sqrt{5})$, where $[E:L] = 176$ is the cyclic phase field of the dimension-23 seed multiplet $\{23\mathrm{a}, 23\mathrm{c}, 23\mathrm{d}, 23\mathrm{e}\}$ and $\mathrm{Gal}(M/E) \cong C_3^3 \times C_2^2$ has order $108$. Setting $B = \sum_{u \in \mathbb{Z}_{483}^2} O_u D(-u)$ with $O_0 = 22$ and $a = 22 d = 10{,}626$, the Hermitian operator $\rho = B / a$ satisfies $\mathrm{tr}(\rho) = \mathrm{tr}(\rho^2) = 1$ identically. Proving cyclotomic compatibility with $2\cos(2\pi/23)$, $2\cos(2\pi/7)$, and $\sqrt{21}$ forces the algebraic integer cubic trace defect $T = \mathrm{tr}(B^3) - a^3$ to have degree $[\mathbb{Q}(T):\mathbb{Q}] \le 16$. Using Hilbert-Schmidt telescoping against a high-precision witness ($\|B - a Q\|_{\mathrm{HS}} \le d^{3/2} \epsilon_O < a \epsilon_O$), we prove $|T|_{\mathrm{phys}} \le 8.279 \times 10^{-967}$ and $|T|_{\sigma} \le 2.629 \times 10^{49}$ for the remaining 15 conjugates, yielding $|\mathrm{Norm}_{\mathbb{Q}(T)/\mathbb{Q}}(T)| \le 1.637 \times 10^{-225} < 1$. Hence $T = 0$, $\rho^2 = \rho$ is an exact rank-1 Hermitian projector, and its $233{,}289$ Weyl-Heisenberg translates form an exact dimension-483 SIC-POVM.

In Track A (interval Krawczyk CAP), we establish exact $C_6 = \langle U_Z, P_{461} \rangle$ symmetry reduction ($\dim_{\mathbb{C}} V_{C_6} = 85$, real chart dimension $m = 169$) and optimize the phase gauge to $\mathrm{Im}\langle w, v \rangle = 0$, reducing the full Jacobian condition number from $\kappa_2 = 11.82$ to $\kappa_2 = 2.087$ and the selected $169 \times 169$ $\kappa_\infty$ from $14{,}245.6$ to $1{,}008.2$. Using 3,300-bit Arb ball arithmetic over an exact $V_{C_6}$ chart hull (`basis_rad = 1e-948`), we certify a unique root $x^*$ of the square system in $X = x_0 + [-10^{-900}, 10^{-900}]^{169}$ with $Y_0 \le 3.697 \times 10^{-945}$, $Z_1 \le 9.409 \times 10^{-893}$, and every one of the $233{,}288$ non-identity squared overlaps enclosed within $4.464 \times 10^{-899}$ of $1/484$ across the entire box $X$. We also show why a square local Krawczyk system alone cannot close global SIC existence, through two upper bounds on the number of independent constraints and an explicit certified spurious root of the exact same 169 equations whose omitted overlap error is $0.01604$. The Track A root is not formally proved identical to the Track B algebraic fiducial.

---

## 0. Literature Context (December 2026) and Upstream Provenance

### 0.1 Literature Context (December 2026)

**General existence is prior work.** Radchenko and Wheeler (`hexagon:2610.00186v1`, "Stark units for real quadratic fields and reciprocity laws", Section 9.2) prove the existence assertion of Zauner's conjecture in all dimensions, which includes $d = 483$. Two Lean 4 formalizations of existence in every dimension followed, by Ozols (`https://github.com/marozols/SIC-existence`) and in `https://github.com/Hertaspace/sic-povm-lean`. The present work is not a first existence result. It is an **explicit, exact algebraic construction and independently checkable certificate at $d = 483 = 3 \times 7 \times 23$**.

Recent work, 2024 to 2026:

- **Varadarajan** (`arXiv:2612.04533`) gives explicit exact Weyl-Heisenberg SICs in $d = 59, 71, 83, 89$. The projector and overlap identities are proved by combining arithmetic modulo a split prime power with a bound on an algebraic integer norm, without the Stark conjectures. This is the closest methodological precedent for the norm-bound argument used here. The present certificate differs in using a Galois tower over an aligned $d = 23$ seed and a norm bound on a single cubic trace defect.
- **Radchenko and Wheeler** (`arXiv:2609.21892`) prove that Stark-Shintani ray class invariants of real quadratic fields are algebraic numbers, along with quadratic relations for them conjectured by Appleby, Flammia, and Kopp. Their October 2026 preprint `hexagon:2610.00186v1` contains the all-dimension existence result stated above.
- **Appleby, Flammia, and Kopp** (`arXiv:2609.39192`) extend the twisted convolution identity to all rank-$r$ admissible tuples and so establish the existence of ghost $r$-SICs, a non-Hermitian analogue of $r$-SICs.
- **Khodaiemehr** (`arXiv:2611.01524`) studies the Galois reduction from ghost SICs to SICs, giving arithmetic conditions on the ghost overlap units under which a SIC exists.
- **Yamasaki** (`doi:10.5281/zenodo.24599010`) gives exact constructions in power-of-two dimensions, with exact certificates for $d = 2^s$ up to 256.
- **Bengtsson, Grassl, and McConnell** (`arXiv:2403.02872`, March 2024) construct SICs from Stark units in dimensions $d = n^2 + 3 = 4p$ with $p$ prime.

Foundational work:

- **Appleby, Bengtsson, Dumitru, and Flammia** (`arXiv:1707.09911`, Dimension Towers of SICs I, 2017) define alignment between SICs in dimensions $d$ and $d(d-2)$. This is the relation between the $d = 23$ seed and $d = 483 = 23 \times 21$.
- **Kopp** (`arXiv:1807.05877`, 2018) gives the first exact SIC in the seed dimension $d = 23$.
- **Scott and Grassl** (`arXiv:0910.5784`, 2009) give the numerical classification from which the orbit labels $23\mathrm{a}, 23\mathrm{c}, 23\mathrm{d}, 23\mathrm{e}$ are taken.

The certificate does not depend on the Stark conjectures, class-field heuristics, or the Radchenko and Wheeler existence argument. It delivers explicit minimal polynomials, explicit Galois-tower lift tables of total degree $19{,}008$ over $L$, and an explicit rank-1 algebraic projector $\rho_{483}^2 = \rho_{483}$. The full 13-stage Track B check is performed by `verify_unconditional_d483.py`. The separate script `cleanroom_audit_track_b.py` shares no code with it and performs independent spot-checks of the lifts (3 of 11 lifts, at 2 of the 8 embeddings of $L$, at one seed root each). It is a partial audit and not a second complete proof check (Section 3).

### 0.2 Upstream Numerical Witness Cross-Link

This repository builds upon the upstream 175-digit numerical witness published at [waydelyle/sic-povm-d483-175digits](https://github.com/waydelyle/sic-povm-d483-175digits) (Zenodo DOI `10.5281/zenodo.25764429`). That upstream file `sic483.json` (read-only SHA-256 `858e8262945d3bf17d7f9b37383cc0b1a9c73afa866afc98a82faa47c2189112`, maximum Weyl-Heisenberg squared overlap error $\le 3.169 \times 10^{-177}$) serves as the historical upstream reference point. All proof inputs required to verify both Track A and Track B locally, including the 5,450-digit refined witness `sic483_highprec.json`, all 41 Track B exact algebraic witness files, and the 950-digit Track A Krawczyk certificate and test suite, are bundled and SHA-256 verified directly inside this repository.

---

## 1. Track B: Unconditional Exact Algebraic Existence Proof for $d = 483$

The standalone 13-stage verifier `track_b_algebraic_proof/verify_unconditional_d483.py` verifies every stage below in Arb (`python-flint`) and exact rational/integer arithmetic, with assertions enforced (`-O` is rejected).

### 1.1 Seed $d = 23$ Exact Existence Theorem and Direct Minimal Polynomials

Let $L = \mathbb{Q}(\sqrt{2}, \sqrt{3}, \sqrt{5})$, so $[L:\mathbb{Q}] = 8$ and $\mathrm{Gal}(L/\mathbb{Q}) \cong C_2^3$. Write $x = z + z^{-1}$ for the seed overlap trace and let $P(X) \in \mathcal{O}_L[X]$ (`seed_trace88.json`) be the monic degree-88 minimal polynomial of $x$, with reciprocal phase lift $Q(Z) = Z^{88} P(Z + Z^{-1}) \in \mathcal{O}_L[Z]$ of degree 176.

- **Exact $\mathcal{O}_L$-integrality and irreducibility precision:** Because $\mathrm{disc}(\mathbb{Q}(\sqrt{2}, \sqrt{3})) = 2304$ and $\mathrm{disc}(\mathbb{Q}(\sqrt{5})) = 5$ are coprime, $\mathcal{O}_L = \mathcal{O}_{\mathbb{Q}(\sqrt{2}, \sqrt{3})} \otimes_{\mathbb{Z}} \mathbb{Z}[(1+\sqrt{5})/2]$. In `track_b_algebraic_proof/verify_unconditional_d483.py`, reduction modulo a degree-1 split prime ideal above $71$ (with radical images $(12, 28, 17)$) proves irreducibility of `seed_trace88` (degree 88) and `seed_phase176` (degree 176) over $L$, while `fixed69` (degree 88), `free69` (degree 264), `line161_1` (degree 264), and `line161_2` (degree 264) are checked for exact monicity, $\mathcal{O}_L$-integrality, and exact norm coincidence with the constructed tower fibers. Independently, `verification/cleanroom_audit_track_b.py` verifies $\mathcal{O}_L$-integrality of every coefficient via the exact $8 \times 8$ rational left-multiplication characteristic polynomial over $\mathbb{Q}$ and additionally proves irreducibility of all six polynomials modulo fresh split primes: `seed_trace88`, `seed_phase176`, `fixed69`, `line161_1`, and `line161_2` modulo $239$, and `free69` modulo $769$.
- **Exact seed shifts and twisted convolution:** Letting $D = 4 P'$ and $V(R) = D(x) R(y)$ for the exact generator substitution $y = \sigma(x) \bmod P$ induced by $I + 3F \pmod{23}$ (determinant $7$, cycle order $176$), exact polynomial arithmetic in $L[X]/P$ verifies:
  - $88/88$ real A-shifts: $V(A_j) D = V(D) A_{j+1}$,
  - $88/88$ imaginary B-shifts: $V(B_j) D^2 \delta = \mathrm{sign}(j) B_{j+1} b V(D)$ (with $\delta = 4 - x^2$, and the unique minus sign at $j = 87$ encoding complex conjugation on the second half-cycle),
  - $11/11$ real cyclotomic C-shifts: $V(C_k) D = C_{\min(7k \bmod 23, -7k \bmod 23)} V(D)$.
- **Exact $d = 23$ twisted convolution and 4-orbit multiplet:** Exact FLINT polynomial division modulo $P$ verifies the twisted convolution identity at $(1, 0)$ in both real and imaginary components; the determinant-7 action transports it to all 528 non-identity labels, while the identity check is $24 + 528 = 23 \times 24$. Across the four physical real embeddings of $L$ (masks $m \in \{5, 3, 6, 0\}$), all 88 trace roots are isolated in disjoint radius-$10^{-31}$ brackets matching the full Scott-Grassl multiplet $\{23\mathrm{a}, 23\mathrm{c}, 23\mathrm{d}, 23\mathrm{e}\}$ with pairwise separation $> 5 \times 10^{-6}$ under all 23rd-root rotations and conjugation.

### 1.2 Full $d = 483$ Algebraic Phase Tower ($[M:L] = 19{,}008$)

All $233{,}288$ non-identity displacements in $\mathbb{Z}_{483}^2$ decompose by the Chinese Remainder Theorem into:
- $440$ flat labels ($u \equiv 0 \pmod{23}$, $u \not\equiv 0 \pmod{21}$), where $O_u = 1$,
- $528$ seed-axis labels ($u \equiv 0 \pmod{21}$, $u \not\equiv 0 \pmod{23}$), where $O_u = -z^2$, and
- $232{,}320$ mixed labels, partitioned into $11$ CRT types (`10, 20, 01, 02, 11, 12, 03, 21, 22, 13, 23`) with $19{,}360$ representative phases and relative degrees $1, 3, 3, 3, 6, 6, 18, 18, 18, 36, 108$ over $E = L(z)$ (sum of relative degrees $= 220$, $220 \times 88 = 19{,}360$).

1. **Rouche root isolation (`rouche`):** Self-inversive identities and Rouche inequalities isolate all $19{,}360$ root disks of radius $10^{-640}$ across the 11 mixed types, with minimum ratio of boundary lower bound to perturbation upper bound exceeding $10^{746}$.
2. **Fiber $\mathcal{O}_E$-integrality (`integrality`):** Grouping the 176 embeddings of $E/L$ into 11 fibers of size 16 over $C = L(2\cos(2\pi/23))$ and inverting via the dual cosine basis $(C_{jk} - 2)/23$, all $38{,}720$ radical coordinates lie within $10^{-930}$ of an $\mathcal{O}_L$-integral lattice point. Clearing denominators yields an integral norm bound $< 3 \times 10^{-13678} < 1$, proving all 220 relative tower coefficients lie in $\mathcal{O}_E$.
3. **Exact Galois group $\mathrm{Gal}(M/E) \cong C_3^3 \times C_2^2$ (`checkprimes`, `checkroots`):** Three totally real monic cubics in $\mathcal{O}_L[X]$ with exact square discriminants in $\mathcal{O}_L$ and two totally real monic quadratics (`sub.json`) generate $M/E$. At degree-1 split primes of $E$ above $(13249, 13249, 28151)$, the Frobenius vectors are $(2,1,0,0,1)$, $(1,0,1,1,0)$, and $(0,2,0,0,1)$, having rank 3 over $\mathbb{F}_3$ and rank 2 over $\mathbb{F}_2$. Since $\gcd(3,2) = 1$, $\mathrm{Gal}(M/E) \cong C_3^3 \times C_2^2$ of order $108$, giving total degree $[M:L] = 176 \times 108 = 19{,}008$. Independently, `cleanroom_audit_track_b.py` re-proves $\mathrm{Gal}(M/E) \cong C_3^3 \times C_2^2$ using entirely fresh split primes excluding $13249$ and $28151$.
4. **Exact Galois lifts across all $1{,}408$ embeddings of $E/\mathbb{Q}$ (`lifts`):** Each mixed phase is represented in the dual Lagrange basis of the active generators of $M/E$ (`lift_*.json.gz`). Multiplying across all $1{,}408$ embeddings of $E$ before the final exponent $108$ certifies exact polynomial equality with `tower_*.json.gz` (for type `23`, degree $108$, inner and full norm margins are $< 10^{-801765}$ and $< 10^{-1097842}$). Every conjugate of every mixed phase is bounded by $10^{12}$, and every seed-axis phase satisfies $|z| \le 1001 \Rightarrow |-z^2| \le 1001^2 < 10^{12}$.

### 1.3 Cyclotomic Compatibility, Cubic Trace Norm Collapse, and Rank-1 Projector Proof

Define the Hermitian operator
$$B = \sum_{u \in \mathbb{Z}_{483}^2} O_u D(-u), \qquad O_0 = 22, \qquad a = 22 d = 10{,}626, \qquad \rho = \frac{B}{a}.$$
Hermiticity $B = B^\dagger$ follows algebraically from $O_{-u} = \overline{O_u}$ (since the 5 generators of $M/E$ are totally real while stepping by 88 on the 176-cycle conjugates $z \mapsto z^{-1}$ and leaves the $\mathbb{Z}_{21}^2$ component invariant). Self-inversiveness pairs each physical root $w$ with $1/\overline{w}$; separation $> 10^{-6}$ together with lift error $< 10^{-1100}$ and witness error $< 10^{-980}$ forces $|O_u|^2 = 1$ identically for all $u \ne 0$. Hence:
$$\mathrm{tr}(\rho) = \frac{22 d}{a} = 1, \qquad \mathrm{tr}(\rho^2) = \frac{d(22^2 + d^2 - 1)}{a^2} = \frac{112{,}911{,}876}{112{,}911{,}876} = 1.$$

Let $T = \mathrm{tr}(B^3) - a^3$. Because every $O_u$ and every 483rd root of unity is an algebraic integer, $T$ is an algebraic integer.

1. **Degree bound $[\mathbb{Q}(T):\mathbb{Q}] \le 16$ (`checkaction`, `finish`):** Exact dual-basis identities (`cos1.json`, `cos3.json`) certify the Galois actions on $2\cos(2\pi/7)$ and $\sqrt{21}$ alongside the seed-cycle action on $2\cos(2\pi/23)$. In the Weyl expansion of $\mathrm{tr}(B^3)$, reindexing by the commuting Galois label action $M_\sigma \in \mathrm{GL}_2(\mathbb{Z}_{483})$ divides the symplectic phase exponent by $\det(M_\sigma)$. Compatibility with $2\cos(2\pi/23)$, $2\cos(2\pi/7)$, and $\sqrt{21}$ (via the quadratic Gauss sum identity $g_3 g_7 = -\sqrt{21}$) forces the ratio $r = c_\sigma \det(M_\sigma)^{-1} \bmod 483$ to satisfy $\gcd(r, 483) = 1$, $r \equiv \pm 1 \pmod{23}$, $r \equiv \pm 1 \pmod{7}$, and $(r/3)(r/7) = +1$, whose exact solution set is $r \in \{1, 22, 461, 482\}$. Swapping the two summed labels $(u, v)$ absorbs overall sign, leaving $\{1, 22\} \bmod{\pm 1}$. Therefore $[L(T):L] \le 2$ and $[\mathbb{Q}(T):\mathbb{Q}] \le 16$. This degree bound is conservative and is not claimed to be tight; the argument only needs an upper bound.
2. **Hilbert-Schmidt telescoping and exact rational norm bound (`coverage`, `finish`):** Against the 5,450-digit witness $v$ (`sic483_highprec.json`), full Arb DFT verification over all $233{,}289$ labels proves $|\|v\|^2 - 1| < \epsilon = 10^{-980}$ and all sample discrepancies $< \epsilon$ (actual scaled mismatch $\le 8.162 \times 10^{-1029}$). For $Q = v v^\dagger / \|v\|^2$, normalization contributes at most $22 \epsilon$, and allowing $10^{-1100}$ for the algebraic lift error yields coefficient error $e = 23\epsilon + 10^{-1100}$. By Weyl orthogonality across $d^2$ terms of squared Hilbert-Schmidt norm $d$:
   $$\|B - a Q\|_{\mathrm{HS}} \le \sqrt{d(d^2 - 1)}\, e < d^{3/2} e < a e \qquad (483^3 < 10{,}626^2).$$
   Since $\|B\|_{\mathrm{HS}} = \|a Q\|_{\mathrm{HS}} = a$, telescoping $B^3 - (aQ)^3 = (B - aQ)B^2 + (aQ)(B - aQ)B + (aQ)^2(B - aQ)$ and applying Cauchy-Schwarz gives:
   - Physical embedding: $|T|_{\mathrm{phys}} \le 3 a^3 e \le 8.279 \times 10^{-967}$.
   - Remaining 15 conjugates: $|T|_{\sigma} \le d^5 (10^{12})^3 + a^3 \le 2.629 \times 10^{49}$.
   - Absolute norm over $\mathbb{Q}$:
     $$|\mathrm{Norm}_{\mathbb{Q}(T)/\mathbb{Q}}(T)| \le |T|_{\mathrm{phys}} \cdot |T|_{\sigma}^{15} \le 1.637 \times 10^{-225} < 1.$$
3. **Spectral collapse to rank-1 projector:** Because $T$ is an algebraic integer with $|\mathrm{Norm}(T)| < 1$, we have $T = 0$ identically, so $\mathrm{tr}(\rho^3) = 1$. Since $\rho$ is Hermitian, its real eigenvalues $\lambda_1, \dots, \lambda_{483}$ satisfy $\sum \lambda_i^2 = 1 \Rightarrow |\lambda_i| \le 1 \Rightarrow \lambda_i^2 (1 - \lambda_i) \ge 0$. Thus
   $$\sum_{i=1}^{483} \lambda_i^2 (1 - \lambda_i) = \mathrm{tr}(\rho^2) - \mathrm{tr}(\rho^3) = 0$$
   forces every $\lambda_i \in \{0, 1\}$. Combined with $\mathrm{tr}(\rho) = 1$, exactly one eigenvalue equals $1$ and $482$ equal $0$, proving $\rho^2 = \rho$ with $\mathrm{rank}(\rho) = 1$. Writing $\rho = |\psi\rangle\langle\psi|$, Weyl inversion gives $|\langle \psi | D(u) | \psi \rangle|^2 = (d/a)^2 |O_u|^2 = 1/484$ for every $u \ne 0$, completing the unconditional existence proof of a $d = 483$ Weyl-Heisenberg SIC-POVM.

---

## 2. Track A: Optimal-Gauge 950-Digit Krawczyk CAP and Overdetermination Theorems

Track A provides an ultra-high-precision interval enclosure of a root of a square subsystem, with every Weyl-Heisenberg overlap enclosed near its SIC value, and examines the limits of square local Krawczyk certification for overdetermined SIC systems. The Track A root is not formally proved identical to the Track B algebraic fiducial. The existence certificate rests on Track B alone.

### 2.1 $C_6$ Symmetry Reduction and Optimal Phase Gauge

The order-6 Clifford stabilizer $C_6 = \langle U_Z, P_{461} \rangle$ has complex eigenspace dimension $\dim_{\mathbb{C}} V_{C_6} = 85$ (real dimension $170$, reduced to $m = 169$ after fixing global phase). Its action together with $-I$ partitions all $233{,}288$ non-identity displacements into $19{,}522$ disjoint orbits with exact $\gcd(p, q, 483)$ counts:

| $\gcd(p, q, 483)$ | 1 | 3 | 7 | 21 | 23 | 69 | 161 | Total |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Orbits | 16,896 | 2,112 | 352 | 88 | 64 | 8 | 2 | 19,522 |

Switching from the naive phase gauge $\mathrm{Im}\, v_0 = 0$ to the witness-aligned gauge $\mathrm{Im}\langle w, v \rangle = 0$ (where $w$ is the witness rounded to 30 decimals, with $u_0 = \Pi w / \|\Pi w\|$ and $u_1, \dots, u_{84}$ orthonormal in $u_0^\perp \cap V_{C_6}$) improves the full weighted WH Jacobian condition number from $\kappa_2 = 11.820$ to $\kappa_2 = 2.087$, and cuts the selected $169 \times 169$ condition number $\kappa_\infty$ by about $14.1\times$ (from $14{,}245.6$ for the initial selection in the old gauge to $1{,}008.2$, with $\|A\|_\infty = 504.1$ and $\|DF\|_\infty = 2.000$).

### 2.2 Hardened Verifier v3 and 950-Digit Exact-Hull Certificate

`track_a_krawczyk/verify_krawczyk_hardened_v3.py` closes six verifier soundness defects:
1. Mandatory unitary checks for every nontrivial generator in `stabilizer_mats`.
2. Exact integer arithmetic verification of $U X U^{-1}$ and $U Z U^{-1}$ linking each unitary to its declared symplectic matrix.
3. Ball-valued charts (`basis_rad`, `offset_rad`) so Krawczyk holds uniformly over every chart in the hull.
4. Strict separation of `level1_krawczyk_root` and `level1_sic_enclosure`.
5. Scale-invariant relative basis invariance checks plus whole-box invariance testing $U v(X) = \lambda v(X)$, with fixed tolerance ceilings that certificates can only tighten.
6. Exact spectral projector containment: applying the exact joint projector $\Pi$ to every chart center $b_k$ and verifying $\Pi b_k$ lies strictly inside the declared ball hull of $b_k$.

On `track_a_krawczyk/cert_d483_final.json.gz` (`prec_bits = 3300`, `r = 1e-900`, `basis_rad = 1e-948`):
- Exact $V_{C_6}$ projector shift: $\le 3.576 \times 10^{-951} < 10^{-948}$ (strict hull containment certified).
- Krawczyk contraction over the exact hull: $Y_0 \le 3.697 \times 10^{-945}$, $Z_1 \le 9.409 \times 10^{-893}$, contraction ratio $(Y_0 + Z_1 r)/r \le 3.697 \times 10^{-45} \ll 1$.
- Full WH overlap enclosure on all of $X$: $|\|v(x)\|^2 - 1| \le 1.675 \times 10^{-898}$ and $\max_{u \ne 0} ||\langle v(x) | D(u) | v(x) \rangle|^2 - 1/484| \le 4.464 \times 10^{-899}$ (worst label $(72, 433)$ across all $233{,}288$ displacements).
- Honest Level-2 refusal: `level1_krawczyk_root = true`, `level1_sic_enclosure = true`, `level2_unconditional_sic_existence = false` ($19{,}353$ unproved orbits remain outside the square system).

### 2.3 Overdetermination Bounds and Obstruction

Track A also documents why local square Krawczyk systems cannot by themselves establish global SIC existence at $d = 483$. Theorems 1 and 3 are upper bounds obtained from Fourier duality. No rank certificate is supplied, so neither is claimed as an equality.
1. **Theorem 1 (Upper bound on the linear span):** The linear span of all $19{,}523$ symmetry-reduced orbit functions (including normalization) has dimension $\le 9{,}842$. The squared overlaps are fixed by the symplectic Fourier involution, whose trace on functions constant on the $19{,}523$ label orbits is $161$, so its $+1$ eigenspace has dimension $(19{,}523 + 161)/2 = 9{,}842$ and contains the span. Hence at most $9{,}841$ linearly independent constraints lie beyond normalization, versus $169$ real chart variables. Exact equality would require a separate rank certificate.
2. **Theorem 2 (Certified spurious root):** `track_a_krawczyk/cases/cert_d483_spurious_root.json.gz` certifies a genuine Krawczyk-contracting root of the exact same 169 square equations that is NOT a SIC fiducial: its omitted overlap at $(17, 314)$ has squared-overlap error $0.01604$.
3. **Theorem 3 (Upper bound on the unused constraints):** The $169$ selected equations (normalization and $168$ overlap orbits) are linearly independent, because their Jacobian is invertible at the certified root. Modulo these, the orbit functions span a space of dimension $\le 9{,}842 - 169 = 9{,}673$. The square system does not test these remaining directions, and Theorem 2 shows that they cannot be ignored. Exact equality would again require a separate rank certificate.

---

## 3. Independent Clean-Room Verification

Two zero-shared-code auditors live in `verification/`. The Track B auditor is a partial, spot-check audit: it does not recheck the seed shifts, fiber integrality, label coverage, or the remaining 8 lifts, which are checked only by `verify_unconditional_d483.py`.
- `verification/cleanroom_audit_track_a.py`: Independently implements $C_6$ orbit partitioning, exact $V_{C_6}$ spectral projection, 3,300-bit Arb Krawczyk bounds, full $233{,}288$-displacement DFT overlap sweeps, three negative controls (perturbed $x_0$, too-tight `basis_rad = 1e-960`, dropped orbit), and adversarial tests (`c3_d3_column_scaling`, `cert_d483_spurious_root`).
- `verification/cleanroom_audit_track_b.py`: Independently verifies all direct minimal polynomials via $8 \times 8$ rational characteristic-polynomial integrality and irreducibility modulo fresh split primes (`239`, `769`), re-proves $\mathrm{Gal}(M/E) \cong C_3^3 \times C_2^2$ using fresh split primes (excluding `13249` and `28151`), verifies cyclotomic compatibility (`cos1`, `cos3`, ratio set $\{1, 22, 461, 482\}$), performs independent full-precision lift spot-checks (`lift_10`, `lift_03`, `lift_23`, at 2 of the 8 embeddings of $L$, at one seed root each) and full $233{,}288$-displacement WH sweeps, re-derives the exact rational trace-norm bound $|\mathrm{Norm}(T)| \le 1.637 \times 10^{-225} < 1$, and checks negative controls.

---

## 4. Figures

1. `figures/fig1_d483_krawczyk_and_overdetermination.png`: Orbit counts by $\gcd(p, q, 483)$, singular values of the full WH Jacobian across gauges, overdetermination constraint budget, and Krawczyk/WH comparison table.
2. `figures/fig2_d483_galois_tower_and_spectrum.png`: Field tower $M/E/L/\mathbb{Q}$ and 11 CRT relative degrees, unit-circle phase distribution, Rouche separation bounds across all 19,360 root disks, and real trace spectra of the four physical $d = 23$ embeddings.
3. `figures/fig3_unconditional_existence_proof_budget.png`: Safety margins across all algebraic integer norm tests, corrected cubic trace budget ($|T|_{\mathrm{phys}} \le 8.279 \times 10^{-967}$, $|T|_\sigma \le 2.629 \times 10^{49}$, $|\mathrm{Norm}(T)| \le 1.637 \times 10^{-225} < 1$), precision progression to exact equality, and verification architecture.
