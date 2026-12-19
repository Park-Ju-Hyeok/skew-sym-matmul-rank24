# An Exact Rational Rank-24 Algorithm for 4×4 Skew-Symmetric × Symmetric Matrix Multiplication

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25416284.svg)](https://doi.org/10.5281/zenodo.25416284)

**Author:** Park JuHyeok ([ORCID 0009-0003-7180-273X](https://orcid.org/0009-0003-7180-273X))  
**Status:** working draft · revised 2026-12-19 (first version 2026-12-15)  
**Paper:** [`paper/main.pdf`](paper/main.pdf) (source: [`paper/main.tex`](paper/main.tex))

## Abstract

Let `A` be a 4×4 skew-symmetric matrix (6 free entries) and `B` a 4×4 symmetric matrix (10 free entries). The bilinear map `T(A,B) = AB`
takes values in the 15-dimensional space of trace-free matrices. We give an explicit decomposition of `T` into **24 rank-one terms with rational coefficients**
(max denominator 1152), i.e. an algorithm computing `AB` with 24 non-scalar multiplications:

```math
\bigl(AB\bigr)_c=\sum_{r=1}^{24}\Bigl(\sum_a U_{ar}x_a\Bigr)\Bigl(\sum_b V_{br}y_b\Bigr)W_{cr},\qquad c=4i+j .
```

## Main results

| | |
|---|---|
| Tensor | `T : so(4) × Sym(4) → M₄`, size 6 × 10 × 16 |
| Upper bound | **R_ℚ(T) ≤ 24**, exact rational certificate: [`data/skewsym_r24_rational.json`](data/skewsym_r24_rational.json) |
| Lower bound | **R(T) ≥ 18** (multi-factor Koszul flattening Λ⁵A⊗Λ⁷B → Λ⁶A⊗Λ⁸B⊗C, 720 × 720, exact rank 615 over ℚ, rank-one multiplier 36, 17·36 = 612 < 615, so ⌈615/36⌉ = 18). The single-factor Koszul flattening (p = 3, rank Φ₃ = 165) gives only 17. No candidate in the scanned multi-Koszul family gives 19 |
| Intermediate solution | the same decomposition over ℚ(√6), sparser: [`data/skewsym_r24_Qsqrt6.json`](data/skewsym_r24_Qsqrt6.json) |
| Local rigidity (new) | at the stored point the Jacobian kernel has dimension **63 = 48 + 15** (per-term scalings + GL₄); **51 = 48 + 3** with the zero pattern frozen. The solution set near the point is one gauge orbit, so the √6 is a gauge artefact of the pinning |
| R ≤ 23 (new, exploratory) | no decomposition found; the best runs at R = 23 are approximate decompositions whose coefficients diverge — evidence only, not a bound |

The data files hold `U` (6×24), `V` (10×24), `W` (16×24); the rational file stores fraction strings, the ℚ(√6) file stores pairs `[a, b]` meaning `a + b√6`.
Conventions: `A = Σ x_a K_a` with `K_(i,j) = E_ij − E_ji` for `(i,j)` in `01,02,03,12,13,23`;
`B = Σ y_b S_b` with `S_(i,j) = E_ij + E_ji` (`i<j`), `S_(i,i) = E_ii`, pairs in row-major order `i ≤ j`; output entry `(i,k)` has index `4i+k`.

## Proof status — read this first

| Tag | Meaning | Where it applies |
|---|---|---|
| **[E]** | exact computer verification in rational arithmetic (`fractions.Fraction`), reproducible with the Python standard library | R ≤ 24 over ℚ (960/960 identities + 2000 random products); same over ℚ(√6); rational file = rescaling of the ℚ(√6) file; Koszul ranks ⇒ R ≥ 17; multi-Koszul rank 615 ⇒ R ≥ 18; Jacobian kernel dimensions 63 / 51 (exact, ranks mod p) |
| **[A]** | analytic argument written in the paper | flattening inequality; rescaling lemma (automorphisms of `T`); smooth point / orbit lemma (given the exact kernel dimensions) |
| **[H]** | heuristic / exploratory, no claim depends on it | the numerical search that produced the solution (`search/`); the R ≤ 23 experiments (`search/r23/`); absence of signed-permutation symmetry of the 24-term set (floating point) |
| **[Open]** | not checked | comparison of 24 with the literature for this format; any decomposition with R ≤ 23 (none found, not excluded); border rank < 24; other components / zero patterns of the 24-term variety; lower bounds above 18 (larger Young flattenings; the scanned multi-Koszul family stops at 18) |

Reproduction status: every script in `verification/code/` was run (Python 3.12.3; the first four on 2026-12-15, `jacobian_gauge.py` added and all re-run on 2026-12-19) and passes; logs are in `verification/logs/`.
**The search that discovered the solution is not a push-button pipeline** (its intermediate state is not archived); the certificate is what is reproducible.
This is not a machine-checked formal proof, and I have **not** checked whether 24 beats the best known value for this format. Open items are in Section 6 of the paper.

## Repository layout

```
paper/main.tex                 LaTeX source
paper/main.pdf                 compiled paper
data/                          the decompositions (JSON): rational and ℚ(√6)
scripts/sanity_check.py        floating-point sanity check (not a certificate)
scripts/multiply_24.py         usage example: A@B with 24 products
verification/code/             exact verification scripts (standard library only)
verification/logs/             run logs and environment
verification/run_all.sh        re-run everything (< 15 s)
verification/README.md         what was re-run / not re-run
verification/report_discovery_2026-12-15.md   how the solution was found, incl. dead ends
verification/notes_2026-12-13.md              earlier research notes (numerical R ≤ 24, Koszul table)
search/                        exploratory discovery scripts (numpy / scipy / mpmath; not push-button)
search/r23/                    R ≤ 23 experiments of 2026-12-19, with README recording every run (numpy / scipy)
```

## Reproduce

```bash
# build the paper
cd paper && latexmk -pdf main.tex

# exact verification of everything (no third-party packages)
bash verification/run_all.sh

# or one at a time
python3 verification/code/verify_rational.py
python3 verification/code/koszul_lower_bound.py
python3 verification/code/multi_koszul_18.py          # R >= 18 (standard library only)
python3 verification/code/multi_koszul_exact_scan.py  # optional, needs SymPy
python3 verification/code/jacobian_gauge.py

# use the algorithm
python3 scripts/multiply_24.py
```

`scripts/sanity_check.py` uses ordinary floating point; it is **not** a certificate. The certificate is `verify_rational.py`, which builds `T` directly from
the definition `AB` and checks all 960 coefficient identities exactly.

## Citation

See [`CITATION.cff`](CITATION.cff) (GitHub's *Cite this repository* button), or cite the archived version:

> Park JuHyeok. *An Exact Rational Rank-24 Algorithm for 4×4 Skew-Symmetric × Symmetric Matrix Multiplication* (v0.3.0, working draft). Zenodo, 2026. https://doi.org/10.5281/zenodo.25416284

## AI-assistance statement

This work was produced with substantial AI assistance. The numerical search, the identification of the algebraic structure (ℚ(√6) and the rescaling that removes √6),
the verification scripts, the LaTeX note and this repository's structure were prepared with Claude (Anthropic). The author takes responsibility for the contents.
The paper has **not been peer reviewed**; the [E] claims rest on short exact-arithmetic scripts that readers should re-run. Errors are possible — please open an issue if you find one.

## License

- **Code** (`scripts/`, `verification/code/`, `search/`): MIT — see [`LICENSE`](LICENSE).
- **Paper text** (`paper/`): CC BY 4.0 — https://creativecommons.org/licenses/by/4.0/ (share and adapt with attribution to Park JuHyeok).
- **Data** (`data/`): CC0 / public domain (a list of rational numbers).

## Integrity

`CHECKSUMS.sha256` lists SHA-256 digests of the compiled paper and the data files. Verify with `sha256sum -c CHECKSUMS.sha256` (Linux/macOS) or
`Get-FileHash paper\main.pdf -Algorithm SHA256` (PowerShell).
