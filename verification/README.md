# Verification artifacts

Scripts are in `code/` (Python standard library only), run logs in `logs/`, discovery history in `report_discovery_2026-12-15.md`,
earlier research notes (numerical R ≤ 24, Koszul table) in `notes_2026-12-13.md`.
Run everything: `bash verification/run_all.sh` (< 5 s, no third-party packages).

## What was re-run (2026-12-15, Python 3.12.3) — all reproduced

| Script | Result | Log |
|---|---|---|
| `verify_rational.py` | 960/960 coefficient identities exact over ℚ; 2000 random exact products equal `A@B`; rank 24, 379 nonzeros, max denominator 1152 | `logs/verify_rational_py.log` |
| `verify_Qsqrt6.py` | 960/960 exact over ℚ(√6); 379 nonzeros, 188 involve √6 | `logs/verify_Qsqrt6_py.log` |
| `derive_rational_from_Qsqrt6.py` | isotropy rescaling (`ε=(0,1,1,0)`) + column rescaling of the ℚ(√6) file reproduces `data/skewsym_r24_rational.json` entry by entry | `logs/derive_rational_from_Qsqrt6_py.log` |
| `koszul_lower_bound.py` | ranks of Φ_p, p=0..5: 10, 60, 150, 165, 80, 15 (mod 2³¹−1 and mod 1000003); bounds 10, 12, 15, **17**, 16, 15 | `logs/koszul_lower_bound_py.log` |
| `../scripts/sanity_check.py` | floating-point check (worst error 1e-14) — **not** a certificate | `logs/sanity_check_py.log` |

`verify_rational.py` and `koszul_lower_bound.py` build `T` from the definition `A·B`; neither reads any coefficient from the search code.

## What was NOT re-run / not claimed

- The discovery pipeline in `../search/` (LM, IRLS, DFS, 70-digit refinement, grading analysis). It was run interactively on 2026-12-15; its intermediate state files are not archived, so it is a record, not a one-command reproduction. It needs `numpy`, `scipy`, `mpmath`.
- Comparison with the literature for this tensor format: **not done**.
- Any decomposition with R ≤ 23: none found; numerical attempts at 23 and 22 (notes of 2026-12-13) failed.
- Lower bounds above 17 (larger Young flattenings): not computed.
- The Koszul bound relies on Lemma 3 of the paper (flattening inequality, short proof given there) and on ranks modulo primes (valid lower bounds for the rank over ℚ).

## To finish

1. Archive the search state (`*.pkl`) or turn `search/` into a seeded one-command pipeline.
2. Literature search for the best known rank of `so(4)×Sym(4)` and of related structured formats.
3. Try the same pipeline (IRLS → pin the few free parameters → isotropy rescaling) for R = 23.
4. Optional: emit a machine-readable certificate for other proof assistants (the data file is already one).
