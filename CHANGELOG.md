# Changelog

## 0.3.0 — 2026-12-19
Changed (lower bound): **R(T) ≥ 18** (was 17).
- New multi-factor Koszul flattening K_(5,7,0): Λ⁵A⊗Λ⁷B → Λ⁶A⊗Λ⁸B⊗C (720 × 720), rank 615 over ℚ (also mod 2³¹−1 and mod 1000003), rank-one multiplier 36, 17·36 = 612 < 615 ⇒ ⌈615/36⌉ = 18.
  Paper Section 3 (Lemma `lem:mk`, Proposition `prop:lb18`, Remark on the scan), abstract, results list, status table, README, `verification/README.md` updated.
- New scripts in `verification/code/`: `multi_koszul_18.py` (standard library), `multi_koszul_exact_scan.py` and `multi_koszul_scan15.py` (need SymPy; scan of the multi-Koszul family, best bound 18, none ≥ 19). Logs in `verification/logs/`, added to `run_all.sh`.
- The earlier bound R ≥ 17 (single-factor, `koszul_lower_bound.py`) is kept as a superseded intermediate result; its script and log are unchanged.
- Upper bound, data files and all other scripts unchanged. The comparison with the literature is still not done.

## 0.2.0 — 2026-12-19
Added (no change to the certificate or to any earlier claim):
- **Section 6, local rigidity** [E]/[A]: at the stored rational solution `dim ker J = 63 = 48 + 15` (per-term scalings + GL₄), and `51 = 48 + 3`
  with the zero pattern frozen; the solutions near the point form one gauge orbit. This answers the former open question in Remark 6:
  the √6 of the sparse solution is a gauge artefact of the pinning. New script `verification/code/jacobian_gauge.py`, log in `verification/logs/`,
  added to `run_all.sh`.
- **Section 7, attempts at R ≤ 23** [H]: no decomposition found; the best R = 23 runs are approximate decompositions with diverging coefficients
  (evidence only). Equivariant (Z2/Z3/Z4) searches did not even find R = 24 in the control, so no symmetric R = 23 search was run. Scripts and every
  run in `search/r23/`.
- Status table, open problems, abstract, results list, AI-assistance statement, README, `verification/README.md`, CITATION updated.

Unchanged: `data/*.json`, `verify_rational.py`, `verify_Qsqrt6.py`, `derive_rational_from_Qsqrt6.py`, `koszul_lower_bound.py`.

## 0.1.0 — 2026-12-15
First version: rank-24 rational certificate, Koszul lower bound R ≥ 17.
