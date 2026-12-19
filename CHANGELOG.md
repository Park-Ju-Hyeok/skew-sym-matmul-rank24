# Changelog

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
