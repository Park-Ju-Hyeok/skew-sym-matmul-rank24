# Discovery report (2026-12-15): from a numerical rank-24 solution to an exact rational one

Starting point: `notes_2026-12-13.md` (R ≤ 24 numerical only, rounding attempts failed; R ≥ 17 reproduced).
The earlier working files (`als.py`, `sol_r24.npz`, …) were no longer available, so everything was rebuilt.

## Timeline

1. **Rebuild** tensor `T` (6×10×16) from `A·B`; Levenberg–Marquardt with analytic Jacobian, random start (seed 0): rank-24 solution, relative error 3e-15, 22 s.
2. **Gauge fixing + greedy zeroing**: per-term scalings fixed by setting the largest entry of `u_r`, `v_r` to 1; zeroing the smallest entry and refitting worked 71 times, then stalled (refit error ≈ 1e-4). Remaining family dimension: 3.
   Fixing those 3 parameters to arbitrary rationals gave entries that are *not* small-denominator rationals (error ≥ 1e-5 even with denominator 10⁴): dead end.
3. **IRLS (reweighted ℓ₁)** from the same solution: 389 / 768 entries driven to 0; fixing that zero pattern keeps an exact fit (1.6e-15). After scale normalisation: 3 free parameters, 80/115/184 nonzeros in U/V/W.
4. **Rational-value DFS** over the 3 parameters (values k/q, q ≤ 8): no point with all U,V entries rational (best deviation 3e-4 at denominator 60). Dead end.
5. **60-digit Newton refinement** (float Jacobian, mpmath residual) of the point from 4. Entries came out *near* `√6`-type numbers but off by 1e-17 (relative 2.78e-17) or 1e-4:
   * the 1e-17 closeness is an **artefact of `mpmath.findpoly`** (triple-root polynomial `(1-24x²)³` tolerates 1e-17 errors at tolerance 1e-38) — *not* an identification;
   * but it did suggest that the sparse point sits near a special point with entries in `ℚ(√6)`.
6. **Special point**: release the 3 pinned parameters, set one entry to `1/(2√6)` → nullity 3→2; set entries to `1/6`, `4/21` → nullity 0. Now 324 of 328 free nonzero entries are `p/q` or `p√6/q` (tolerance 1e-9, q ≤ 96). Rounding them exactly and re-solving the other four at 70 digits: residual 9e-65; PSLQ gives `-49√6/192`, `7√6/144`, `-7√6/144`, `8√6/147`.
7. **Exact check over ℚ(√6)**: 960/960 identities (`verify_Qsqrt6.py`).
8. **Parity/grading analysis**: the √6-parity of the entries splits as (row parity) + (term parity) for each of U, V, W. Up to a global shift of the U-grading the row parities equal `ε_i+ε_j`, `ε_j+ε_k`, `ε_i+ε_k` with `ε=(0,1,1,0)` — the parities of the automorphism `P = diag(1,√6,√6,1)` of `T`.
9. **Rescaling** by that automorphism + per-term column scaling ⇒ rational file; sign conventions found by trying all `ε ∈ {0,1}⁴` × 8 sign patterns; only `ε=(0,1,1,0)` with exponents `(+,−,+)` works (`rationalize.py`).
10. **Independent check** of the rational file against `A·B` on 2000 random rational pairs; later reproduced by the stdlib scripts in `code/`.

## Things that did *not* work / corrections made along the way

* greedy zeroing alone (stalls at 71 zeros; the resulting 3-parameter family has irrational points for every rational choice tried);
* naive rounding of the numerical solution (already failed in the 2026-12-13 notes);
* `findpoly`-based identification (artefact, see step 5);
* an earlier remark that "√6 might mean no rational rank-24 algorithm exists" was wrong — it is removed by the automorphism.

## Not done

* no search for `R ≤ 23` in this session;
* no literature comparison for `so(4)×Sym(4)`;
* the discovery scripts in `../search/` depend on intermediate `.pkl`/`.npy` files that are not archived; the *certificate*, not the search, is what is reproducible.
