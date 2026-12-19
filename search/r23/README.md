# Attempts at R ≤ 23 (2026-12-19) — exploratory, tag [H]

Requires `numpy`, `scipy`. **Not push-button**: runs are wall-clock limited (1 CPU core), and numbers can vary in the last digits
between machines. Nothing in the paper's [E]/[A] claims depends on these scripts. The negative results here are **evidence only**.

| File | Purpose |
|---|---|
| `lm.py` | the tensor `T`, residual, Jacobian (dense reference implementation) |
| `eq.py` | fast Jacobian (`jacfast`, `jacfastT`), equivariant ansatz (`build`: cyclic group ⟨P⟩ of automorphisms of T permuting the terms), regularised LM (`lmreg_g`) |
| `uncon.py R N seed0 tmax` | unconstrained regularised LM from N Gaussian starts (σ = 0.5) |
| `traj23.py R seed total_s` | one start with a slow μ-schedule, printing residual and term norms every ≈ 400 iterations |
| `drive.py CONFIG R budget seed0 tmax` | equivariant searches (Z2, Z3, Z4 classes) |
| `symmetry_check.py` | signed-permutation symmetries of the stored 24-term set (floating point) |

Regularised LM: minimise `|res|² + μ|p|²`, μ₀ = 3·10⁻², multiplied by 0.99 (or 0.995 in `traj23.py`) per iteration down to 10⁻¹³; the
reported residual is the unregularised relative error `|res|/|T|`.

## Results (all runs on one CPU core)

**Control, unconstrained, R = 24** (`uncon.py 24 3 0 90`, seeds 0–2, ≈ 2000 iterations each):
relative error 2.5·10⁻¹⁰, 4.4·10⁻¹⁰, 2.5·10⁻¹⁰, still decreasing when the time limit hit; largest entry 1.6, 1.6, 1.3 (bounded).

**R = 23, unconstrained** (`uncon.py 23`, seeds 0–6, 90 s for seeds 0–2 and 68 s for seeds 3–6):

| seed | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|---|
| relative error | 5.8e-4 | 1.0e-1 | 1.2e-3 | 3.2e-3 | 1.4e-1 | 1.4e-3 | 1.6e-3 |
| largest entry | 56.0 | 24.3 | 36.6 | 23.3 | 7.6 | 22.4 | 24.3 |

No start approached an exact solution.

**Trajectories** (`traj23.py`, slower schedule; "max term" = largest `|u_r||v_r||w_r|`):

| run | time | residual | max term |
|---|---|---|---|
| R=23 seed 0 | 91 s | 2.8e-3 | 1.2·10⁴ |
| | 183 s | 4.4e-4 | 4.9·10⁵ |
| | 276 s | 3.6e-4 | 7.5·10⁵ |
| R=23 seed 5 | 107 s | 1.1e-3 | 2.0·10⁴ |
| R=22 seed 0 | 110 s | 1.9e-2 | 4.3·10⁵ |

The residual decreases slowly while the term norms grow without bound — the signature of a *diverging* approximate decomposition
(border-rank-type behaviour), as opposed to convergence to a rank-23 decomposition. Two R=23 runs and one R=22 run is far too little to
conclude anything about border rank.

**Equivariant ansatz.** The control at R = 24 failed for every symmetry tried, so *no* R = 23 equivariant search was run (a failed search
in a setting that cannot even find R = 24 says nothing):

| group (acting by automorphisms of T) | starts | best error at R = 24 |
|---|---|---|
| Z2, P = diag(1,1,−1,−1) | 8 (plain LM) / 7 (regularised) | 1.8e-2 / 2.0e-4 |
| Z2, P = diag(1,1,1,−1) | 5 | 1.1e-1 |
| Z2, P = (01)(23) | 6 | 1.4e-2 |
| Z2, P = (01) | 7 | 4.7e-2 |
| Z3, P = (012) | 1 (6000 its) | 2.9e-1 |
| Z4, P = (0123) | 1 (6000 its) | 9.7e-2 |

**Symmetry of the known solution** (`symmetry_check.py`): among the 384 signed permutations only ±I (acting trivially) preserve the stored
24-term set. This tests one point of the GL₄-orbit and only monomial P.
