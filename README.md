# PC-1876: Forensic Solver Audit, Basin-Fingerprinting Repair, and Multi-Protocol Non-Edwards Basin Weights

Self-contained, machine-verified **partial result** for Physics Commons problem **PC-001876** (*Incorporating non-Edwards protocol basin weights into the exact mean-field theory of jamming*).

> **Scope:** This repository does **not** derive the $d \to \infty$ dynamical mean-field theory basin-weight functional or decide whether protocol weighting shifts ensemble averages in the joint $N \to \infty,\, d \to \infty$ limit. It audits the archived `PC-1876` dataset (`512` replicas, `fam11` `solve.cpp` SHA-256 `e3d31828...`, shared byte-identically with `PC-4645` `#7327`, `PC-6774` `#7350`, and `PC-1875` `#7367`), fixes four solver/fingerprinting defects, publishes **`18,816` converged, rigidity-certified repaired runs** across monodisperse `N = 16, 20, 24, 28` and amorphous 3D 50:50 binary `1.4:1` `N = 16` packings over multiple protocols and densities, and provides a pure Python 3 stdlib verifier (`verify.py`, `verify.sh`).

## Key Verified Findings

1. **Archived `PC-1876` Audit (`512` replicas, monodisperse `phi = 0.68`, `N = 16, 20, 24, 28`):**
   - **Euler timeout (`1/512`):** Shard 2 seed `1876002000102` stops at `100,000` steps (`grad_rms = 7.554e-06`, `z = 94`); converging Euler takes `141,307` steps (`z = 96`, `E = 1.613798e-03`), while RK4 reaches a distinct packing `8.1e-09` away in energy and FIRE reaches `E = 6.548729e-04`.
   - **Unjammed ghost-contact contamination & sign flip (`154/512 = 30.1%`):** `56/128` (`N = 16`) and `98/128` (`N = 20`, `Q6 = 0.5260–0.5279`) are unjammed crystals (`E <= 5.81e-27` after `gtol = 1e-13`) with `21–67` ghost contacts (`36` with `rattlers_lb < 20`). Including them flips `E_w - E_eq` from negative to positive at both `N = 16` (`-6.706e-04` -> `+9.400e-04`) and `N = 20` (`-1.401e-03` -> `+1.287e-04`).
   - **Rattler-splitting fingerprint bug:** All-particle `sorted_distances` splits four replicas of the same `N = 24` backbone (`E = 1.7806498406e-03`, `n_nr = 23` + 1 rattler) into `3` clusters (`2, 1, 1`). Peeling rattlers first merges them into `1` cluster (`4`).
   - **Fixed-step Euler basin distortion:** On `N = 24` (`128` matched seeds), `euler_orig` (`dt = 0.28/27`) matches adaptive `rk4_rand` on only `70/128` (`54.7%`); `euler_small` (`dt = 0.28/108`) raises agreement to `94/128` (`73.4%`). Inertial FIRE matches RK4 on only `24/128` (`18.8%`) at `N = 24` and `116/1024` (`11.3%`) on binary `1.4:1` `N = 16`.
   - *(Unlike polydisperse `PC-4645`, monodisperse `a = 1` satisfies `2*0.06 = 0.12 < 0.20`, so Verlet skin does not miss contacts, though `1.20 > L/2 = 1.1548` at `N = 16`. `solve_fixed.cpp` uses exact $O(N^2)$ pair evaluation everywhere.)*

2. **Monodisperse `PC-1876` Multi-Protocol Study (`5,504` runs, `phi = 0.68`):**
   - `5,504/5,504` converged (`grad_rms <= 1e-13`), `0` positive-energy non-collectively-jammed states.
   - Across `5` protocols on `N = 24` (`euler_128, rk4_128, fire_512, fire_hs_512, rk4_hs_256`), the top-5 shared-basin contingency test gives **`G = 71.7906`, `df = 20`, `p = 9.27e-08`**. The dominant commensurate `Z_nr = 8.0, Q6 = 0.3310` packing (`E = 3.12385e-04`, matching `PC-6774` `#7350`) absorbs `18.8%` (`euler`), `22.7%` (`rk4_rand`), `26.8%` (`fire_rand`), `37.9%` (`rk4_hs`), and `40.6%` (`fire_hs`).

3. **Amorphous 3D 50:50 Binary `1.4:1` Control (`N = 16`, `13,312` runs, `13,308` collectively jammed):**
   - `bin16_fire_rand_p68` (`4096/4096` jammed): `K = 3,323`, `c_max = 18` (`log10 p_max <= -11.17` vs uniform on `K_obs`, `-23.2` vs `Chao1 = 17,955`), `N_eff,coll = 4,621`, `E_w - E_eq = -7.31%` (strictly amorphous `f_xtal_7 = 0, Q6 < 0.20`, `n = 3,538`: **`-6.30%`**).
   - **Withdrawn equal-$n$ overcompression trend (coverage-matched audit):** The earlier equal-$n$ (`2048`) density trend (`N_eff,coll / Chao1 = 0.364 -> 0.412 -> 0.596`, `|E_w - E_eq| / E_eq = 5.04% -> 5.05% -> 2.92%`) and its reading as consistent with equal weighting at unjamming are **withdrawn**. At fixed `phi = 0.68`, `[:2048]` gives ratio `0.412` (`C_GT = 0.2124`) while `[2048:]` gives `0.352` (`C_GT = 0.2017`; random `2048` mean `0.358 ± 0.041`), and `n = 4096` gives `0.257` (`C_GT = 0.2937`). Subsampling `phi = 0.68` (`m = 560`) and `0.70` (`m = 380`) to match `phi = 0.65`'s coverage (`C_GT = 0.0875`) gives ratios `0.631 ± 0.164` and `0.763 ± 0.181` vs `0.596 ± 0.131`, and energy shifts `-2.09% ± 0.46%` and `-1.45% ± 0.38%` vs `-2.92% ± 0.40%` (disappearing; matched `C_GT ≈ 0.271` between `0.68` and `0.70` also shows no such trend). Only the unbiased effective state count `N_eff,coll` clearly grows as `phi` drops (`3,517 ± 352 -> 4,621 ± 379 -> 17,148 ± 2,772`).
   - Protocol shifts at `phi = 0.68`: `fire_rand` vs `fire_hs` (`t_Welch = +9.75`, `-8.8%` in `E_w`), `fire_rand` vs `fire_soft` (`t_Welch = +5.85`, `-5.4%`), `fire_rand` vs `rk4_rand` (`t_Welch = +0.29` despite only `11.3%` matched-seed basin agreement).

## Reproducibility

Requires only Python 3 standard library:

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```

Produces byte-identical output matching [`check_output.txt`](check_output.txt) (SHA-256 `9316ef7ed0e123fb85ff2ed68e7076fdae446cb862b6c668c53bfd43f17c7ed4`), independently recomputes all `18,816` configurations from raw `(coords, L)`, verifies `112` `Q6/Q4` calculations, `20` Gaussian-elimination `rank(R)` checks, and coverage-matched `bin16` density subsampling (`1,000` draws), rejects `10/10` fail-closed tamper tests, and ends with `VERDICT: PASS`.

## Repository Contents

- [`proof.md`](proof.md) — Full technical audit, model definitions, protocol tables, literature verification, and explicit limitations.
- [`verify.py`](verify.py) / [`verify.sh`](verify.sh) — Pure-stdlib verifier and 10 tamper tests.
- [`check_output.txt`](check_output.txt) — Canonical deterministic verifier output.
- [`summary.json`](summary.json) — Machine-readable summary of all audited metrics and statistical tests.
- [`log.md`](log.md) — Chronological audit, repair, run, and verification log.
- [`manifest.json`](manifest.json) — Top-level SHA-256 manifest of repository files.
- [`data/`](data/) — Deterministic `gzip -9 -n` archives (`35` files, `12,985,241` gz bytes / `37,769,042` raw bytes) and `data/manifest.json`.

## License

Code is licensed under Apache-2.0 and text/data under CC BY 4.0 unless otherwise noted.
