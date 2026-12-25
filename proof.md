# PC-1876: Forensic Solver Audit, Basin-Fingerprinting Repair, and Multi-Protocol Non-Edwards Basin Weights in 3D Frictionless Sphere Packings

**Problem:** Physics Commons **PC-001876** — *Incorporating non-Edwards protocol basin weights into the exact mean-field theory of jamming*  
**Claim:** `partial result` (does **not** derive the infinite-dimensional $d \to \infty$ dynamical mean-field theory basin-weight functional or prove whether protocol weighting shifts ensemble averages in the joint $N \to \infty,\, d \to \infty$ limit).

---

## 1. Scope and Shared `fam11` Lineage Disclosure

This submission audits and repairs the archived `PC-1876` computational dataset (`512` replicas across `N = 16, 20, 24, 28` monodisperse 3D spheres at fixed $\varphi = 0.68$), eliminates four distinct solver/analysis defects, and quantifies protocol-dependent non-Edwards basin weights across **18,816 converged, rigidity-certified repaired runs** spanning both monodisperse finite-size boxes (`PC-1876` target ensemble, `5,504` runs) and a non-crystallizing 3D 50:50 binary `1.4:1` amorphous control (`13,312` runs).

**Shared lineage disclosure:** The archived solver `data/solve.cpp.gz` (decompressed SHA-256 `e3d31828b8fff9238f5150febd5f29c07e785266803416ffdc8cb4bb9fab2346`, `6,668` bytes) is **byte-identical** to the shared `fam11` code base audited in sibling Physics Commons submissions:
- `PC-4645` ([#7327](https://github.com/OpenRSI-Foundation/physics-commons/issues/7327)) — polydisperse $D^{-3}$ hard-sphere compression bisection,
- `PC-6774` ([#7350](https://github.com/OpenRSI-Foundation/physics-commons/issues/7350)) — monodisperse 3D hard-sphere jamming density of states,
- `PC-1875` ([#7367](https://github.com/OpenRSI-Foundation/physics-commons/issues/7367)) — binary `1.4:1` hard-sphere force and gap exponents.

Unlike those three compression-bisection branches, `PC-1876` executes the **`trace`-only fixed-density descent branch** (`pc == 1876`, lines 126–145 of `solve.cpp`): $d = 3$, monodisperse diameter $a_i = 1$, $N = 16 + 4 \cdot \mathrm{shard} \in \{16, 20, 24, 28\}$, fixed packing fraction $\varphi = 0.68$, uniform random initial coordinates, overdamped Euler descent (`dt = 0.28 / d^3 = 0.28 / 27 \approx 0.0103704`, cap `100,000` steps, stop `grad_rms < 1e-10`), and all-particle `sorted_distances` output.

---

## 2. Exact Model and Observables

For $N$ frictionless spheres with diameters $a_i$ in a periodic cubic box of side length
$$L = \left(\frac{\sum_{i=1}^N (\pi/6) a_i^3}{\varphi}\right)^{1/3}, \qquad \sigma_{ij} = \tfrac{1}{2}(a_i + a_j),$$
minimum-image separation $\mathbf{r}_{ij}$ ($r_{ij} = |\mathbf{r}_{ij}|$) defines the harmonic repulsive potential
$$U = \frac{1}{2} \sum_{i<j,\, r_{ij} < \sigma_{ij}} h_{ij}^2, \qquad h_{ij} = d\!\left(1 - \frac{r_{ij}}{\sigma_{ij}}\right), \qquad d = 3.$$
Reported observables match archived `solve.cpp`:
- Normalized energy: `energy_over_Nd` $= U / (Nd)$.
- Forces: $\mathbf{f}_i = -\nabla_i U = \sum_{j \neq i,\, r_{ij}<\sigma_{ij}} \frac{d h_{ij}}{r_{ij}\sigma_{ij}} \mathbf{r}_{ij}$.
- RMS force per particle: `grad_rms` $= \sqrt{N^{-1}\sum_{i=1}^N |\mathbf{f}_i|^2}$.
- Virial pressure: `virial_pressure` $= (d L^d)^{-1} \sum_{i<j,\, r_{ij}<\sigma_{ij}} \frac{d h_{ij}}{\sigma_{ij}} r_{ij}$.
- Iterative rattler peeling removes vertices with degree $\le d = 3$, yielding non-rattler count $N_{\mathrm{nr}}$, backbone contacts $N_{c,\mathrm{nr}}$, coordination $Z_{\mathrm{nr}} = 2 N_{c,\mathrm{nr}} / N_{\mathrm{nr}}$, and Maxwell deficit $\Delta N_c = N_{c,\mathrm{nr}} - [d(N_{\mathrm{nr}} - 1) + 1]$.
- **Collective-jamming certification** (Donev et al. 2004): cyclic Jacobi diagonalization of both $R^\top R$ (where $R$ is the $N_{c,\mathrm{nr}} \times 3 N_{\mathrm{nr}}$ rigidity matrix) and the full prestress Hessian $H$ on the non-rattler backbone requires:
  1. $N_{\mathrm{nr}} > 4$,
  2. $\mathrm{nullity}(R) = 3$ and $\lambda_3(R^\top R) > 10^{-8}$ (only the 3 uniform translations are zero modes; catches coplanar/hemispherical 4-contact rattlers and sliding planes),
  3. at least one state of self-stress $N_{\mathrm{sss}} = N_{c,\mathrm{nr}} - \mathrm{rank}(R) \ge 1$,
  4. positive force balance ($\max_u |\mathbf{f}_u^{\mathrm{nr}}| < \max(10^{-10}, 100\,\mathrm{gtol})$ and $\min_{ij \in \mathrm{nr}} F_{ij} > 100 \max(\max_u |\mathbf{f}_u^{\mathrm{nr}}|, 10^{-16})$),
  5. positive-definite nontrivial Hessian ($\lambda_3(H) > 0$).
- **Bond-orientational order** (Steinhardt et al. 1983; ten Wolde et al. 1996): global $Q_6, Q_4$ and local crystalline fractions $f_{\mathrm{xtal},7}, f_{\mathrm{xtal},8}$ with cutoff $r_c = 1.40\,\sigma_{ij}$ (plus $Q_6$ at $r_c = 1.20\,\sigma_{ij}$).

---

## 3. Forensic Audit of Archived `PC-1876` (`512` Replicas)

All four archived shards (`orig_results_{0..3}.json.gz`, `128` replicas each, exact seeds `187600{sh}000000..+127`) were audited directly and reproduced from identical seeds.

| Shard | $N$ | $L/2$ | Conv. (`grad < 1e-10`) | Unjammed (`e < 1e-10`) | Ghost-contact unj. (`z>0`) | `rat_lb < N` among unj. | Naive all-cl. $E_w - E_{\mathrm{eq}}$ | Jammed-only $E_w - E_{\mathrm{eq}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `16` | `1.1548` | `128/128` | `56` (`43.8%`) | `56` (`z=21..31`) | `0` | `+9.400e-04` | `-6.706e-04` |
| `1` | `20` | `1.2440` | `128/128` | `98` (`76.6%`) | `98` (`z=32..67`) | `36` | `+1.287e-04` | `-1.401e-03` |
| `2` | `24` | `1.3219` | `127/128` | `0` (`0.0%`) | `0` | `0` | `-7.324e-04` | `-7.324e-04` |
| `3` | `28` | `1.3916` | `128/128` | `0` (`0.0%`) | `0` | `0` | `-4.839e-04` | `-4.839e-04` |

Four concrete bugs/artifacts affect the archived `PC-1876` run and its naive analysis recipe:

1. **Euler iteration-cap timeout (`1/512`):** Shard 2 seed `1876002000102` stops at `100,000` steps (`t = 1037.04`) with `grad_rms = 7.554444e-06`, `contacts = 94`, `rattlers_lower_bound = 4`, and `E = 1.6138012215e-03`. Converging the same Euler dynamics to `grad_rms < 1e-13` requires `141,307` steps and closes two additional contacts (`contacts = 96`, `n_nr = 24`, `E = 1.6137981359e-03`, `Q6 = 0.1907`). From the exact same initial seed, adaptive RK4 reaches a **different** state separated by only `8.1e-09` in energy (`9,379` steps, `contacts = 96`, `E = 1.6138062360e-03`, `Q6 = 0.1820`), while FIRE jumps to a completely different basin (`588` steps, `contacts = 88`, `E = 6.5487289736e-04`, `Q6 = 0.2462`).
2. **Unjammed ghost-contact contamination and sign flip (`154/512 = 30.1%`):** At $N = 16$ (`56/128`, median `e = 8.586e-22`, $Q_6 \in [0.3696, 0.4873]$) and $N = 20$ (`98/128`, median `e = 3.356e-21`, $Q_6 \in [0.5260, 0.5279]$), spheres relax into unjammed ordered crystals ($\varphi_J > 0.68$), yet stopping at `grad_rms = 1e-10` leaves `21–67` ghost contacts (`36` at $N=20$ even show `rattlers_lower_bound < 20`). Tightening to `grad_rms < 1e-13` drives these energies down to $\le 5.81\times 10^{-27}$ (many to exact `0.0`). Treating unjammed replicas as singleton clusters **flips the sign** of $E_w - E_{\mathrm{eq}}$ from negative to positive at both $N = 16$ and $N = 20$.
3. **All-particle `sorted_distances` rattler splitting:** The archived README prescribes clustering by energy and all-particle `sorted_distances`. In shard 2, four replicas (`1876002000026`, `1876002000027`, `1876002000110`, `1876002000126`) share identical energy `E = 1.7806498406e-03`, `contacts = 90`, and `n_nr = 23` (1 free rattler). Because the rattler stops at different positions inside its cage, all-particle `sorted_distances` falsely splits **1 jammed state** into **3 clusters (sizes `2, 1, 1`)**. Peeling rattlers before computing `sorted_distances` collapses all 4 replicas into **1 cluster (size `4`)**.
4. **Fixed-step Euler distortion of steepest-descent basins:** Consistent with Suryadevara, Casiulis, and Martiniani (*PNAS* 2026, `arXiv:2409.12113`), finite-step Euler distorts basin assignments markedly relative to accurate continuous-time gradient flow ($\dot{\mathbf{x}} = \mathbf{f}(\mathbf{x})$). On `N = 24` (`128` matched seeds):
   - `euler_orig` (`dt = 0.28/27 = 0.01037`) vs adaptive `rk4_rand` (`rtol = 1e-6`): **`70/128` (`54.7%`)** identical basin.
   - `euler_orig` vs `euler_small` (`dt = 0.28/108 = 0.00259`): **`77/128` (`60.2%`)** identical basin.
   - `euler_small` vs `rk4_rand`: **`94/128` (`73.4%`)** identical basin (monotonically converging toward ODE flow as `dt -> 0`).
   - Across `N = 16, 20, 24, 28`, `rk4_rand` vs inertial `fire_rand` agrees on only `15/59`, `7/8`, `24/128` (`18.8%`), and `6/128` (`4.7%`) jointly jammed matched seeds; on binary `1.4:1` `N = 16` (`bin16`), FIRE vs RK4 agrees on only **`116/1024` (`11.3%`)**.

*(Verlet-skin check: Unlike polydisperse `PC-4645`, monodisperse $a_i = 1$ satisfies $2 \times 0.06 = 0.12 < 0.20$, so the Verlet skin does not miss contacts in `PC-1876`; however, the neighbor cutoff $1.20 > L/2 = 1.1548$ at $N = 16$. The repaired solver replaces Verlet lists with exact $O(N^2)$ minimum-image evaluation everywhere, fixes `Box::set()`'s guard to `L > 0.0`, and uses case-insensitive non-finite checks.)*

---

## 4. Repaired Solver Validation (`data/solve_fixed.cpp.gz`)

`solve_fixed.cpp` (`--selftest`, decompressed SHA-256 `65be6103c2f5b45f3b5c8caace38794ac5ea7c7c57346bfe952d777b951d4aa0`) validates:
- **Binary `1.4:1` analytic derivatives** ($N=10, \varphi=0.75$, central FD step $\epsilon = 10^{-4}$): `max_grad_err = 8.401e-08`, directional Hessian curvature `cur_an = cur_fd = -2.402`, `rel_err = 2.379e-07` (and `1.171e-08` in independent Python check at $\epsilon = 10^{-4}$).
- **FCC `2x2x2` ($N=32$) Steinhardt & rigidity check:** `Q6 = 0.574524`, `Q4 = 0.190941`, `f_xtal_7 = 1.000000`, `collectively_jammed(0.742) = 1`, `n_sss = 99`.

**Global production QA (`18,816` repaired replicas across `28` datasets):**
- `18,816 / 18,816` converged (`max grad_rms = 1.000e-13`).
- `17,197` first-order collectively jammed, `1,619` unjammed (`energy_over_Nd < 1e-12`), **`0` positive-energy non-collectively-jammed states**.
- Minimum nontrivial eigenvalues across all `17,197` jammed packings: `min(rtr_eig[3]) = 1.675e-03`, `min(hess_eig[3]) = 9.505e-04`.
- All datasets satisfy `L/2 > max(sigma_ij)` (smallest margin: binary `1.4:1` `N = 16` at $\varphi = 0.70$, $L/2 = 1.4096 > 1.40$).

Seven protocol modes share the same fixed-$\varphi$ energy landscape:
- `euler_orig`: archived Euler `dt = 0.28/27`, converged to `gtol = 1e-13`.
- `euler_small`: Euler `dt = 0.28/108`, converged to `gtol = 1e-13`.
- `rk4_rand`: adaptive step-doubling 4th-order Runge–Kutta gradient flow (`rtol_pos = 1e-6`, `dt_max = 0.04`).
- `fire_rand`: inertial FIRE minimization (Bitzek et al. 2006) from uniform random coordinates.
- `fire_hs` / `rk4_hs`: hard-sphere NVT Metropolis MC parent at $\varphi_0 = 0.48$ (`1,500` sweeps, zero overlaps) affinely inflated to target $\varphi$, followed by FIRE / adaptive RK4.
- `fire_soft`: soft-sphere NVT Metropolis MC at target $\varphi$ and raw temperature $T = 0.05$ (`1,500` sweeps), followed by FIRE.

---

## 5. Monodisperse `PC-1876` Results ($\varphi = 0.68$, $N = 16, 20, 24, 28$)

Clustering uses `(energy_over_Nd, backbone_sorted_distances)` with `e_tol = 1e-6`, `d_tol = 1e-4` (species-tagged `(SS, SL, LL)` for binary mixtures).

| Dataset | Unj. | Jam. | $K_{\mathrm{obs}}$ | $c_{\max}$ | $N_{\mathrm{eff}}^{\mathrm{emp}}$ | $H/\ln K$ | $E_w$ | $E_{\mathrm{eq}}$ | $\Delta E / E_{\mathrm{eq}}$ | $Q_{6,w}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `mono_euler_n16` | `56` | `72` | `38` | `11` | `16.2` | `0.891` | `7.653e-3` | `8.324e-3` | `-8.1%` | `0.234` |
| `mono_rk4_n16` | `52` | `76` | `35` | `12` | `15.9` | `0.894` | `7.581e-3` | `8.256e-3` | `-8.2%` | `0.240` |
| `mono_fire_comb512_n16` | `221` | `291` | `62` | `52` | `14.0` | `0.795` | `7.214e-3` | `8.270e-3` | `-12.8%` | `0.245` |
| `mono_hs_n16` | `287` | `225` | `40` | `55` | `10.1` | `0.783` | `6.880e-3` | `7.675e-3` | `-10.4%` | `0.263` |
| `mono_euler_n20` | `98` | `30` | `4` | `24` | `1.5` | `0.507` | `1.178e-3` | `2.578e-3` | `-54.3%` | `0.107` |
| `mono_rk4_n20` | `100` | `28` | `6` | `21` | `1.7` | `0.520` | `1.331e-3` | `2.866e-3` | `-53.6%` | `0.115` |
| `mono_fire_comb512_n20` | `392` | `120` | `13` | `101` | `1.4` | `0.314` | `1.125e-3` | `3.059e-3` | `-63.2%` | `0.093` |
| `mono_hs_n20` | `409` | `103` | `3` | `94` | `1.2` | `0.298` | `9.255e-4` | `2.436e-3` | `-62.0%` | `0.083` |
| `mono_euler_n24` | `0` | `128` | `55` | `24` | `12.5` | `0.816` | `1.527e-3` | `2.277e-3` | `-32.9%` | `0.245` |
| `mono_esmall_n24` | `0` | `128` | `57` | `27` | `14.1` | `0.838` | `1.598e-3` | `2.280e-3` | `-29.9%` | `0.247` |
| `mono_rk4_n24` | `0` | `128` | `66` | `29` | `12.7` | `0.823` | `1.592e-3` | `2.313e-3` | `-31.2%` | `0.247` |
| `mono_fire_n24` | `0` | `128` | `50` | `38` | `8.2` | `0.765` | `1.424e-3` | `2.327e-3` | `-38.8%` | `0.253` |
| `mono_fire_comb512_n24` | `0` | `512` | `135` | `137` | `10.7` | `0.729` | `1.425e-3` | `2.473e-3` | `-42.4%` | `0.251` |
| `mono_rk4_hs_n24` | `0` | `256` | `71` | `97` | `6.2` | `0.692` | `1.154e-3` | `2.138e-3` | `-46.0%` | `0.268` |
| `mono_hs_n24` | `0` | `512` | `99` | `208` | `5.5` | `0.640` | `1.127e-3` | `2.258e-3` | `-50.1%` | `0.270` |
| `mono_euler_n28` | `0` | `128` | `103` | `8` | `64.0` | `0.964` | `3.610e-3` | `4.094e-3` | `-11.8%` | `0.209` |
| `mono_rk4_n28` | `0` | `128` | `104` | `7` | `70.6` | `0.971` | `3.789e-3` | `4.246e-3` | `-10.8%` | `0.196` |
| `mono_fire_comb512_n28` | `0` | `512` | `352` | `37` | `73.4` | `0.915` | `3.631e-3` | `4.394e-3` | `-17.4%` | `0.203` |
| `mono_hs_n28` | `0` | `512` | `304` | `62` | `39.7` | `0.873` | `3.245e-3` | `4.146e-3` | `-21.7%` | `0.225` |

### `N = 24` $2 \times 2$ Factorial Contingency Test (Initial Distribution $\times$ Minimizer)

Across the top 5 shared basins of `mono24`, the protocol contingency test yields **$G = 71.7906$, $\mathrm{df} = 20$, $p = 9.27 \times 10^{-8}$**:

| Basin ($E$, $Z_{\mathrm{nr}}$, $Q_6$, $f_{\mathrm{xtal},7}$) | `euler_128` | `rk4_128` | `fire_512` | `fire_hs_512` | `rk4_hs_256` |
|---|---:|---:|---:|---:|---:|
| `3.12385e-4` ($8.000$, `0.3310`, `0.000`) | `24` (`18.8%`) | `29` (`22.7%`) | `137` (`26.8%`) | `208` (`40.6%`) | `97` (`37.9%`) |
| `1.06797e-3` ($7.500$, `0.2264`, `0.000`) | `21` (`16.4%`) | `16` (`12.5%`) | `51` (`10.0%`) | `35` (`6.8%`) | `21` (`8.2%`) |
| `6.54873e-4` ($7.333$, `0.2462`, `0.000`) | `13` (`10.2%`) | `10` (`7.8%`) | `42` (`8.2%`) | `42` (`8.2%`) | `20` (`7.8%`) |
| `6.92780e-4` ($8.333$, `0.2200`, `0.000`) | `2` (`1.6%`) | `1` (`0.8%`) | `17` (`3.3%`) | `24` (`4.7%`) | `11` (`4.3%`) |
| `1.50254e-3` ($8.083$, `0.2598`, `0.292`) | `0` (`0.0%`) | `2` (`1.6%`) | `14` (`2.7%`) | `11` (`2.1%`) | `7` (`2.7%`) |
| Other basins | `68` | `70` | `251` | `192` | `100` |

Notice the dominant `N = 24` state (`E = 3.12385e-4`, `Z_nr = 8.0`, `Q6 = 0.3310`, `f_xtal_7 = 0`) is the **exact same commensurate 6-layer ordered packing** ($\varphi_J = 0.665161 < 0.68$) identified in sibling submission `PC-6774` (`#7350`). Changing the **initial distribution** (uniform random $\to$ hard-sphere $\varphi_0 = 0.48$) nearly doubles its weight (`22.7% -> 37.9%` under RK4; `26.8% -> 40.6%` under FIRE), while changing the **minimizer** (`RK4 -> FIRE`) adds a smaller shift in the same direction (`-10.5%` on $E_w$ from random, `-2.3%` from HS). Thus monodisperse small-box `PC-1876` runs are heavily confounded by finite-box commensurate ordering.

---

## 6. Amorphous Control: 3D 50:50 Binary `1.4:1` ($N = 16$, $13,312$ Runs)

To probe genuinely **amorphous** packings as stated in `PC-001876`, we ran `N = 16` (`8` spheres of diameter `1.4`, `8` of diameter `1.0`, $L/2 \ge 1.4096 > 1.40$ at all $\varphi \le 0.70$) using species-tagged `(SS, SL, LL)` backbone `sorted_distances` fingerprints. Cluster counts are invariant across `d_tol in {1e-5, 1e-4, 1e-3}` on all six datasets, intra-cluster energy spread is `<= 1.0e-14` (`0.0` in five of six), and `14–124` distinct-packing energy collisions within `1e-7` are cleanly separated by distance fingerprints.

We use the conservative binomial union bound against uniform weighting over $K_{\mathrm{obs}}$ (and Chao1 lower bound $\hat{\Omega}_{\mathrm{Chao1}} = K_{\mathrm{obs}} + f_1^2 / (2 f_2)$, Chao 1984), Good–Turing unseen mass $f_1 / n$ (Good 1953), and collision effective state count $N_{\mathrm{eff,coll}} = \binom{n}{2} / \sum_i \binom{c_i}{2}$:

| Dataset | $\varphi$ | Jam./Rep. | $K_{\mathrm{obs}}$ | $c_{\max}$ | $C_{\mathrm{GT}}$ | $\hat{\Omega}_{\mathrm{Chao1}}$ | $N_{\mathrm{eff,coll}}$ | $N_{\mathrm{eff,coll}}/\hat{\Omega}$ | $\log_{10} p_{\max}(K_{\mathrm{obs}})$ | $\rho(c, E)$ | $E_w$ | $E_{\mathrm{eq}}$ | $\Delta E/E_{\mathrm{eq}}$ | Amorph. $\Delta E/E_{\mathrm{eq}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `bin16_fire_rand_p65` | `0.65` | `2046/2048` | `1947` | `4` | `0.0875` | `28,760` | `17,148` | `0.596` | `>0` (`-1.5` vs Chao1) | `-0.222` | `1.187e-3` | `1.222e-3` | `-2.92%` | `-2.56%` (`n=1829`) |
| `bin16_fire_rand_p68` | `0.68` | `4096/4096` | `3323` | `18` | `0.2937` | `17,955` | `4,621` | `0.257` | **`-11.2`** (`-23.2`) | `-0.403` | `3.486e-3` | `3.761e-3` | **`-7.31%`** | **`-6.30%`** (`n=3538`) |
| `bin16_fire_rand_p68[:2048]` | `0.68` | `2048/2048` | `1789` | `10` | `0.2124` | `11,354` | `4,679` | `0.412` | — | — | `3.496e-3` | `3.682e-3` | `-5.05%` | — |
| `bin16_fire_rand_p68[2048:]` | `0.68` | `2048/2048` | `1797` | `12` | `0.2017` | `13,221` | `4,648` | `0.352` | — | — | `3.476e-3` | `3.655e-3` | `-4.91%` | — |
| `bin16_fire_rand_p70` | `0.70` | `2048/2048` | `1704` | `11` | `0.2715` | `9,654` | `3,517` | `0.364` | `-4.0` (`-11.1`) | `-0.418` | `5.736e-3` | `6.040e-3` | `-5.04%` | `-4.00%` (`n=1747`) |
| `bin16_rk4_rand_p68` | `0.68` | `1024/1024` | `936` | `6` | `0.1504` | `8,077` | `4,258` | `0.527` | `-0.1` (`-4.4`) | `-0.321` | `3.472e-3` | `3.609e-3` | `-3.79%` | `-2.46%` (`n=860`) |
| `bin16_fire_hs_p68` | `0.68` | `2046/2048` | `1694` | `14` | `0.2674` | `11,135` | `2,831` | `0.254` | `-7.1` (`-17.3`) | `-0.373` | `3.178e-3` | `3.401e-3` | `-6.55%` | `-4.91%` (`n=1716`) |
| `bin16_fire_soft_p68` | `0.68` | `2048/2048` | `1733` | `14` | `0.2500` | `10,407` | `3,559` | `0.342` | `-7.2` (`-16.9`) | `-0.393` | `3.296e-3` | `3.507e-3` | `-6.02%` | `-4.04%` (`n=1705`) |

*(Here $C_{\mathrm{GT}} = 1 - f_1 / n$ is Good–Turing sample coverage, and "Amorph." restricts strictly to `f_xtal_7 == 0` AND `Q6 < 0.20`. Because $\hat{\Omega}_{\mathrm{Chao1}}$, $N_{\mathrm{eff,coll}}/\hat{\Omega}_{\mathrm{Chao1}}$, and $\Delta E/E_{\mathrm{eq}}$ vary strongly with $C_{\mathrm{GT}}$ at fixed $\varphi$, rows with different $C_{\mathrm{GT}}$ cannot be directly compared across densities or protocols.)*

Key findings in the amorphous binary `1.4:1` control:
1. **Unmistakably non-Edwards even after excluding ordered packings:** In `bin16_fire_rand_p68`, the frequency histogram is `{'1': 2893, '2': 286, '3': 77, '4': 27, '5': 19, '6': 2, '7': 7, '8': 4, '9': 1, '11': 2, '12': 1, '13': 2, '17': 1, '18': 1}`. The top 4 basins (`c = 18, 17, 13, 13`) all have `f_xtal_7 = 0.000` and `Q6 in [0.1430, 0.1556]`, and remain well-mixed (`SS/SL/LL` balanced). Even under the conservative $K_{\mathrm{obs}}$ uniform bound, `c_max = 18` gives $p \le 10^{-11.2}$ (strictly amorphous subset: $p \le 10^{-11.4}$); against $\hat{\Omega}_{\mathrm{Chao1}}$, $p \le 10^{-23.2}$.
2. **Protocol weighting systematically lowers mean energy:** Across all six `bin16` datasets, Spearman rank correlation $\rho(c, E)$ between visit count and basin energy is negative (`-0.222` to `-0.418`). In `bin16_fire_rand_p68`, singletons average `E = 3.933e-3` whereas revisited basins ($c \ge 2$) average `E = 2.599e-3` (`-33.9%`); overall $E_w$ is **`-7.31%`** below $E_{\mathrm{eq}}$ (`-6.30%` strictly amorphous).
3. **Withdrawn equal-$n$ overcompression trend (coverage-matched audit):** An earlier draft compared equal-$n$ (`n = 2048`) slices across $\varphi = 0.70 \to 0.68 \to 0.65$ (`N_eff,coll / Chao1 = 0.364 -> 0.412 -> 0.596`, `|E_w - E_eq| / E_eq = 5.04% -> 5.05% -> 2.92%`) and read it as consistent with equal weighting at unjamming (Martiniani et al. 2017). **We withdraw that trend and its interpretation.** At fixed $\varphi = 0.68$, the unbiased collision effective state count $N_{\mathrm{eff,coll}}$ stays flat across sample sizes (`4,914` at `m=560`, `4,679` on `[:2048]`, `4,648` on `[2048:]`, `4,666` mean over `1,000` random `m=2048` draws, `4,621 +/- 379` at `n=4096`, leave-one-out jackknife SE), whereas $\hat{\Omega}_{\mathrm{Chao1}}$ rises steadily (`8,017 -> 11,354 / 13,221 -> 17,955`), driving $N_{\mathrm{eff,coll}}/\hat{\Omega}_{\mathrm{Chao1}}$ sharply down (`0.631 -> 0.412 / 0.352 -> 0.257`; random `2048` mean `0.358 +/- 0.041`) and $|\Delta E|/E_{\mathrm{eq}}$ sharply up (`2.09% -> 5.05% / 4.91% -> 7.31%`). Moreover, the equal-$n$ comparison mixes very different Good–Turing coverages ($C_{\mathrm{GT}} = 0.0875$, `0.2124`/`0.2017`, and `0.2715` at $\varphi = 0.65, 0.68, 0.70$) because $N_{\mathrm{eff,coll}}$ itself grows strongly toward unjamming (`3,517 +/- 352` at `0.70`, `4,621 +/- 379` at `0.68`, `17,148 +/- 2,772` at `0.65`). When subsampled without replacement (`1,000` deterministic draws, seed `187601`) to matched Good–Turing coverage, the claimed trend disappears:

   | Matched $C_{\mathrm{GT}}$ | Dataset ($m$) | $C_{\mathrm{GT}}$ | $\hat{\Omega}_{\mathrm{Chao1}}$ | $N_{\mathrm{eff,coll}}$ | $N_{\mathrm{eff,coll}}/\hat{\Omega}_{\mathrm{Chao1}}$ | $\Delta E / E_{\mathrm{eq}}$ | Uncertainty type |
   |---|---|---:|---:|---:|---:|---:|---|
   | `~0.088` | `bin16_fire_rand_p70` (`380`) | `0.0869 +/- 0.0190` | `5,171` | `3,833` | `0.763 +/- 0.181` | `-1.45% +/- 0.38%` | subsample SD |
   | `~0.088` | `bin16_fire_rand_p68` (`560`) | `0.0880 +/- 0.0159` | `8,017` | `4,914` | `0.631 +/- 0.164` | `-2.09% +/- 0.46%` | subsample SD |
   | `~0.088` | `bin16_fire_rand_p65` (`2046`, full) | `0.0875 +/- 0.0112` | `28,760 +/- 5,756` | `17,148 +/- 2,772` | `0.596 +/- 0.131` | `-2.92% +/- 0.40%` | LOO jackknife SE |
   | `~0.271` | `bin16_fire_rand_p70` (`2048`, full) | `0.2715 +/- 0.0159` | `9,654 +/- 1,365` | `3,517 +/- 352` | `0.364 +/- 0.060` | `-5.04% +/- 0.33%` | LOO jackknife SE |
   | `~0.271` | `bin16_fire_rand_p68` (`3480`) | `0.2713 +/- 0.0047` | `16,618` | `4,624` | `0.279 +/- 0.013` | `-6.72% +/- 0.13%` | subsample SD |

   *(For `p68_m3480`, `3480/4096 = 85%` of the pool, so the subsample SD measures only subsampling noise relative to the full `p68` sample whose own LOO jackknife SEs are `+/- 0.032` on the ratio and `+/- 0.31%` on $\Delta E/E_{\mathrm{eq}}$.)* At both matched coverages, point estimates run slightly in the opposite direction of the withdrawn claim, but we likewise do **not** claim an inverse unjamming trend: at $C_{\mathrm{GT}} \le 0.29$, $\hat{\Omega}_{\mathrm{Chao1}}$ remains a severe sample-size-dependent lower bound, and energy dispersion rises sharply toward unjamming (`CV(E) = 0.262`, `0.361`, `0.621` at $\varphi = 0.70, 0.68, 0.65$), confounding relative energy shifts. Thus our `bin16` data establish strong non-Edwards weighting at fixed $\varphi$ and rapid growth of $N_{\mathrm{eff,coll}}$ as $\varphi \to 0.65$, but do **not** determine whether basin-weight inequality weakens or strengthens approaching unjamming.
4. **Ensemble-mean protocol shift vs. microscopic basin switching ($\varphi = 0.68$):**
   - `fire_rand` vs `rk4_rand`: Welch $t = +0.29$ on $E_w$ (`3.486e-3` vs `3.472e-3`), even though only **`116/1024` (`11.3%`)** of matched seeds reach the same basin.
   - `fire_rand` vs `fire_hs` (`phi_0 = 0.48`): Welch **$t = +9.75$** (`-8.8%` shift in $E_w$).
   - `fire_rand` vs `fire_soft` (`T = 0.05`): Welch **$t = +5.85$** (`-5.4%` shift in $E_w$).
   - `fire_hs` vs `fire_soft`: Welch **$t = -3.31$**.
   - On the top-5 individual `bin16` basins, the contingency test gives $G = 15.552$ ($\mathrm{df} = 15$, $p = 0.412$), reflecting limited statistical power per single basin at $c \le 18$.

---

## 7. Relationship to Verified Literature

- **Charbonneau, Kurchan, Parisi, Urbani, and Zamponi (2017)** (*Annu. Rev. Condens. Matter Phys.* **8**, 265–288; `arXiv:1605.03008`; DOI `10.1146/annurev-conmatphys-031016-025334`): poses the open question of incorporating non-Edwards protocol weights into exact $d \to \infty$ jamming theory.
- **Manacorda and Zamponi (2022)** (*J. Phys. A: Math. Theor.* **55**, 334001; `arXiv:2201.01161`; DOI `10.1088/1751-8121/ac7f06`): derives $d \to \infty$ gradient-descent DMFT equations for soft repulsive spheres; solving the full time-dependent equations to obtain jamming thresholds and algorithmic basin weights remains open.
- **Xu, Frenkel, and Liu (2011)** (*Phys. Rev. Lett.* **106**, 245502; DOI `10.1103/PhysRevLett.106.245502`) and **Asenjo, Paillusson, and Frenkel (2014)** (*Phys. Rev. Lett.* **112**, 098002; `arXiv:1312.0907`; DOI `10.1103/PhysRevLett.112.098002`): establish direct basin-volume estimation and extensive protocol-dependent granular entropy $S = -\sum_i p_i \ln p_i - \ln N!$.
- **Martiniani, Schrenk, Stevenson, Wales, and Frenkel (2016)** (*Phys. Rev. E* **93**, 012906, `arXiv:1509.03964`, DOI `10.1103/PhysRevE.93.012906`; *Phys. Rev. E* **94**, 031301, `arXiv:1603.09627`, DOI `10.1103/PhysRevE.94.031301`) and **Martiniani, Schrenk, Ramola, Chakraborty, and Frenkel (2017)** (*Nat. Phys.* **13**, 848–851; `arXiv:1610.06328`; DOI `10.1038/nphys4168`): develop sampling-based basin-volume calculation and report unequal basin weights above jamming with restored equal weighting at unjamming.
- **Folena, Charbonneau, Morse, Rojas, and Ricci-Tersenghi (2025)** (*Proc. Natl. Acad. Sci. U.S.A.* **122**, e2422096122; `arXiv:2410.05784`; DOI `10.1073/pnas.2422096122`): characterize Delaunay basin geometry and broad non-Edwards volume dispersion in the random Lorentz gas.
- **Suryadevara, Casiulis, and Martiniani (2026)** (*Proc. Natl. Acad. Sci. U.S.A.* **123**, e2604040123; `arXiv:2409.12113`; DOI `10.1073/pnas.2604040123`): show that apparent basin fractality arises from low-accuracy ODE/minimization integration — directly echoed by our `mono24` step-size convergence (`54.7% -> 73.4%` agreement with adaptive RK4).
- **Hagh, Liu, and Nagel (2026)** (`arXiv:2607.08094`): observe broad, heavy-tailed basin-volume distributions $P_N(n) \approx A_N n^{-\alpha}$ ($\alpha \approx 1$) in monodisperse soft-sphere packings; our `bin16` and `mono` count histograms exhibit qualitatively similar heavy tails.
- Methodology references: **Donev, Torquato, Stillinger, and Connelly (2004)** (*J. Appl. Phys.* **95**, 989–999; DOI `10.1063/1.1633647`), **Bitzek et al. (2006)** (*Phys. Rev. Lett.* **97**, 170201; DOI `10.1103/PhysRevLett.97.170201`), **Steinhardt, Nelson, and Ronchetti (1983)** (*Phys. Rev. B* **28**, 784–805; DOI `10.1103/PhysRevB.28.784`), **ten Wolde, Ruiz-Montero, and Frenkel (1996)** (*J. Chem. Phys.* **104**, 9932; DOI `10.1063/1.471721`), **Good (1953)** (*Biometrika* **40**, 237–264; DOI `10.1093/biomet/40.3-4.237`), and **Chao (1984)** (*Scand. J. Stat.* **11**, 265–270).

---

## 8. Explicit Limitations and Open Questions

1. **Mean-field $d \to \infty$ question remains open:** All simulations are in $d = 3$ and small periodic boxes ($N \in \{16, 20, 24, 28\}$). We do not derive the $d \to \infty$ DMFT basin-weight functional or determine whether $E_w \neq E_{\mathrm{eq}}$ persists in the thermodynamic limit $N \to \infty$ or at $\varphi \to \varphi_J^+$.
2. **Unseen-state truncation bias:** In `bin16_fire_rand_p68`, Good–Turing unseen mass is $f_1 / n = 2893 / 4096 = 0.706$. Equal-cluster averages $E_{\mathrm{eq}}$ are computed over **observed** basins $K_{\mathrm{obs}}$, not all $\Omega$ states; because small, higher-energy basins are systematically under-sampled, the true $|E_w - E_{\mathrm{Edwards}}|$ is expected to be even **larger** than the observed `-7.31%` (consistent with `n=2048` giving `-5.05%` on `[:2048]`, `-4.91%` on `[2048:]`, and `-5.00% +/- 0.26%` across `1,000` random draws vs `-7.31%` at `n=4096`). For the same reason, equal-$n$ density comparisons of `Chao1`, $N_{\mathrm{eff,coll}}/\hat{\Omega}_{\mathrm{Chao1}}$, and $\Delta E/E_{\mathrm{eq}}$ are confounded by differing Good–Turing coverage (see Section 6, item 3), and `CV(E)` rises from `0.262` ($\varphi = 0.70$) to `0.621` ($\varphi = 0.65$).
3. **Symmetry factors & homometric aliasing:** Distance-matrix fingerprints do not distinguish enantiomorphs (mirror pairs share identical energy and volume by parity) and cannot rule out theoretical non-congruent homometric packings. Moreover, in Edwards volume measure on labeled particles, symmetric crystals carry a multiplicity factor $1/|\mathrm{Aut}|$, which we do not divide out here.
4. **Adaptive RK4 tolerance & grazing-contact serialization:** Our adaptive RK4 uses `rtol_pos = 1e-6` (substantially tighter than archived fixed-dt Euler, though coarser than CVODE `1e-12` used in Suryadevara et al. 2026). Four of `17,197` jammed replicas (`bin16_fire_rand_p65` seeds `1876230001124`, `1876230001302`; `bin16_fire_rand_p68` seed `1876200000589`; `mono_esmall_n24` seed `1876002000080`) carry a single grazing contact within `2e-14` of $\sigma_{ij}$, which can flip across 15-digit JSON coordinate serialization; `verify.py` verifies `|z_py - z_cpp| <= z_border` strictly for pairs within `1e-13` of contact while enforcing exact energy/force/pressure agreement.
5. **Local ordering below `f_xtal_7`:** As demonstrated by `mono24` (`E = 3.12385e-4`, `Q6 = 0.3310`, `f_xtal_7 = 0.000`), ten Wolde's $n_b \ge 7$ threshold misses certain small-box commensurate ordered packings; hence `bin16` reports both all-jammed and `f_xtal_7 == 0, Q6 < 0.20` subsets.
