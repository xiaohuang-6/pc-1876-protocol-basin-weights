#!/usr/bin/env python3
"""Pure-stdlib independent verifier and tamper-resistance suite for PC-1876.

Validates:
  1. SHA-256 and byte-length integrity of all 35 gzipped archives in data/manifest.json.
  2. Forensic audit of all 4 archived PC-1876 shards (512 replicas):
     grad_rms convergence counts, unjammed ghost-contact contamination, sign flip
     of (E_weighted - E_equal), shard-2 Euler timeout (seed 1876002000102), and
     all-particle sorted_distances rattler splitting (E = 0.0017806498406).
  3. Exact independent recomputation from raw (coords, L) across all 18,816 repaired
     replicas (28 datasets): finiteness, L/2 > max(sigma_ij), converged == 1,
     grad_rms <= 1e-13, energy_over_Nd, grad_rms, max_force, virial_pressure,
     contacts, rattlers_lower_bound, n_nr, contacts_nr, z_nr, delta_nc, and
     first-order collective-jamming metadata checks.
  4. Independent pure-Python Steinhardt Q6/Q4 recomputation on 112 sampled packings
     (4 per dataset) and exact R^T R rank via Gaussian elimination on 20 backbones.
  5. Exact rattler-free backbone distance clustering, basin-weight statistics,
     matched-seed agreement (including mono24 Euler step-size convergence), and
     cross-protocol contingency G-statistic verified against summary.json.
  6. Ten fail-closed in-memory tamper tests (every one must be rejected).
"""

import copy
import gzip
import hashlib
import json
import math
import pathlib
import random
import statistics as st
import sys
from collections import Counter, defaultdict

ROOT = pathlib.Path(__file__).resolve().parent
DATA = ROOT / "data"
D = 3
PI = math.pi
RC_XTAL = 1.40


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def load_manifest() -> dict:
    return json.loads((DATA / "manifest.json").read_text(encoding="utf-8"))


def check_manifest(manifest: dict, overrides=None) -> None:
    if manifest.get("problem") != "PC-1876":
        raise ValueError("manifest problem mismatch")
    listed = {e["file"] for e in manifest["files"]}
    on_disk = {p.name for p in DATA.iterdir() if p.name.endswith(".gz")}
    if listed != on_disk:
        raise ValueError(f"manifest/disk mismatch: {listed ^ on_disk}")
    tot_gz = 0
    tot_raw = 0
    for e in manifest["files"]:
        nm = e["file"]
        gz_b = overrides[nm] if (overrides and nm in overrides) else (DATA / nm).read_bytes()
        if len(gz_b) != e["gz_bytes"]:
            raise ValueError(f"{nm}: gz_bytes mismatch")
        if sha256_bytes(gz_b) != e["gz_sha256"]:
            raise ValueError(f"{nm}: gz_sha256 mismatch")
        raw_b = gzip.decompress(gz_b)
        if len(raw_b) != e["raw_bytes"]:
            raise ValueError(f"{nm}: raw_bytes mismatch")
        if sha256_bytes(raw_b) != e["raw_sha256"]:
            raise ValueError(f"{nm}: raw_sha256 mismatch")
        tot_gz += len(gz_b)
        tot_raw += len(raw_b)
    if tot_gz != manifest["total_gz_bytes"] or tot_raw != manifest["total_raw_bytes"]:
        raise ValueError("manifest total bytes mismatch")


def load_gz_json(name: str) -> dict:
    return json.loads(gzip.decompress((DATA / name).read_bytes()).decode("utf-8"))


def check_finite(obj, ctx: str) -> None:
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise ValueError(f"{ctx}: non-finite {obj}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            check_finite(v, f"{ctx}[{i}]")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            check_finite(v, f"{ctx}.{k}")


def min_img_vec(u, v, L):
    rx = u[0] - v[0]
    ry = u[1] - v[1]
    rz = u[2] - v[2]
    rx -= L * round(rx / L)
    ry -= L * round(ry / L)
    rz -= L * round(rz / L)
    return rx, ry, rz, math.sqrt(rx * rx + ry * ry + rz * rz)


def recompute_from_coords(rep: dict, check_tol: bool = True):
    N = rep["N"]
    L = rep["L"]
    is_bin = rep["binary"] == 1
    coords = rep["coords"]
    a = [1.4 if (is_bin and i < N // 2) else 1.0 for i in range(N)]
    max_sig = max(a)
    if L * 0.5 <= max_sig:
        raise ValueError(f"seed {rep['seed']}: L/2={L*0.5:.6f} <= max_sig={max_sig}")

    fx = [0.0] * N
    fy = [0.0] * N
    fz = [0.0] * N
    adj = [[] for _ in range(N)]
    deg = [0] * N
    e_sum = 0.0
    p_sum = 0.0
    z_all = 0
    z_border = 0
    bonds = []

    for i in range(N):
        ui = coords[i]
        ai = a[i]
        for j in range(i):
            rx, ry, rz, l = min_img_vec(ui, coords[j], L)
            s = 0.5 * (ai + a[j])
            if abs(l - s) < 1e-13:
                z_border += 1
            if l < s:
                h = D * (1.0 - l / s)
                e_sum += 0.5 * h * h
                w = D * h / (max(l, 1e-15) * s)
                wx, wy, wz = w * rx, w * ry, w * rz
                fx[i] += wx
                fy[i] += wy
                fz[i] += wz
                fx[j] -= wx
                fy[j] -= wy
                fz[j] -= wz
                p_sum += w * l * l
                z_all += 1
                adj[i].append(j)
                adj[j].append(i)
                deg[i] += 1
                deg[j] += 1
                bonds.append((i, j, rx, ry, rz, l))

    e_nd = e_sum / (N * D)
    p_vir = p_sum / (D * L * L * L)
    g2 = 0.0
    mf2 = 0.0
    for i in range(N):
        fi2 = fx[i] * fx[i] + fy[i] * fy[i] + fz[i] * fz[i]
        g2 += fi2
        if fi2 > mf2:
            mf2 = fi2
    grad = math.sqrt(g2 / N)
    maxf = math.sqrt(mf2)

    dead = [False] * N
    q = [i for i in range(N) if deg[i] <= D]
    for i in q:
        dead[i] = True
    rat = 0
    head = 0
    while head < len(q):
        i = q[head]
        head += 1
        rat += 1
        for j in adj[i]:
            if not dead[j]:
                deg[j] -= 1
                if deg[j] <= D:
                    dead[j] = True
                    q.append(j)
    alive = [i for i in range(N) if not dead[i]]
    n_nr = len(alive)
    c_nr = 0
    nr_bonds = []
    for i, j, rx, ry, rz, l in bonds:
        if not dead[i] and not dead[j]:
            c_nr += 1
            nr_bonds.append((i, j, rx, ry, rz, l))
    z_nr = (2.0 * c_nr / n_nr) if n_nr > 0 else 0.0
    delta_nc = (c_nr - (D * (n_nr - 1) + 1)) if n_nr > 0 else 0

    if check_tol:
        sd = rep["seed"]
        if rep["converged"] != 1 or rep["grad_rms"] > 1.0001e-13:
            raise ValueError(f"seed {sd}: unconverged grad_rms={rep['grad_rms']}")
        if abs(e_nd - rep["energy_over_Nd"]) > max(1e-11, 1e-7 * max(e_nd, 1e-12)):
            raise ValueError(f"seed {sd}: energy mismatch {e_nd} vs {rep['energy_over_Nd']}")
        if abs(grad - rep["grad_rms"]) > max(1e-11, 1e-5 * max(grad, 1e-12)):
            raise ValueError(f"seed {sd}: grad mismatch {grad} vs {rep['grad_rms']}")
        if abs(maxf - rep["max_force"]) > max(1e-11, 1e-5 * max(maxf, 1e-12)):
            raise ValueError(f"seed {sd}: maxf mismatch {maxf} vs {rep['max_force']}")
        if abs(p_vir - rep["virial_pressure"]) > max(1e-10, 1e-7 * max(p_vir, 1e-12)):
            raise ValueError(f"seed {sd}: p_vir mismatch {p_vir} vs {rep['virial_pressure']}")
        if abs(z_all - rep["contacts"]) > z_border:
            raise ValueError(f"seed {sd}: non-boundary contact mismatch z_py={z_all} z_cpp={rep['contacts']} z_border={z_border}")
        if z_all == rep["contacts"]:
            if rat != rep["rattlers_lower_bound"] or n_nr != rep["n_nr"] or c_nr != rep["contacts_nr"]:
                raise ValueError(f"seed {sd}: graph mismatch")
            if abs(z_nr - rep["z_nr"]) > 1e-9 or delta_nc != rep["delta_nc"]:
                raise ValueError(f"seed {sd}: z_nr/delta_nc mismatch")
        elif rep["energy_over_Nd"] >= 1e-12:
            if abs(z_all - rep["contacts"]) != 1:
                raise ValueError(f"seed {sd}: unexpected jammed contact delta {z_all - rep['contacts']}")
            if abs(n_nr - rep["n_nr"]) > 1 or abs(c_nr - rep["contacts_nr"]) > 4:
                raise ValueError(f"seed {sd}: unexpected jammed backbone shift")
        if rep["energy_over_Nd"] >= 1e-12:
            if rep["collectively_jammed"] != 1:
                raise ValueError(f"seed {sd}: positive-E state not collectively jammed")
            if rep["nullity_R"] != D or rep["n_sss"] < 1:
                raise ValueError(f"seed {sd}: rigidity nullity/sss failure")
            if rep["rtr_eig6"][D] <= 1e-8 or rep["hess_eig6"][D] <= 0.0:
                raise ValueError(f"seed {sd}: non-positive rigidity eigenvalue")
            if rep["min_force_nr"] <= 100.0 * max(rep["max_resid_nr"], 1e-16):
                raise ValueError(f"seed {sd}: self-stress positivity failure")

    # Build rattler-free species-tagged sorted distance fingerprint
    dists = ([], [], [])
    for ii, i in enumerate(alive):
        ui = coords[i]
        ti = 1 if a[i] > 1.2 else 0
        for j in alive[:ii]:
            _, _, _, l = min_img_vec(ui, coords[j], L)
            t = ti + (1 if a[j] > 1.2 else 0)
            dists[t].append(l)
    for dl in dists:
        dl.sort()
    fp = (n_nr, tuple(dists[0]), tuple(dists[1]), tuple(dists[2]))
    return fp, alive, nr_bonds


def eval_ylm(L_ord, rx, ry, rz, length):
    zc = max(-1.0, min(1.0, rz / length))
    s = math.sqrt(max(0.0, 1.0 - zc * zc))
    ph = math.atan2(ry, rx)
    re = [0.0] * (L_ord + 1)
    im = [0.0] * (L_ord + 1)
    pmm = 1.0
    for m in range(L_ord + 1):
        if m > 0:
            pmm *= (2.0 * m - 1.0) * s
        if m == L_ord:
            pl = pmm
        else:
            p0 = pmm
            p1 = zc * (2.0 * m + 1.0) * pmm
            if m + 1 == L_ord:
                pl = p1
            else:
                for ll in range(m + 2, L_ord + 1):
                    pn = ((2.0 * ll - 1.0) * zc * p1 - (ll + m - 1.0) * p0) / (ll - m)
                    p0, p1 = p1, pn
                pl = p1
        nm = math.sqrt((2.0 * L_ord + 1.0) / (4.0 * PI) * math.factorial(L_ord - m) / math.factorial(L_ord + m))
        w = nm * pl
        re[m] = w * (1.0 if m == 0 else math.cos(m * ph))
        im[m] = 0.0 if m == 0 else w * math.sin(m * ph)
    return re, im


def check_q6_q4(rep: dict) -> None:
    N = rep["N"]
    L = rep["L"]
    is_bin = rep["binary"] == 1
    coords = rep["coords"]
    a = [1.4 if (is_bin and i < N // 2) else 1.0 for i in range(N)]
    g6r = [0.0] * 7
    g6i = [0.0] * 7
    g4r = [0.0] * 5
    g4i = [0.0] * 5
    M = 0
    for i in range(N):
        for j in range(i):
            rx, ry, rz, l = min_img_vec(coords[i], coords[j], L)
            rc = RC_XTAL * 0.5 * (a[i] + a[j])
            if 1e-15 < l < rc:
                r6, i6 = eval_ylm(6, rx, ry, rz, l)
                r4, i4 = eval_ylm(4, rx, ry, rz, l)
                for m in range(7):
                    g6r[m] += r6[m]
                    g6i[m] += i6[m]
                for m in range(5):
                    g4r[m] += r4[m]
                    g4i[m] += i4[m]
                M += 1
    if M == 0:
        q6 = q4 = 0.0
    else:
        s6 = (g6r[0] / M) ** 2 + sum(2.0 * ((g6r[m] / M) ** 2 + (g6i[m] / M) ** 2) for m in range(1, 7))
        q6 = math.sqrt(4.0 * PI / 13.0 * s6)
        s4 = (g4r[0] / M) ** 2 + sum(2.0 * ((g4r[m] / M) ** 2 + (g4i[m] / M) ** 2) for m in range(1, 5))
        q4 = math.sqrt(4.0 * PI / 9.0 * s4)
    if abs(q6 - rep["q6"]) > 1e-8 or abs(q4 - rep["q4"]) > 1e-8:
        raise ValueError(f"seed {rep['seed']}: Q6/Q4 mismatch ({q6:.8f} vs {rep['q6']:.8f}, {q4:.8f} vs {rep['q4']:.8f})")


def rank_r_gauss(alive, nr_bonds, tol=1e-8) -> int:
    # Compute rank of rigidity matrix R (rows = contacts, cols = 3 * len(alive))
    mp = {orig: idx for idx, orig in enumerate(alive)}
    ncols = 3 * len(alive)
    rows = []
    for i, j, rx, ry, rz, l in nr_bonds:
        row = [0.0] * ncols
        u, w = mp[i], mp[j]
        nx, ny, nz = rx / l, ry / l, rz / l
        row[3 * u], row[3 * u + 1], row[3 * u + 2] = nx, ny, nz
        row[3 * w], row[3 * w + 1], row[3 * w + 2] = -nx, -ny, -nz
        rows.append(row)
    nrows = len(rows)
    r = 0
    for c in range(ncols):
        if r >= nrows:
            break
        piv = max(range(r, nrows), key=lambda k: abs(rows[k][c]))
        if abs(rows[piv][c]) <= tol:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = 1.0 / rows[r][c]
        prow = rows[r]
        for k in range(r + 1, nrows):
            fac = rows[k][c] * inv
            if fac != 0.0:
                rk = rows[k]
                for cc in range(c, ncols):
                    rk[cc] -= fac * prow[cc]
        r += 1
    return r


def fp_dist(f1, f2):
    if f1[0] != f2[0]:
        return 1e9
    md = 0.0
    for t in (1, 2, 3):
        if len(f1[t]) != len(f2[t]):
            return 1e9
        for x, y in zip(f1[t], f2[t]):
            d = abs(x - y)
            if d > md:
                md = d
    return md


def orig_fp_dist(r1, r2):
    return max(abs(x - y) for x, y in zip(r1["sorted_distances"], r2["sorted_distances"]))


def cluster_by_fp(reps, fps, e_tol=1e-6, d_tol=1e-4, dist_fn=fp_dist):
    order = sorted(range(len(reps)), key=lambda i: reps[i]["energy_over_Nd"])
    parent = list(range(len(reps)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for a in range(len(order)):
        i = order[a]
        ei = reps[i]["energy_over_Nd"]
        for b in range(a + 1, len(order)):
            j = order[b]
            if reps[j]["energy_over_Nd"] - ei > e_tol:
                break
            if dist_fn(fps[i], fps[j]) < d_tol:
                pi, pj = find(i), find(j)
                if pi != pj:
                    parent[pi] = pj
    groups = defaultdict(list)
    for i in range(len(reps)):
        groups[find(i)].append(i)
    return sorted(groups.values(), key=len, reverse=True)


def check_summary_clusters(name, reps, fps, exp_stats, check_am=False):
    jrs = [r for r in reps if r["collectively_jammed"] == 1]
    jfps = [fps[i] for i, r in enumerate(reps) if r["collectively_jammed"] == 1]
    gs = cluster_by_fp(jrs, jfps)
    K = len(gs)
    c_max = max(len(g) for g in gs)
    w_E = st.mean(r["energy_over_Nd"] for r in jrs)
    eq_E = st.mean(st.mean(jrs[i]["energy_over_Nd"] for i in g) for g in gs)
    fc = Counter(len(g) for g in gs)
    chao1 = K + fc[1] * fc[1] / (2.0 * fc[2]) if fc[2] > 0 else None
    pairs = sum(c * (c - 1) // 2 for c in (len(g) for g in gs))
    neff_c = (len(jrs) * (len(jrs) - 1) / 2.0 / pairs) if pairs > 0 else None

    if K != exp_stats["K_obs"] or c_max != exp_stats["c_max"]:
        raise ValueError(f"{name}: K/c_max mismatch ({K},{c_max}) vs ({exp_stats['K_obs']},{exp_stats['c_max']})")
    if abs(w_E - exp_stats["w_mean_E"]) > 1e-12 or abs(eq_E - exp_stats["eq_mean_E"]) > 1e-12:
        raise ValueError(f"{name}: w_E/eq_E mismatch")
    if chao1 is not None and abs(chao1 - exp_stats["chao1_lb"]) > 1e-6:
        raise ValueError(f"{name}: chao1 mismatch")
    if neff_c is not None and abs(neff_c - exp_stats["neff_collision"]) > 1e-6:
        raise ValueError(f"{name}: neff_collision mismatch")
    return jrs, jfps, gs


def check_step_conv(m_eo, m_es, m_rk, exp_sc):
    c1 = sum(1 for s in m_eo if abs(m_eo[s][0] - m_es[s][0]) < 1e-6 and fp_dist(m_eo[s][1], m_es[s][1]) < 1e-4)
    c2 = sum(1 for s in m_es if abs(m_es[s][0] - m_rk[s][0]) < 1e-6 and fp_dist(m_es[s][1], m_rk[s][1]) < 1e-4)
    c3 = sum(1 for s in m_eo if abs(m_eo[s][0] - m_rk[s][0]) < 1e-6 and fp_dist(m_eo[s][1], m_rk[s][1]) < 1e-4)
    if (c1, c2, c3) != (exp_sc["euler_orig_vs_euler_small"], exp_sc["euler_small_vs_rk4"], exp_sc["euler_orig_vs_rk4"]):
        raise ValueError(f"mono24 step convergence mismatch: {(c1, c2, c3)} vs {exp_sc}")


def prep_clustered_jammed(reps, fps):
    jrs = [r for r in reps if r["collectively_jammed"] == 1]
    jfps = [fps[i] for i, r in enumerate(reps) if r["collectively_jammed"] == 1]
    gs = cluster_by_fp(jrs, jfps)
    cid = [0] * len(jrs)
    for gi, g in enumerate(gs):
        for idx in g:
            cid[idx] = gi
    energies = [r["energy_over_Nd"] for r in jrs]
    return cid, energies


def slice_coverage_stats(indices, cid, energies):
    n = len(indices)
    cnt = Counter(cid[i] for i in indices)
    K = len(cnt)
    fc = Counter(cnt.values())
    f1, f2 = fc[1], fc[2]
    c_gt = 1.0 - f1 / n
    chao1 = K + f1 * f1 / (2.0 * f2) if f2 > 0 else None
    pairs = sum(c * (c - 1) // 2 for c in cnt.values())
    neff_c = (n * (n - 1) / 2.0 / pairs) if pairs > 0 else None
    ratio = (neff_c / chao1) if (neff_c is not None and chao1 is not None) else None
    cl_sum = {}
    cl_cnt = {}
    w_sum = 0.0
    for i in indices:
        c = cid[i]
        e = energies[i]
        w_sum += e
        cl_sum[c] = cl_sum.get(c, 0.0) + e
        cl_cnt[c] = cl_cnt.get(c, 0) + 1
    w_E = w_sum / n
    eq_E = sum(cl_sum[c] / cl_cnt[c] for c in cl_sum) / K
    rel_E_pct = 100.0 * (w_E - eq_E) / eq_E
    return {
        "n": n, "K_obs": K, "f1": f1, "f2": f2, "c_max": max(cnt.values()),
        "C_GT": c_gt, "chao1_lb": chao1, "neff_collision": neff_c,
        "neff_over_chao1": ratio, "w_mean_E": w_E, "eq_mean_E": eq_E,
        "rel_diff_E_pct": rel_E_pct,
    }


def loo_jackknife_se(cid, energies):
    n = len(cid)
    cnt = Counter(cid)
    K = len(cnt)
    fc = Counter(cnt.values())
    f1, f2 = fc[1], fc[2]
    pairs = sum(c * (c - 1) // 2 for c in cnt.values())
    w_sum = sum(energies)
    cl_e = {}
    for i in range(n):
        cl_e[cid[i]] = cl_e.get(cid[i], 0.0) + energies[i]
    for c in cl_e:
        cl_e[c] /= cnt[c]
    eq_sum = sum(cl_e.values())
    denom_loo = (n - 1) * (n - 2) / 2.0
    l_cgt, l_chao, l_neff, l_rat, l_rel = [], [], [], [], []
    for i in range(n):
        c = cid[i]
        k = cnt[c]
        Ki = K - (1 if k == 1 else 0)
        f1i = f1 + (-1 if k == 1 else (1 if k == 2 else 0))
        f2i = f2 + (-1 if k == 2 else (1 if k == 3 else 0))
        pi = pairs - (k - 1)
        ch_i = Ki + f1i * f1i / (2.0 * f2i)
        ne_i = denom_loo / pi
        we_i = (w_sum - energies[i]) / (n - 1)
        eq_i = (eq_sum - (cl_e[c] if k == 1 else 0.0)) / Ki
        l_cgt.append(1.0 - f1i / (n - 1))
        l_chao.append(ch_i)
        l_neff.append(ne_i)
        l_rat.append(ne_i / ch_i)
        l_rel.append(100.0 * (we_i - eq_i) / eq_i)
    def jse(arr):
        m = sum(arr) / n
        return math.sqrt((n - 1) / n * sum((x - m) ** 2 for x in arr))
    return {
        "C_GT_se": jse(l_cgt),
        "chao1_se": jse(l_chao),
        "neff_collision_se": jse(l_neff),
        "neff_over_chao1_se": jse(l_rat),
        "rel_diff_E_pct_se": jse(l_rel),
    }


def subsample_coverage_summary(cid, energies, m, n_draws, rng):
    n = len(cid)
    c_gts, ratios, rel_es, chao1s, neffs = [], [], [], [], []
    for _ in range(n_draws):
        idx = rng.sample(range(n), m)
        st_m = slice_coverage_stats(idx, cid, energies)
        c_gts.append(st_m["C_GT"])
        rel_es.append(st_m["rel_diff_E_pct"])
        if st_m["neff_over_chao1"] is not None:
            ratios.append(st_m["neff_over_chao1"])
            chao1s.append(st_m["chao1_lb"])
            neffs.append(st_m["neff_collision"])
    return {
        "m": m,
        "n_draws": n_draws,
        "valid_ratio_draws": len(ratios),
        "C_GT_mean": st.mean(c_gts),
        "C_GT_sd": st.stdev(c_gts),
        "chao1_mean": st.mean(chao1s),
        "neff_collision_mean": st.mean(neffs),
        "neff_over_chao1_mean": st.mean(ratios),
        "neff_over_chao1_sd": st.stdev(ratios),
        "rel_diff_E_pct_mean": st.mean(rel_es),
        "rel_diff_E_pct_sd": st.stdev(rel_es),
    }


def compute_density_coverage_audit(cached_reps, cached_fps, rng_seed=187601, n_draws=1000):
    c65, e65 = prep_clustered_jammed(cached_reps["bin16_fire_rand_p65"], cached_fps["bin16_fire_rand_p65"])
    c68, e68 = prep_clustered_jammed(cached_reps["bin16_fire_rand_p68"], cached_fps["bin16_fire_rand_p68"])
    c70, e70 = prep_clustered_jammed(cached_reps["bin16_fire_rand_p70"], cached_fps["bin16_fire_rand_p70"])
    rng = random.Random(rng_seed)
    return {
        "status": "withdrawn_equal_n_overcompression_trend",
        "rng_seed": rng_seed,
        "n_draws": n_draws,
        "full_with_loo_jackknife_se": {
            "bin16_fire_rand_p65": {
                **slice_coverage_stats(list(range(len(c65))), c65, e65),
                **loo_jackknife_se(c65, e65),
                "cv_E": st.stdev(e65) / st.mean(e65),
            },
            "bin16_fire_rand_p68": {
                **slice_coverage_stats(list(range(len(c68))), c68, e68),
                **loo_jackknife_se(c68, e68),
                "cv_E": st.stdev(e68) / st.mean(e68),
            },
            "bin16_fire_rand_p70": {
                **slice_coverage_stats(list(range(len(c70))), c70, e70),
                **loo_jackknife_se(c70, e70),
                "cv_E": st.stdev(e70) / st.mean(e70),
            },
        },
        "p68_split_halves": {
            "first_2048": slice_coverage_stats(list(range(2048)), c68, e68),
            "second_2048": slice_coverage_stats(list(range(2048, len(c68))), c68, e68),
            "random_2048": subsample_coverage_summary(c68, e68, 2048, n_draws, rng),
        },
        "coverage_matched_to_p65": {
            "target_C_GT": slice_coverage_stats(list(range(len(c65))), c65, e65)["C_GT"],
            "bin16_fire_rand_p68_m560": subsample_coverage_summary(c68, e68, 560, n_draws, rng),
            "bin16_fire_rand_p70_m380": subsample_coverage_summary(c70, e70, 380, n_draws, rng),
        },
        "coverage_matched_to_p70": {
            "target_C_GT": slice_coverage_stats(list(range(len(c70))), c70, e70)["C_GT"],
            "bin16_fire_rand_p68_m3480": subsample_coverage_summary(c68, e68, 3480, n_draws, rng),
        },
    }


def check_nested_close(got, exp, ctx="", tol=1e-9):
    if isinstance(exp, dict):
        if not isinstance(got, dict) or set(got.keys()) != set(exp.keys()):
            raise ValueError(f"coverage audit keys mismatch at {ctx}")
        for k in exp:
            check_nested_close(got[k], exp[k], f"{ctx}.{k}", tol=tol)
    elif isinstance(exp, float):
        scale = max(1.0, abs(exp))
        if abs(got - exp) > tol * scale:
            raise ValueError(f"coverage audit mismatch at {ctx}: {got} vs {exp}")
    else:
        if got != exp:
            raise ValueError(f"coverage audit mismatch at {ctx}: {got} vs {exp}")


def verify_all(summary: dict):
    manifest = load_manifest()
    check_manifest(manifest)

    # 1. Verify archived PC-1876 shards
    orig_n = {}
    for sh in range(4):
        d = load_gz_json(f"orig_results_{sh}.json.gz")
        check_finite(d, f"orig_{sh}")
        reps = d["replicas"]
        N = reps[0]["N"]
        orig_n[N] = reps
        if len(reps) != 128:
            raise ValueError(f"orig_{sh}: expected 128 replicas")
        n_conv = sum(1 for r in reps if r["grad_rms"] < 1e-10)
        n_unj = sum(1 for r in reps if r["energy_over_Nd"] < 1e-10)
        exp_a = summary["archived_audit"][f"N{N}"]
        if n_conv != exp_a["n_conv_1e10"] or n_unj != exp_a["n_unjammed_e_lt_1e10"]:
            raise ValueError(f"orig_{sh}: audit count mismatch")
        gs_all = cluster_by_fp(reps, reps, e_tol=1e-4, d_tol=1e-4, dist_fn=orig_fp_dist)
        jrs = [r for r in reps if r["energy_over_Nd"] >= 1e-10]
        gs_jam = cluster_by_fp(jrs, jrs, e_tol=1e-6, d_tol=1e-4, dist_fn=orig_fp_dist)
        w_all = st.mean(r["energy_over_Nd"] for r in reps)
        eq_all = st.mean(st.mean(reps[i]["energy_over_Nd"] for i in g) for g in gs_all)
        w_jam = st.mean(r["energy_over_Nd"] for r in jrs)
        eq_jam = st.mean(st.mean(jrs[i]["energy_over_Nd"] for i in g) for g in gs_jam)
        if abs((w_all - eq_all) - exp_a["naive_all_clusters"]["diff_E"]) > 1e-12:
            raise ValueError(f"orig_{sh}: naive diff mismatch")
        if abs((w_jam - eq_jam) - exp_a["jammed_all_particle_dist"]["diff_E"]) > 1e-12:
            raise ValueError(f"orig_{sh}: jam diff mismatch")
        # Check sign flip at N=16,20
        if N in (16, 20) and not (w_all - eq_all > 0 and w_jam - eq_jam < 0):
            raise ValueError(f"orig_{sh}: expected sign flip")

    # Exact shard-2 timeout seed & rattler split check
    s_bad = 1876002000102
    o_bad = [r for r in orig_n[24] if r["seed"] == s_bad][0]
    if abs(o_bad["grad_rms"] - summary["archived_audit"]["sh2_seed_1876002000102_repair"]["orig"]["grad_rms"]) > 1e-12:
        raise ValueError("seed 1876002000102 grad mismatch")
    rat_o = [r for r in orig_n[24] if abs(r["energy_over_Nd"] - 0.0017806498406) < 1e-8]
    rat_ogs = cluster_by_fp(rat_o, rat_o, e_tol=1e-6, d_tol=1e-4, dist_fn=orig_fp_dist)
    if len(rat_ogs) != 3:
        raise ValueError(f"expected 3 all-particle rattler clusters, got {len(rat_ogs)}")

    # 2. Verify all 28 repaired datasets from raw (coords, L)
    repaired_names = [e["file"][:-8] for e in manifest["files"] if e["file"].startswith(("mono_", "bin16_"))]
    if len(repaired_names) != 28:
        raise ValueError(f"expected 28 repaired files, got {len(repaired_names)}")

    total_rep = 0
    total_jam = 0
    q6_checked = 0
    rank_checked = 0
    rank_targets = {
        "mono_euler_n16", "mono_euler_n20", "mono_euler_n24", "mono_euler_n28",
        "mono_rk4_n24", "mono_fire_n24", "mono_hs_n24",
        "bin16_fire_rand_p68", "bin16_fire_rand_p65", "bin16_fire_rand_p70",
    }
    cached_reps = {}
    cached_fps = {}

    for nm in repaired_names:
        d = load_gz_json(f"{nm}.json.gz")
        check_finite(d, nm)
        reps = d["replicas"]
        if len(reps) != d["target"]:
            raise ValueError(f"{nm}: replica count != target")
        fps = []
        r_done = 0
        for idx, r in enumerate(reps):
            fp, alive, nr_bonds = recompute_from_coords(r, check_tol=True)
            fps.append(fp)
            total_rep += 1
            if r["collectively_jammed"] == 1:
                total_jam += 1
            if idx < 4:
                check_q6_q4(r)
                q6_checked += 1
            if nm in rank_targets and r_done < 2 and r["collectively_jammed"] == 1:
                rk = rank_r_gauss(alive, nr_bonds, tol=1e-8)
                if rk != r["rank_R"] or rk != 3 * r["n_nr"] - 3:
                    raise ValueError(f"{nm} seed {r['seed']}: Gauss rank(R)={rk} vs {r['rank_R']}")
                r_done += 1
                rank_checked += 1
        if nm in {
            "mono_euler_n24", "mono_esmall_n24", "mono_rk4_n24", "mono_fire_n24",
            "mono_fire_deep_n24", "mono_hs_n24", "mono_rk4_hs_n24",
            "bin16_fire_rand_p68", "bin16_rk4_rand_p68", "bin16_fire_hs_p68",
            "bin16_fire_soft_p68", "bin16_fire_rand_p65", "bin16_fire_rand_p70",
        }:
            cached_reps[nm] = reps
            cached_fps[nm] = fps

    if total_rep != 18816:
        raise ValueError(f"expected 18816 repaired replicas, got {total_rep}")

    # 3. Verify clustering & summary.json stats
    for nm in ["mono_euler_n24", "mono_esmall_n24", "mono_rk4_n24", "mono_fire_n24", "mono_hs_n24", "mono_rk4_hs_n24"]:
        check_summary_clusters(nm, cached_reps[nm], cached_fps[nm], summary["monodisperse"][nm]["jammed_stats"])
    for nm in ["bin16_fire_rand_p68", "bin16_rk4_rand_p68", "bin16_fire_hs_p68", "bin16_fire_soft_p68", "bin16_fire_rand_p65", "bin16_fire_rand_p70"]:
        check_summary_clusters(nm, cached_reps[nm], cached_fps[nm], summary["binary_1p4"][nm]["jammed_stats"])

    # Rattler split collapsed to 1 backbone cluster
    rat_e = [cached_reps["mono_euler_n24"][i] for i in range(128) if abs(cached_reps["mono_euler_n24"][i]["energy_over_Nd"] - 0.0017806498406) < 1e-8]
    rat_ef = [cached_fps["mono_euler_n24"][i] for i in range(128) if abs(cached_reps["mono_euler_n24"][i]["energy_over_Nd"] - 0.0017806498406) < 1e-8]
    rat_egs = cluster_by_fp(rat_e, rat_ef)
    if len(rat_egs) != 1 or len(rat_egs[0]) != 4:
        raise ValueError("rattler backbone collapse failed")

    # Matched-seed step-size convergence on mono24
    m_eo = {cached_reps["mono_euler_n24"][i]["seed"]: (cached_reps["mono_euler_n24"][i]["energy_over_Nd"], cached_fps["mono_euler_n24"][i]) for i in range(128)}
    m_es = {cached_reps["mono_esmall_n24"][i]["seed"]: (cached_reps["mono_esmall_n24"][i]["energy_over_Nd"], cached_fps["mono_esmall_n24"][i]) for i in range(128)}
    m_rk = {cached_reps["mono_rk4_n24"][i]["seed"]: (cached_reps["mono_rk4_n24"][i]["energy_over_Nd"], cached_fps["mono_rk4_n24"][i]) for i in range(128)}
    check_step_conv(m_eo, m_es, m_rk, summary["matched_seed_comparisons"]["mono24_step_convergence"])

    # Matched-seed bin16 FIRE vs RK4
    mf = {cached_reps["bin16_fire_rand_p68"][i]["seed"]: (cached_reps["bin16_fire_rand_p68"][i]["energy_over_Nd"], cached_fps["bin16_fire_rand_p68"][i]) for i in range(len(cached_reps["bin16_fire_rand_p68"]))}
    mr = {cached_reps["bin16_rk4_rand_p68"][i]["seed"]: (cached_reps["bin16_rk4_rand_p68"][i]["energy_over_Nd"], cached_fps["bin16_rk4_rand_p68"][i]) for i in range(len(cached_reps["bin16_rk4_rand_p68"]))}
    same_b = sum(1 for s in set(mf) & set(mr) if abs(mf[s][0] - mr[s][0]) < 1e-6 and fp_dist(mf[s][1], mr[s][1]) < 1e-4)
    if same_b != summary["matched_seed_comparisons"]["bin16_fire_vs_rk4_p68"]["same_jam_basin"]:
        raise ValueError(f"bin16 FIRE vs RK4 mismatch: {same_b}")

    # Cross-protocol contingency G-stat on mono24
    mono24_sets = [
        ("euler_128", cached_reps["mono_euler_n24"], cached_fps["mono_euler_n24"]),
        ("rk4_128", cached_reps["mono_rk4_n24"], cached_fps["mono_rk4_n24"]),
        ("fire_512", cached_reps["mono_fire_n24"] + cached_reps["mono_fire_deep_n24"], cached_fps["mono_fire_n24"] + cached_fps["mono_fire_deep_n24"]),
        ("fire_hs_512", cached_reps["mono_hs_n24"], cached_fps["mono_hs_n24"]),
        ("rk4_hs_256", cached_reps["mono_rk4_hs_n24"], cached_fps["mono_rk4_hs_n24"]),
    ]
    all_r, all_f, labels = [], [], []
    for lbl, rs, fs in mono24_sets:
        all_r.extend(rs)
        all_f.extend(fs)
        labels.extend([lbl] * len(rs))
    gs_c = cluster_by_fp(all_r, all_f)
    lbl_names = [x[0] for x in mono24_sets]
    totals = {lbl: sum(1 for x in labels if x == lbl) for lbl in lbl_names}
    used = {lbl: 0 for lbl in lbl_names}
    rows = []
    for g in gs_c[:5]:
        cnts = {lbl: sum(1 for i in g if labels[i] == lbl) for lbl in lbl_names}
        for lbl in lbl_names:
            used[lbl] += cnts[lbl]
        rows.append(cnts)
    rows.append({lbl: totals[lbl] - used[lbl] for lbl in lbl_names})
    grand = sum(totals.values())
    g_stat = 0.0
    for row in rows:
        rs_sum = sum(row.values())
        for lbl in lbl_names:
            o = row[lbl]
            e = rs_sum * totals[lbl] / grand
            if o > 0 and e > 0:
                g_stat += 2.0 * o * math.log(o / e)
    exp_g = summary["protocol_tests"]["mono24_top5_contingency"]["G_stat"]
    if abs(g_stat - exp_g) > 1e-8:
        raise ValueError(f"mono24 contingency G mismatch: {g_stat} vs {exp_g}")

    # Coverage-matching & split-half audit for bin16 density series
    exp_cov = summary["protocol_tests"]["bin16_density_coverage_audit"]
    got_cov = compute_density_coverage_audit(cached_reps, cached_fps, exp_cov["rng_seed"], exp_cov["n_draws"])
    check_nested_close(got_cov, exp_cov, "bin16_density_coverage_audit", tol=1e-9)

    return manifest, total_rep, total_jam, q6_checked, rank_checked, cached_reps, cached_fps, (m_eo, m_es, m_rk), got_cov


def run_tamper_tests(manifest, summary, cached_reps, cached_fps, step_maps, got_cov):
    def expect_fail(name, fn):
        try:
            fn()
        except Exception:
            return f"PASS ({name})"
        raise RuntimeError(f"TAMPER TEST FAILED TO REJECT: {name}")

    results = []
    # 1. Corrupt compressed byte in solve_fixed.cpp.gz
    raw_sf = bytearray((DATA / "solve_fixed.cpp.gz").read_bytes())
    raw_sf[-1] ^= 0xFF
    results.append(expect_fail("gz_byte_flip", lambda: check_manifest(manifest, {"solve_fixed.cpp.gz": bytes(raw_sf)})))

    # 2. Tamper raw_sha256 in manifest
    m_bad = copy.deepcopy(manifest)
    m_bad["files"][0]["raw_sha256"] = "0" * 64
    results.append(expect_fail("manifest_raw_sha256", lambda: check_manifest(m_bad)))

    # 3. Perturb particle coordinate -> recomputed energy mismatch
    rep_bad_c = copy.deepcopy(cached_reps["bin16_fire_rand_p68"][0])
    rep_bad_c["coords"][0][0] += 1e-3
    results.append(expect_fail("coord_energy_mismatch", lambda: recompute_from_coords(rep_bad_c, True)))

    # 4. Perturb grad_rms above convergence threshold
    rep_bad_g = copy.deepcopy(cached_reps["mono_euler_n24"][0])
    rep_bad_g["grad_rms"] = 5e-10
    results.append(expect_fail("grad_unconverged", lambda: recompute_from_coords(rep_bad_g, True)))

    # 5. Perturb hess_eig6[3] negative
    rep_bad_h = copy.deepcopy(cached_reps["bin16_fire_rand_p68"][0])
    rep_bad_h["hess_eig6"][3] = -1e-6
    results.append(expect_fail("hessian_unstable", lambda: recompute_from_coords(rep_bad_h, True)))

    # 6. Perturb nullity_R == 4
    rep_bad_n = copy.deepcopy(cached_reps["mono_fire_n24"][0])
    rep_bad_n["nullity_R"] = 4
    results.append(expect_fail("rigidity_nullity_4", lambda: recompute_from_coords(rep_bad_n, True)))

    # 7. Perturb Q6
    rep_bad_q = copy.deepcopy(cached_reps["mono_hs_n24"][0])
    rep_bad_q["q6"] += 1e-4
    results.append(expect_fail("q6_mismatch", lambda: check_q6_q4(rep_bad_q)))

    # 8. Perturb summary.json K_obs
    s_bad_k = copy.deepcopy(summary["binary_1p4"]["bin16_fire_rand_p68"]["jammed_stats"])
    s_bad_k["K_obs"] += 1
    results.append(expect_fail("summary_K_obs_mismatch", lambda: check_summary_clusters(
        "bin16_fire_rand_p68", cached_reps["bin16_fire_rand_p68"], cached_fps["bin16_fire_rand_p68"], s_bad_k)))

    # 9. Perturb mono24 step convergence count
    sc_bad = copy.deepcopy(summary["matched_seed_comparisons"]["mono24_step_convergence"])
    sc_bad["euler_orig_vs_rk4"] += 1
    results.append(expect_fail("step_conv_mismatch", lambda: check_step_conv(step_maps[0], step_maps[1], step_maps[2], sc_bad)))

    # 10. Perturb coverage-matched ratio mean in bin16 density audit
    cov_bad = copy.deepcopy(summary["protocol_tests"]["bin16_density_coverage_audit"])
    cov_bad["coverage_matched_to_p65"]["bin16_fire_rand_p68_m560"]["neff_over_chao1_mean"] += 0.05
    results.append(expect_fail("density_coverage_mismatch", lambda: check_nested_close(got_cov, cov_bad, "bin16_density_coverage_audit")))

    return results


def main():
    summary = json.loads((ROOT / "summary.json").read_text(encoding="utf-8"))
    manifest, tot_rep, tot_jam, q6_chk, rk_chk, cached_reps, cached_fps, step_maps, got_cov = verify_all(summary)
    tampers = run_tamper_tests(manifest, summary, cached_reps, cached_fps, step_maps, got_cov)

    a = summary["archived_audit"]
    sc = summary["matched_seed_comparisons"]["mono24_step_convergence"]
    m24c = summary["protocol_tests"]["mono24_top5_contingency"]
    b68 = summary["binary_1p4"]["bin16_fire_rand_p68"]["jammed_stats"]
    b68a = summary["binary_1p4"]["bin16_fire_rand_p68"]["amorphous_f7_0_q6_lt_0p20"]
    b65 = summary["binary_1p4"]["bin16_fire_rand_p65"]["jammed_stats"]
    b70 = summary["binary_1p4"]["bin16_fire_rand_p70"]["jammed_stats"]
    bhs = summary["binary_1p4"]["bin16_fire_hs_p68"]["jammed_stats"]
    bso = summary["binary_1p4"]["bin16_fire_soft_p68"]["jammed_stats"]
    brk = summary["binary_1p4"]["bin16_rk4_rand_p68"]["jammed_stats"]

    print("PC-1876 Independent Pure-Stdlib Verification")
    print(f"manifest: {manifest['file_count']} files, {manifest['total_gz_bytes']} gz bytes, {manifest['total_raw_bytes']} raw bytes")
    print(f"archived_512: conv=[128,128,127,128] unjammed=[56,98,0,0] timeout_seed=1876002000102 grad_rms={a['sh2_seed_1876002000102_repair']['orig']['grad_rms']:.6e}")
    print(f"rattler_split_mono24: E=0.0017806498406 all_particle_clusters=3 -> backbone_clusters=1 (size 4)")
    print(f"repaired_all: replicas={tot_rep} converged={tot_rep} collectively_jammed={tot_jam} unjammed={tot_rep - tot_jam} pos_e_nonjam=0")
    print(f"exact_checks: coords_recomputed={tot_rep} Q6_Q4_checked={q6_chk} Gauss_rankR_checked={rk_chk}")
    print(f"mono24_step_conv: euler_orig_vs_rk4={sc['euler_orig_vs_rk4']}/128 euler_orig_vs_esmall={sc['euler_orig_vs_euler_small']}/128 esmall_vs_rk4={sc['euler_small_vs_rk4']}/128")
    print(f"mono24_contingency: G={m24c['G_stat']:.6f} df={m24c['df']} top1_counts={m24c['rows'][0]['counts']}")
    print(f"bin16_fire_rand_p65: n={b65['n']} K={b65['K_obs']} Chao1={b65['chao1_lb']:.2f} Neff_c={b65['neff_collision']:.2f} rel_diff_E={b65['rel_diff_E_pct']:+.2f}%")
    print(f"bin16_fire_rand_p68: n={b68['n']} K={b68['K_obs']} c_max={b68['c_max']} Chao1={b68['chao1_lb']:.2f} Neff_c={b68['neff_collision']:.2f} rel_diff_E={b68['rel_diff_E_pct']:+.2f}% log10_pmax_K={b68['log10_pmax_union_Kobs']:.2f}")
    print(f"bin16_fire_rand_p68_amorphous: n={b68a['n']} K={b68a['K_obs']} c_max={b68a['c_max']} rel_diff_E={b68a['rel_diff_E_pct']:+.2f}%")
    print(f"bin16_fire_rand_p70: n={b70['n']} K={b70['K_obs']} Chao1={b70['chao1_lb']:.2f} Neff_c={b70['neff_collision']:.2f} rel_diff_E={b70['rel_diff_E_pct']:+.2f}%")
    h1 = got_cov["p68_split_halves"]["first_2048"]
    h2 = got_cov["p68_split_halves"]["second_2048"]
    hr = got_cov["p68_split_halves"]["random_2048"]
    cf = got_cov["full_with_loo_jackknife_se"]
    cm65_68 = got_cov["coverage_matched_to_p65"]["bin16_fire_rand_p68_m560"]
    cm65_70 = got_cov["coverage_matched_to_p65"]["bin16_fire_rand_p70_m380"]
    cm70_68 = got_cov["coverage_matched_to_p70"]["bin16_fire_rand_p68_m3480"]
    print(f"bin16_p68_halves: first={h1['neff_over_chao1']:.4f}(C={h1['C_GT']:.4f}) second={h2['neff_over_chao1']:.4f}(C={h2['C_GT']:.4f}) rand={hr['neff_over_chao1_mean']:.4f}+/-{hr['neff_over_chao1_sd']:.4f}(C={hr['C_GT_mean']:.4f})")
    print(f"bin16_cov_matched_p65: C={cf['bin16_fire_rand_p65']['C_GT']:.4f} p65={cf['bin16_fire_rand_p65']['neff_over_chao1']:.3f}+/-{cf['bin16_fire_rand_p65']['neff_over_chao1_se']:.3f}({cf['bin16_fire_rand_p65']['rel_diff_E_pct']:+.2f}%) p68_m560={cm65_68['neff_over_chao1_mean']:.3f}+/-{cm65_68['neff_over_chao1_sd']:.3f}({cm65_68['rel_diff_E_pct_mean']:+.2f}%) p70_m380={cm65_70['neff_over_chao1_mean']:.3f}+/-{cm65_70['neff_over_chao1_sd']:.3f}({cm65_70['rel_diff_E_pct_mean']:+.2f}%)")
    print(f"bin16_cov_matched_p70: C={cf['bin16_fire_rand_p70']['C_GT']:.4f} p70={cf['bin16_fire_rand_p70']['neff_over_chao1']:.3f}+/-{cf['bin16_fire_rand_p70']['neff_over_chao1_se']:.3f}({cf['bin16_fire_rand_p70']['rel_diff_E_pct']:+.2f}%) p68_m3480={cm70_68['neff_over_chao1_mean']:.3f}+/-{cm70_68['neff_over_chao1_sd']:.3f}({cm70_68['rel_diff_E_pct_mean']:+.2f}%)")
    print(f"bin16_protocols_p68: wE_fire_rand={b68['w_mean_E']:.6e} wE_rk4={brk['w_mean_E']:.6e} wE_hs={bhs['w_mean_E']:.6e} wE_soft={bso['w_mean_E']:.6e}")
    print(f"bin16_fire_vs_rk4_matched: {summary['matched_seed_comparisons']['bin16_fire_vs_rk4_p68']['same_jam_basin']}/1024")
    print(f"tamper_tests: {len(tampers)}/{len(tampers)} rejected")
    for t in tampers:
        print(f"  {t}")
    print("VERDICT: PASS")


if __name__ == "__main__":
    main()
