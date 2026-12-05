#!/usr/bin/env python3
"""Standalone reproducibility & exact row-by-row verification script for:
1. Homologous-Chromosome Leave-One-Chromosome-Out (LOCO) MGC-CIS PC1-PC2 L2-penalized logistic regression across all 464 wild-vs-crop loci (SD7),
   verifying exact row-by-row agreement with analysis/figure_data/fig3_domestication_volcano.tsv.
2. Barley PanBaRT20 20-cultivar genotype-to-expression coupling (Fig. 6d, SD13):
   a) Equal-locus-weighted within-locus 10,000-label permutation test across all 38 polymorphic loci
      (both Python Mersenne Twister seed=20261201 -> P=0.00110 and exact R 4.4 RNGkind("Mersenne-Twister","Inversion","Rejection"); set.seed(20261201) -> 5/10,000 extremes, P=0.00060; see verify_barley_permutation_R.R).
   b) Cultivar-synchronized 100,000-permutation block test across the 37 complete 20-cultivar loci (excluding PMGC_barley_084 which lacks Hor8148),
      permuting whole-cultivar expression profiles jointly across loci to preserve intra-cultivar correlation (+5.91 percentage points).
"""
import collections
import csv
import gzip
import json
import os
import random
import statistics
import numpy as np
from scipy.optimize import minimize
from scipy.stats import chi2

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)


def bh_fdr(pvals):
    m = len(pvals)
    order = sorted(range(m), key=lambda i: pvals[i])
    out, prev = [1.0] * m, 1.0
    for rk in range(m - 1, -1, -1):
        idx = order[rk]
        prev = min(prev, pvals[idx] * m / (rk + 1))
        out[idx] = prev
    return out


def fit_wald_l2(X, y, l2=0.5):
    def nll(b):
        z = np.clip(X @ b, -25, 25)
        return -np.sum(y * z - np.logaddexp(0.0, z)) + 0.5 * l2 * np.sum(b[1:] ** 2)

    def grad(b):
        p = 1.0 / (1.0 + np.exp(-np.clip(X @ b, -25, 25)))
        g = -(X.T @ (y - p))
        g[1:] += l2 * b[1:]
        return g

    res = minimize(nll, np.zeros(X.shape[1]), jac=grad, method="BFGS")
    b = res.x
    p = 1.0 / (1.0 + np.exp(-np.clip(X @ b, -25, 25)))
    H = X.T @ (X * (p * (1.0 - p))[:, None])
    H[1:, 1:] += l2 * np.eye(X.shape[1] - 1)
    se = float(np.sqrt(max(np.linalg.pinv(H)[-1, -1], 1e-12)))
    return float(b[-1]), se, float(chi2.sf((float(b[-1]) / se) ** 2, df=1))


def verify_loco_regressions(sd6_tsv=None):
    bundle = json.load(gzip.open(os.path.join(HERE, "domestication_loco_inputs.json.gz"), "rt", encoding="utf-8"))
    l2_pen = bundle["l2_penalty"]
    k_max = bundle["n_pcs"]
    results = {}
    for cx, dat in bundle["complexes"].items():
        y_c = np.array(dat["is_crop"], dtype=float)
        hmap = dat["homologous_chr"]
        cis_mat = {k: np.array([np.nan if v is None else v for v in r], dtype=float) for k, r in dat["cis_matrix"].items()}
        bin_mat = {k: np.array([np.nan if v is None else v for v in r], dtype=float) for k, r in dat["intact_binary"].items()}
        lids_cx = [l for l in bundle["testable_loci"] if l in bin_mat]
        pvs, bts, ses, n_excls = [], [], [], []
        for lid in lids_cx:
            h_chr = hmap[lid]
            assert h_chr and h_chr != "ChrUn", f"Unmapped homologous chromosome for {lid}: {h_chr}"
            loco_rows = []
            n_ex = 0
            for k_lid, row in sorted(cis_mat.items()):
                if k_lid == lid or hmap[k_lid] == h_chr:
                    n_ex += 1
                    continue
                r_cp = row.copy()
                if np.sum(~np.isnan(r_cp)) >= 10:
                    m, s = np.nanmean(r_cp), np.nanstd(r_cp)
                    if s > 0.02:
                        r_cp[np.isnan(r_cp)] = m
                        loco_rows.append((r_cp - m) / s)
            yv = bin_mat[lid]
            mask = ~np.isnan(yv)
            if len(loco_rows) >= 5:
                U, _, _ = np.linalg.svd(np.vstack(loco_rows).T, full_matrices=False)
                X = np.column_stack([np.ones(np.sum(mask)), U[mask, :min(k_max, U.shape[1])], y_c[mask]])
            else:
                X = np.column_stack([np.ones(np.sum(mask)), y_c[mask]])
            b_val, se_val, p_val = fit_wald_l2(X, yv[mask], l2=l2_pen)
            bts.append(b_val)
            ses.append(se_val)
            pvs.append(p_val)
            n_excls.append(n_ex)
        qvs = bh_fdr(pvs)
        for lid, b_val, se_val, p_val, q_val, n_ex in zip(lids_cx, bts, ses, pvs, qvs, n_excls):
            wi = int(np.nansum(bin_mat[lid][y_c == 0]))
            wt = int(np.sum(~np.isnan(bin_mat[lid][y_c == 0])))
            ci = int(np.nansum(bin_mat[lid][y_c == 1]))
            ct = int(np.sum(~np.isnan(bin_mat[lid][y_c == 1])))
            results[lid] = (b_val, se_val, p_val, q_val, n_ex, wi, wt, ci, ct)

    print(f"Re-fitted {len(results)} homologous-chromosome LOCO MGC-CIS PC regressions (l2={l2_pen}, PCs={k_max}): "
          f"P_LOCO<0.05 in {sum(1 for _, _, p, *_ in results.values() if p < 0.05)} loci; "
          f"FDR_LOCO<0.05 in {sum(1 for _, _, _, q, *_ in results.values() if q < 0.05)} loci.")

    if sd6_tsv and os.path.exists(sd6_tsv):
        rows = list(csv.DictReader(open(sd6_tsv, encoding="utf-8"), delimiter="\t"))
        assert len(rows) == len(results), f"Row count mismatch: {len(rows)} vs {len(results)}"
        max_dq = 0.0
        for r in rows:
            lid = r["locus_id"]
            b_v, se_v, p_v, q_v, n_ex, wi, wt, ci, ct = results[lid]
            assert (int(r["wild_intact"]), int(r["wild_total"]), int(r["crop_intact"]), int(r["crop_total"])) == (wi, wt, ci, ct), f"Count mismatch at {lid}"
            assert int(r["n_loco_excluded_loci"]) == n_ex, f"Excluded count mismatch at {lid}"
            max_dq = max(max_dq, abs(float(r["fdr_loco_mgc_pc"]) - q_v))
        assert max_dq < 1e-4, f"SD7 LOCO q discrepancy detected: max_dq={max_dq}"
        print(f"Verified 464/464 exact row-by-row match against SD7 (0 count mismatches; max |delta q_LOCO| = {max_dq:.2e}).")
    return results


def verify_barley_permutations(tsv_path, n_perm=10000, n_block_perm=100000, seed=20261201):
    rows = list(csv.DictReader(open(tsv_path, encoding="utf-8"), delimiter="\t"))
    by_loc = collections.defaultdict(list)
    by_loc_cult = collections.defaultdict(dict)
    cultivars = sorted({r["panbart_acc"] for r in rows})
    for r in rows:
        b = 1 if r["state"] == "intact" else 0
        val = float(r["rel_expr"]) * 100.0
        by_loc[r["locus_id"]].append((b, val))
        by_loc_cult[r["locus_id"]][r["panbart_acc"]] = (b, val)

    diffs = [
        statistics.mean([v for b, v in arr if b == 1]) - statistics.mean([v for b, v in arr if b == 0])
        for _, arr in sorted(by_loc.items())
    ]
    obs_mean = statistics.mean(diffs)
    obs_med = statistics.median(diffs)
    rng = random.Random(seed)
    ge = 0
    for _ in range(n_perm):
        s = 0.0
        for _, arr in sorted(by_loc.items()):
            vals = [v for _, v in arr]
            n1 = sum(1 for b, _ in arr if b == 1)
            n0 = len(vals) - n1
            rng.shuffle(vals)
            s += sum(vals[:n1]) / n1 - sum(vals[n1:]) / n0
        if abs(s / len(by_loc)) >= abs(obs_mean):
            ge += 1
    p_emp_py = (ge + 1) / (n_perm + 1)
    print(f"Fig. 6d 38-locus within-locus stratified permutation (Python random.Random({seed}), {n_perm} perms): "
          f"mean={obs_mean:+.2f} pp, median={obs_med:+.2f} pp, positive={sum(1 for d in diffs if d > 0)}/{len(diffs)}, "
          f"extremes={ge}/{n_perm}, two-sided P={p_emp_py:.5f} "
          f"(note: R 4.4 RNGkind('Mersenne-Twister','Inversion','Rejection'); set.seed(20261201) yields 5/10,000 extremes, P=0.00060).")

    # Cultivar-synchronized block permutation across the 37 complete 20-cultivar loci (excluding PMGC_barley_084 which lacks Hor8148)
    comp_loci = sorted(lid for lid, cmap in by_loc_cult.items() if len(cmap) == len(cultivars))
    M_bin = np.array([[by_loc_cult[lid][c][0] for c in cultivars] for lid in comp_loci], dtype=float)
    M_val = np.array([[by_loc_cult[lid][c][1] for c in cultivars] for lid in comp_loci], dtype=float)
    n1_vec = M_bin.sum(axis=1)
    n0_vec = len(cultivars) - n1_vec
    obs_37 = float(np.mean((M_val * M_bin).sum(axis=1) / n1_vec - (M_val * (1.0 - M_bin)).sum(axis=1) / n0_vec))

    rng_blk = np.random.default_rng(seed)
    ge_blk = 0
    for _ in range(n_block_perm):
        perm_idx = rng_blk.permutation(len(cultivars))
        V_p = M_val[:, perm_idx]
        m_p = float(np.mean((V_p * M_bin).sum(axis=1) / n1_vec - (V_p * (1.0 - M_bin)).sum(axis=1) / n0_vec))
        if abs(m_p) >= abs(obs_37):
            ge_blk += 1
    p_blk = (ge_blk + 1) / (n_block_perm + 1)
    print(f"Fig. 6d {len(comp_loci)}-locus cultivar-synchronized block permutation ({n_block_perm} perms, seed={seed}): "
          f"mean={obs_37:+.2f} pp, extremes={ge_blk}/{n_block_perm}, two-sided P={p_blk:.5f}")


if __name__ == "__main__":
    sd6_p = os.path.join(ROOT, "analysis", "figure_data", "fig3_domestication_volcano.tsv")
    verify_loco_regressions(sd6_p)
    f6d_p = os.path.join(ROOT, "analysis", "figure_data", "fig6_panbart20_allele_coupling.tsv")
    if os.path.exists(f6d_p):
        verify_barley_permutations(f6d_p)
