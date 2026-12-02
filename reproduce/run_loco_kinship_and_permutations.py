#!/usr/bin/env python3
"""Standalone reproducibility script for:
1. Leave-One-Chromosome-Out (LOCO) PC1-PC2 L2-penalized logistic regression across all 464 wild-vs-crop loci (SD6)
2. Equal-locus-weighted within-locus 10,000-label permutation test for Barley PanBaRT20 coupling (Fig. 6d, SD12)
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
    return float(b[-1]), float(chi2.sf((float(b[-1]) / se) ** 2, df=1))


def verify_loco_regressions():
    bundle = json.load(gzip.open(os.path.join(HERE, "domestication_loco_inputs.json.gz"), "rt", encoding="utf-8"))
    l2_pen = bundle["l2_penalty"]
    k_max = bundle["n_pcs"]
    results = {}
    for cx, dat in bundle["complexes"].items():
        y_c = np.array(dat["is_crop"], dtype=float)
        meta = dat["locus_chrom"]
        cis_mat = {k: np.array([np.nan if v is None else v for v in r], dtype=float) for k, r in dat["cis_matrix"].items()}
        bin_mat = {k: np.array([np.nan if v is None else v for v in r], dtype=float) for k, r in dat["intact_binary"].items()}
        lids_cx = [l for l in bundle["testable_loci"] if l in bin_mat]
        pvs, bts = [], []
        for lid in lids_cx:
            ch = meta.get(lid, "")
            loco_rows = []
            for k_lid, row in cis_mat.items():
                if k_lid == lid or (ch and meta.get(k_lid, "") == ch):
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
            b_val, p_val = fit_wald_l2(X, yv[mask], l2=l2_pen)
            bts.append(b_val)
            pvs.append(p_val)
        qvs = bh_fdr(pvs)
        for lid, b_val, p_val, q_val in zip(lids_cx, bts, pvs, qvs):
            results[lid] = (b_val, p_val, q_val)
    print(f"Re-fitted {len(results)} LOCO regressions (l2={l2_pen}, PCs={k_max}): "
          f"P_LOCO<0.05 in {sum(1 for _, p, _ in results.values() if p < 0.05)} loci.")
    return results


def verify_barley_stratified_perm(tsv_path, n_perm=10000, seed=20261201):
    rows = list(csv.DictReader(open(tsv_path, encoding="utf-8"), delimiter="\t"))
    by_loc = collections.defaultdict(list)
    for r in rows:
        by_loc[r["locus_id"]].append((1 if r["state"] == "intact" else 0, float(r["rel_expr"]) * 100.0))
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
    p_emp = (ge + 1) / (n_perm + 1)
    print(f"Fig. 6d 38-locus stratified permutation: mean={obs_mean:+.2f}%, median={obs_med:+.2f}%, "
          f"positive={sum(1 for d in diffs if d > 0)}/{len(diffs)}, two-sided P={p_emp:.5f}")


if __name__ == "__main__":
    verify_loco_regressions()
    f6d_p = os.path.join(ROOT, "analysis", "figure_data", "fig6_panbart20_allele_coupling.tsv")
    if os.path.exists(f6d_p):
        verify_barley_stratified_perm(f6d_p)
