#!/usr/bin/env python3
"""Standalone matrix, denominator, and catalog invariant verifier.
Checks across all 12 species complexes in matrices/:
  1. Every non-NA CIS value multiplied by canonical n_members is within 2e-3 of an integer,
     and CIS == 1.0 iff state == 'intact'.
  2. Exact equality between matrices/<cx>_loci.tsv n_members, loci_meta.tsv n_members,
     and loci_locus_summary.tsv n_members (0 mismatches).
  3. Exact concordance (<=0.001 rounding) between per-assembly state/CIS matrices deduplicated
     with the s6_matrix.py Mash rule (dup_rep if QC else sorted[0]) and loci_locus_summary.tsv.
  4. Exact accounting of 960 matrix rows vs 958 cataloged loci via matrix_locus_manifest.tsv.
"""
import collections
import csv
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
MAT = os.path.join(ROOT, "matrices")
CXS = ["rice", "barley", "sorghum", "tomato", "citrullus", "cucumber", "melon", "arabidopsis", "b_rapa", "b_oleracea", "soybean", "vitis"]


def main():
    tot_rows, tot_cat, tot_nonint, tot_cells = 0, 0, 0, 0
    cat_pairs, cat_res, cat_unr, cat_mem = 0, 0, 0, 0
    for cx in CXS:
        mat = list(csv.reader(open(os.path.join(MAT, f"{cx}_loci_matrix.tsv"), encoding="utf-8"), delimiter="\t"))
        cmat = list(csv.reader(open(os.path.join(MAT, f"{cx}_loci_cis_matrix.tsv"), encoding="utf-8"), delimiter="\t"))
        asms = mat[0][2:]
        grp = {r["id"]: r for r in csv.DictReader(open(os.path.join(MAT, f"{cx}_groups.tsv"), encoding="utf-8"), delimiter="\t")}
        by_rep = collections.defaultdict(list)
        idx_map = {a: i for i, a in enumerate(asms)}
        for a in asms:
            by_rep[grp[a]["dup_rep"] if a in grp else a].append(a)
        dedup = [(idx_map[g if g in ms else sorted(ms)[0]], g if g in ms else sorted(ms)[0]) for g, ms in sorted(by_rep.items())]
        loci_m = {r["locus_id"]: len([m for m in r["members"].split(",") if m]) for r in csv.DictReader(open(os.path.join(MAT, f"{cx}_loci.tsv"), encoding="utf-8"), delimiter="\t")}
        meta_m = {r["locus_id"]: int(r["n_members"]) for r in csv.DictReader(open(os.path.join(MAT, f"{cx}_loci_meta.tsv"), encoding="utf-8"), delimiter="\t")}
        summ_m = {r["locus"]: r for r in csv.DictReader(open(os.path.join(MAT, f"{cx}_loci_locus_summary.tsv"), encoding="utf-8"), delimiter="\t")}

        for srow, crow in zip(mat[1:], cmat[1:]):
            lid = srow[0]
            tot_rows += 1
            nm = loci_m[lid]
            in_cat = lid in summ_m
            if in_cat:
                cat_pairs += len(srow) - 2
                cat_mem += nm * (len(srow) - 2)
            for j in range(2, len(srow)):
                sv, cv = srow[j], crow[j]
                if sv not in ("NA", "unresolved"):
                    tot_cells += 1
                    if in_cat:
                        cat_res += 1
                    cf = float(cv)
                    if abs(cf * nm - round(cf * nm)) > 2e-3:
                        tot_nonint += 1
                    assert (sv == "intact") == (abs(cf - 1.0) < 1e-4)
                elif in_cat:
                    cat_unr += 1
            if in_cat:
                tot_cat += 1
                assert int(summ_m[lid]["n_members"]) == nm
                if lid in meta_m:
                    assert meta_m[lid] == nm
                st_d = [srow[2 + i] for i, _ in dedup if srow[2 + i] not in ("NA", "unresolved")]
                cs_d = [float(crow[2 + i]) for i, _ in dedup if crow[2 + i] not in ("NA", "")]
                assert abs(sum(s == "intact" for s in st_d) / len(st_d) - float(summ_m[lid]["frac_intact"])) <= 0.0011
                assert abs(sum(cs_d) / len(cs_d) - float(summ_m[lid]["mean_cis"])) <= 0.0011

    man = list(csv.DictReader(open(os.path.join(MAT, "matrix_locus_manifest.tsv"), encoding="utf-8"), delimiter="\t"))
    assert len(man) == tot_rows == 960 and tot_cat == 958 and tot_nonint == 0
    assert (cat_pairs, cat_res, cat_unr, cat_mem) == (140735, 139376, 1359, 618866)
    excl = [r["locus_id"] for r in man if r["in_final_958_catalog"] == "0"]
    print(
        f"ALL INVARIANTS PASSED: 12 complexes, {tot_rows} matrix rows, {tot_cat} cataloged loci (excluded 0-dedup-resolved: {excl}), "
        f"{cat_res:,}/{cat_pairs:,} resolved cataloged locus-assembly pairs ({cat_unr:,} unresolved; {cat_mem:,} pre-dedup QC member calls; "
        f"{tot_cells:,} resolved across 960 raw rows), {tot_nonint} CIS*n_members mismatches."
    )


if __name__ == "__main__":
    main()
