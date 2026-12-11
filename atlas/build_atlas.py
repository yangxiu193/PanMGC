#!/usr/bin/env python3
"""Build PanMGC-Atlas: a zero-backend, GitHub-Pages-ready interactive web portal
for exploring pangenome metabolic gene clusters across angiosperm species complexes.

Reads all available <cx>_loci_locus_summary.tsv, <cx>_loci_meta.tsv, <cx>_loci.tsv,
and multi-omics annotations from analysis/results/, and writes:
  - atlas/panmgc_atlas_data.js
  - atlas/index.html
"""
import collections
import csv
import json
import math
import os
from fractions import Fraction
from math import comb

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
RES = os.environ.get("PANMGC_RESULTS_DIR", os.path.join(ROOT, "analysis", "results"))
if not os.path.exists(RES) and os.path.exists(ROOT):
    for _cand in os.listdir(os.path.join(ROOT, "analysis")) if os.path.exists(os.path.join(ROOT, "analysis")) else []:
        if _cand.startswith("results"):
            RES = os.path.join(ROOT, "analysis", _cand)
            break
OUT = os.path.abspath(os.path.dirname(__file__))
os.makedirs(OUT, exist_ok=True)

COMPLEX_META = {
    "rice": {
        "label": "Rice (Oryza)",
        "family": "Poaceae",
        "wild": {"Oryza rufipogon", "Oryza nivara"},
        "crop": {"Oryza sativa"},
    },
    "barley": {
        "label": "Barley (Hordeum)",
        "family": "Poaceae",
        "wild": {"Hordeum vulgare subsp. spontaneum", "wild"},
        "crop": {"Hordeum vulgare", "Hordeum vulgare subsp. vulgare", "landrace", "cultivar"},
    },
    "tomato": {
        "label": "Tomato (Solanum)",
        "family": "Solanaceae",
        "wild": {
            "Solanum pimpinellifolium", "Solanum pennellii", "Solanum habrochaites",
            "Solanum chilense", "Solanum peruvianum", "Solanum arcanum",
            "Solanum chmielewskii", "Solanum neorickii", "Solanum galapagense",
            "Solanum cheesmaniae", "Solanum lycopersicoides", "Solanum corneliomulleri",
        },
        "crop": {"Solanum lycopersicum", "Solanum lycopersicum complex (TGG)"},
    },
    "citrullus": {
        "label": "Watermelon (Citrullus)",
        "family": "Cucurbitaceae",
        "wild": {
            "Citrullus mucosospermus", "Citrullus amarus", "Citrullus colocynthis",
            "Citrullus ecirrhosus", "Citrullus naudinianus", "Citrullus rehmii",
        },
        "crop": {"Citrullus lanatus"},
    },
    "arabidopsis": {
        "label": "Arabidopsis (Natural Control)",
        "family": "Brassicaceae",
        "wild": {"Arabidopsis thaliana"},
        "crop": set(),
    },
    "cucumber": {
        "label": "Cucumber (Cucumis)",
        "family": "Cucurbitaceae",
        "wild": {"Cucumis sativus var. hardwickii", "Cucumis hystrix"},
        "crop": {"Cucumis sativus"},
    },
    "melon": {
        "label": "Melon (Cucumis melo)",
        "family": "Cucurbitaceae",
        "wild": {"Cucumis melo subsp. agrestis"},
        "crop": {"Cucumis melo", "Cucumis melo subsp. melo"},
    },
    "b_rapa": {
        "label": "Brassica rapa",
        "family": "Brassicaceae",
        "wild": {"Brassica rapa subsp. sylvestris"},
        "crop": {"Brassica rapa"},
    },
    "b_oleracea": {
        "label": "Brassica oleracea",
        "family": "Brassicaceae",
        "wild": {"Brassica cretica", "Brassica incana", "Brassica villosa"},
        "crop": {"Brassica oleracea"},
    },
    "soybean": {
        "label": "Soybean (Glycine)",
        "family": "Fabaceae",
        "wild": {"Glycine soja"},
        "crop": {"Glycine max"},
    },
    "sorghum": {
        "label": "Sorghum",
        "family": "Poaceae",
        "wild": {"Sorghum propinquum", "Sorghum bicolor subsp. verticilliflorum", "Sorghum bicolor subsp. drummondii"},
        "crop": {"Sorghum bicolor"},
    },
    "vitis": {
        "label": "Grapevine (Vitis)",
        "family": "Vitaceae",
        "wild": {"Vitis amurensis", "Vitis riparia", "Vitis cinerea", "Vitis rotundifolia"},
        "crop": {"Vitis vinifera"},
    },
}


def fisher_two_sided(a, b, c, d):
    n = a + b + c + d
    if n == 0:
        return 1.0
    r1, c1 = a + b, a + c
    denom = comb(n, c1)
    num_obs = comb(r1, a) * comb(n - r1, c1 - a)
    lo, hi = max(0, c1 - (n - r1)), min(r1, c1)
    num_tot = 0
    for x in range(lo, hi + 1):
        nx = comb(r1, x) * comb(n - r1, c1 - x)
        if nx <= num_obs:
            num_tot += nx
    return min(1.0, float(Fraction(num_tot, denom)))


def bh_fdr(pvals):
    m = len(pvals)
    if m == 0:
        return []
    order = sorted(range(m), key=lambda i: pvals[i])
    out = [1.0] * m
    prev = 1.0
    for rank in range(m - 1, -1, -1):
        idx = order[rank]
        q = min(prev, pvals[idx] * m / (rank + 1))
        out[idx] = q
        prev = q
    return out


def parse_counts(cell):
    parts = [int(x) for x in cell.split("/")]
    return parts if len(parts) == 4 else [0, 0, 0, 0]


def build():
    mgwas_map = {}
    mgwas_file = os.path.join(RES, "mgwas_colocalization_hits.tsv")
    if os.path.exists(mgwas_file):
        for r in csv.DictReader(open(mgwas_file, encoding="utf-8"), delimiter="\t"):
            mgwas_map[r["locus_id"]] = r.get("metabolites", "")

    dom_canon = {}
    dom_file = os.path.join(ROOT, "analysis", "figure_data", "fig3_domestication_volcano.tsv")
    if os.path.exists(dom_file):
        for r in csv.DictReader(open(dom_file, encoding="utf-8"), delimiter="\t"):
            dom_canon[r["locus_id"]] = r

    complex_cards = []
    all_loci = []
    total_qc_genomes = 0
    total_dedup_genomes = 0

    for cx, info in COMPLEX_META.items():
        sum_p = os.path.join(RES, f"{cx}_loci_locus_summary.tsv")
        meta_p = os.path.join(RES, f"{cx}_loci_meta.tsv")
        mat_p = os.path.join(RES, f"{cx}_loci_matrix.tsv")
        loci_p = os.path.join(RES, f"{cx}_loci.tsv")
        if not (os.path.exists(sum_p) and os.path.exists(meta_p) and os.path.exists(mat_p)):
            continue

        with open(mat_p, encoding="utf-8") as f:
            hdr = f.readline().rstrip("\n").split("\t")
            n_qc = max(0, len(hdr) - 2)
        total_qc_genomes += n_qc

        meta = {r["locus_id"]: r for r in csv.DictReader(open(meta_p, encoding="utf-8"), delimiter="\t")}
        loci_defs = {}
        if os.path.exists(loci_p):
            loci_defs = {r["locus_id"]: r for r in csv.DictReader(open(loci_p, encoding="utf-8"), delimiter="\t")}

        rows = list(csv.DictReader(open(sum_p, encoding="utf-8"), delimiter="\t"))
        if not rows:
            continue
        sp_cols = [c for c in rows[0].keys() if c.endswith(":intact/lof/partial/absent")]
        n_dedup = max((int(r["n_assemblies"]) for r in rows), default=0)
        total_dedup_genomes += n_dedup

        raw_p = []
        tested_indices = []
        parsed_rows = []
        for idx_r, r in enumerate(rows):
            lid = r["locus"]
            m = meta.get(lid, {})
            ld = loci_defs.get(lid, {})
            w_cnt = [0, 0, 0, 0]
            c_cnt = [0, 0, 0, 0]
            sp_breakdown = []
            for sc in sp_cols:
                sp_name = sc.split(":")[0]
                cnts = parse_counts(r[sc])
                if sum(cnts) > 0:
                    sp_breakdown.append({"group": sp_name, "counts": cnts})
                if sp_name in info["wild"]:
                    w_cnt = [a + b for a, b in zip(w_cnt, cnts)]
                elif sp_name in info["crop"]:
                    c_cnt = [a + b for a, b in zip(c_cnt, cnts)]
            w_tot, c_tot = sum(w_cnt), sum(c_cnt)
            if w_tot >= 4 and c_tot >= 4:
                pval = fisher_two_sided(w_cnt[0], w_tot - w_cnt[0], c_cnt[0], c_tot - c_cnt[0])
                w_fi = w_cnt[0] / w_tot
                c_fi = c_cnt[0] / c_tot
                raw_p.append(pval)
                tested_indices.append(idx_r)
            else:
                pval, w_fi, c_fi = None, None, None
            parsed_rows.append((r, m, ld, sp_breakdown, w_fi, c_fi, w_tot, c_tot, pval))

        fdr_by_idx = {}
        if raw_p:
            for ti, qv in zip(tested_indices, bh_fdr(raw_p)):
                fdr_by_idx[ti] = qv

        n_up = n_down = n_ctrl = n_tested = n_not_tested = 0
        for idx_r, (r, m, ld, sp_breakdown, w_fi, c_fi, w_tot, c_tot, pval) in enumerate(parsed_rows):
            lid = r["locus"]
            is_ctrl = lid.startswith("CTRL_")
            if is_ctrl:
                n_ctrl += 1

            tested_wc = False
            traj = "Not tested"
            delta = None
            out_p = None
            out_fdr = None

            if dom_canon:
                # Primary manuscript table (SD7_Domestication_FDR / fig3_domestication_volcano.tsv) defines exact 464 tested loci
                if lid in dom_canon:
                    dc = dom_canon[lid]
                    tested_wc = True
                    n_tested += 1
                    w_fi = float(dc["wild_frac"])
                    c_fi = float(dc["crop_frac"])
                    out_p = float(f"{float(dc['p_fisher']):.3e}")
                    out_fdr = float(f"{float(dc['fdr']):.3e}")
                    delta = round(float(dc["delta_intact"]) * 100, 1)
                    if dc["direction"] == "UP_Elevated":
                        traj = "Domestication UP"
                        n_up += 1
                    elif dc["direction"] == "DOWN_Dismantled":
                        traj = "Domestication DOWN"
                        n_down += 1
                    else:
                        traj = "Did not meet both criteria"
                else:
                    n_not_tested += 1
                    w_fi = None
                    c_fi = None
            else:
                # Standalone fallback without precomputed SD7 table: BH-adjust only tested loci (>=4 per group)
                if idx_r in fdr_by_idx and w_fi is not None and c_fi is not None:
                    tested_wc = True
                    n_tested += 1
                    out_p = float(f"{pval:.3e}")
                    out_fdr = float(f"{fdr_by_idx[idx_r]:.3e}")
                    diff = c_fi - w_fi
                    delta = round(diff * 100, 1)
                    if out_fdr < 0.01 and abs(diff) > 0.10:
                        if diff > 0:
                            traj = "Domestication UP"
                            n_up += 1
                        else:
                            traj = "Domestication DOWN"
                            n_down += 1
                    else:
                        traj = "Did not meet both criteria"
                else:
                    n_not_tested += 1
                    w_fi = None
                    c_fi = None

            members = [x for x in ld.get("members", "").split(",") if x]
            left_n = len([x for x in ld.get("anchors_left", "").split(",") if x])
            right_n = len([x for x in ld.get("anchors_right", "").split(",") if x])
            all_loci.append({
                "id": lid,
                "cx": cx,
                "cx_label": info["label"],
                "family": info["family"],
                "is_ctrl": is_ctrl,
                "ref": m.get("ref", ""),
                "chrom": m.get("chrom", ""),
                "start": int(m.get("start") or 0),
                "end": int(m.get("end") or 0),
                "type": m.get("ref_type", "NA"),
                "domains": m.get("domains", ""),
                "n_members": int(r["n_members"]),
                "n_union": int(m.get("n_union_fams") or r["n_members"]),
                "n_asm": int(r["n_assemblies"]),
                "frac_intact": round(float(r["frac_intact"]) * 100, 1),
                "mean_cis": round(float(r["mean_cis"]), 3),
                "occ_class": ("core" if float(r["frac_intact"]) >= 0.95 else ("soft_core" if float(r["frac_intact"]) >= 0.80 else ("shell" if float(r["frac_intact"]) >= 0.10 else "cloud"))),
                "tested_wild_crop": tested_wc,
                "wild_intact": round(w_fi * 100, 1) if w_fi is not None else None,
                "crop_intact": round(c_fi * 100, 1) if c_fi is not None else None,
                "delta": delta,
                "p_val": out_p,
                "fdr": out_fdr,
                "traj": traj,
                "mgwas": mgwas_map.get(lid, ""),
                "members": [x.split("|")[-1] for x in members],
                "anchors_l": left_n,
                "anchors_r": right_n,
                "sp_breakdown": sp_breakdown,
            })

        complex_cards.append({
            "cx": cx,
            "label": info["label"],
            "family": info["family"],
            "n_qc": n_qc,
            "n_dedup": n_dedup,
            "n_loci": len(rows),
            "n_ctrl": n_ctrl,
            "n_tested": n_tested,
            "n_not_tested": n_not_tested,
            "n_up": n_up,
            "n_down": n_down,
        })

    payload = {
        "summary": {
            "n_complexes": len(complex_cards),
            "n_qc_genomes": total_qc_genomes,
            "n_dedup_genomes": total_dedup_genomes,
            "n_loci": len(all_loci),
            "n_ctrl": sum(c["n_ctrl"] for c in complex_cards),
            "n_tested_wild_crop": sum(c["n_tested"] for c in complex_cards),
            "n_not_tested_wild_crop": sum(c["n_not_tested"] for c in complex_cards),
            "n_remodeled": sum(c["n_up"] + c["n_down"] for c in complex_cards),
        },
        "complexes": complex_cards,
        "loci": all_loci,
    }

    js_path = os.path.join(OUT, "panmgc_atlas_data.js")
    with open(js_path, "w", encoding="utf-8") as f:
        f.write("window.PANMGC_ATLAS = " + json.dumps(payload, separators=(",", ":")) + ";\n")
    print(f"Wrote {js_path}: {len(complex_cards)} complexes, {total_qc_genomes} QC genomes, {len(all_loci)} Pan-MGC loci")


if __name__ == "__main__":
    build()
