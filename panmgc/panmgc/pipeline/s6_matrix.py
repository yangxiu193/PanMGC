#!/usr/bin/env python3
"""S6: final locus x assembly state & Cluster Integrity Score (CIS) matrices for one complex.

Corrections applied on top of s4_genotype.py:
  * self-baseline: a query protein whose alignment to its OWN source assembly is not "intact"
    (miniprot inserts frameshifts at non-canonical splice sites, or the model carries a stop) is
    unreliable for LoF/truncation calls -> its lof/truncated calls are treated as intact;
  * redundancy: loci whose member hits overlap on the same chromosome in >= 50% of the assemblies where
    both are placed (and >= 2 assemblies) are merged; a control locus wins, else the one with most members;
  * QC: only assemblies passing the length rule (>= 70% of complex median, S1) are counted;
  * deduplication: locus summary frequencies use one representative per Mash duplicate group (s7/<cx>_groups.tsv)
    when available, avoiding clonal/resubmission bias;
  * CIS (Cluster Integrity Score): continuous [0, 1] fraction of intact biosynthetic genes per locus x assembly.
States: intact | lof (all members present, >=1 premature stop) | partial (>=1 member missing/truncated, >=1 present) |
absent (all members missing, both flanks placed) | unresolved.
usage: s6_matrix.py COMPLEX SET STAGE_DIR      e.g. s6_matrix.py rice loci s4   |   rice control s4c"""
import collections
import csv
import os
import sys

W = os.environ.get("PANMGC_WORKDIR", os.path.abspath("./work"))
ANCHOR_MIN = 3


def load_qc(cx, man):
    lens = {}
    for i, r in man.items():
        if r["complex"] != cx:
            continue
        p = os.path.join(W, "s1", i, "seqkit_stats.tsv")
        if os.path.exists(p):
            rows = list(csv.DictReader(open(p), delimiter="\t"))
            if rows:
                lens[i] = int(float(rows[0]["sum_len"]))
    if not lens:
        return set()
    med = sorted(lens.values())[len(lens) // 2]
    return {i for i, L in lens.items() if L >= 0.7 * med}


def load_dedup_reps(cx, keep):
    grp_p = os.path.join(W, "s7", "%s_groups.tsv" % cx)
    if not os.path.exists(grp_p):
        return set(keep), {}
    rep = {}
    subpop = {}
    for r in csv.DictReader(open(grp_p), delimiter="\t"):
        rep[r["id"]] = r["dup_rep"]
        subpop[r["id"]] = r.get("inferred_subpop", "")
    # If dup_rep itself didn't pass QC/keep, pick first member in keep
    by_grp = collections.defaultdict(list)
    for a in keep:
        by_grp[rep.get(a, a)].append(a)
    dedup = set()
    for g, members in by_grp.items():
        dedup.add(g if g in members else sorted(members)[0])
    return dedup, subpop


def parse_calls(s):
    out = []
    for c in s.split(";"):
        if not c:
            continue
        m, st, idt, cov, cn, span = c.rsplit(":", 5)
        a, b = (int(x) for x in span.split("-"))
        out.append([m, st, float(idt), float(cov), int(cn), a, b])
    return out


def locus_state_and_cis(calls, nl, nr):
    n = collections.Counter(c[1] for c in calls)
    n_abs = n["absent"] + n["relocated"]
    flanks_ok = nl >= ANCHOR_MIN and nr >= ANCHOR_MIN
    one = nl >= ANCHOR_MIN or nr >= ANCHOR_MIN
    tot = max(len(calls), 1)
    if n_abs == len(calls):
        return ("absent", 0.0) if flanks_ok else ("unresolved", None)
    if not one:
        return ("unresolved", None)
    cis = n["intact"] / tot
    if n["intact"] == len(calls):
        return ("intact", 1.0)
    if n_abs == 0 and n["truncated"] == 0:
        return ("lof", cis)
    return ("partial", cis)


def main():
    cx, kind, stage = sys.argv[1:4]
    man = {r["id"]: r for r in csv.DictReader(open(os.path.join(W, "manifest_resolved.tsv")), delimiter="\t")}
    qc = load_qc(cx, man)
    lf = "loci.tsv" if kind == "loci" else "%s_loci.tsv" % kind
    loci = [r for r in csv.DictReader(open(os.path.join(W, "s3", cx, lf)), delimiter="\t")]
    lids = [r["locus_id"] for r in loci]
    nmem = {r["locus_id"]: len([x for x in r["members"].split(",") if x]) for r in loci}
    G = {}
    for i in man:
        if man[i]["complex"] != cx:
            continue
        p = os.path.join(W, stage, i, "genotype.tsv")
        if not (os.path.exists(os.path.join(W, stage, i, "done")) and os.path.exists(p)):
            continue
        for r in csv.DictReader(open(p), delimiter="\t"):
            G[(r["locus_id"], i)] = {
                "chrom": r["chrom"],
                "nl": int(r["anchors_left"]),
                "nr": int(r["anchors_right"]),
                "calls": parse_calls(r["member_calls"]),
            }
    asms = sorted({a for _, a in G})
    # self-baseline splice/stop filter
    unreliable = set()
    for (l, a), g in G.items():
        for c in g["calls"]:
            if c[0].split("|")[0] == a and c[1] not in ("intact",):
                unreliable.add(c[0])
    state = {}
    cis_map = {}
    for (l, a), g in G.items():
        for c in g["calls"]:
            if c[0] in unreliable and c[1] in ("lof_stop", "lof_fs", "truncated"):
                c[1] = "intact"
            elif c[1] == "lof_fs":
                c[1] = "intact"
            elif c[1] == "lof_stop":
                c[1] = "lof"
        st_val, cis_val = locus_state_and_cis(g["calls"], g["nl"], g["nr"])
        state[(l, a)] = st_val
        cis_map[(l, a)] = cis_val

    # redundancy merge across overlapping physical intervals
    span = {}
    for (l, a), g in G.items():
        xs = [(c[5], c[6]) for c in g["calls"] if c[5] > 0]
        if xs and g["chrom"]:
            span[(l, a)] = (g["chrom"], min(x[0] for x in xs), max(x[1] for x in xs))
    par = {l: l for l in lids}

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    by_asm = collections.defaultdict(list)
    for (l, a), s in span.items():
        by_asm[a].append((s, l))
    ov = collections.Counter()
    for a, xs in by_asm.items():
        xs.sort()
        for i, ((c1, s1, e1), l1) in enumerate(xs):
            for (c2, s2, e2), l2 in xs[i + 1 :]:
                if c2 != c1 or s2 > e1:
                    break
                k = tuple(sorted((l1, l2)))
                ov[k] += 1
    placed_by = collections.defaultdict(set)
    for (l, a) in span:
        placed_by[l].add(a)
    for (l1, l2), n in (ov.items() if kind != "bg" else []):
        both = len(placed_by[l1] & placed_by[l2])
        if n >= 2 and n >= 0.5 * both:
            r1, r2 = find(l1), find(l2)
            if r1 != r2:
                win = max((r1, r2), key=lambda x: (x.startswith("CTRL_"), nmem[x]))
                par[r1 if win == r2 else r2] = win
    groups = collections.defaultdict(list)
    for l in lids:
        groups[find(l)].append(l)

    out_dir = os.path.join(W, "s6")
    os.makedirs(out_dir, exist_ok=True)
    keep = [a for a in asms if a in qc]
    dedup_keep, _ = load_dedup_reps(cx, keep)
    eval_asms = sorted(dedup_keep) if dedup_keep else keep

    with open(os.path.join(out_dir, "%s_%s_matrix.tsv" % (cx, kind)), "w") as f:
        f.write("locus\tmerged\t" + "\t".join(keep) + "\n")
        for rep, ms in sorted(groups.items()):
            f.write(
                "%s\t%s\t%s\n"
                % (rep, ",".join(sorted(m for m in ms if m != rep)), "\t".join(state.get((rep, a), "NA") for a in keep))
            )

    if kind != "bg":
        with open(os.path.join(out_dir, "%s_%s_cis_matrix.tsv" % (cx, kind)), "w") as f:
            f.write("locus\tmerged\t" + "\t".join(keep) + "\n")
            for rep, ms in sorted(groups.items()):
                vals = [
                    "NA" if cis_map.get((rep, a)) is None else ("%.4f" % cis_map[(rep, a)])
                    for a in keep
                ]
                f.write("%s\t%s\t%s\n" % (rep, ",".join(sorted(m for m in ms if m != rep)), "\t".join(vals)))

    species = sorted({man[a]["species"] for a in eval_asms})
    with open(os.path.join(out_dir, "%s_%s_locus_summary.tsv" % (cx, kind)), "w") as f:
        f.write(
            "locus\tn_merged\tn_members\tn_assemblies\tfrac_intact\tfrac_present\tfrac_any_present\tmean_cis\tclass\t"
            + "\t".join("%s:intact/lof/partial/absent" % s for s in species)
            + "\n"
        )
        classes = collections.Counter()
        for rep, ms in sorted(groups.items()):
            st = [state.get((rep, a)) for a in eval_asms if state.get((rep, a)) not in (None, "NA", "unresolved")]
            cs = [cis_map.get((rep, a)) for a in eval_asms if cis_map.get((rep, a)) is not None]
            if not st:
                continue
            fi = sum(s == "intact" for s in st) / len(st)
            fp = sum(s in ("intact", "lof") for s in st) / len(st)
            fany = sum(s in ("intact", "lof", "partial") for s in st) / len(st)
            mcis = sum(cs) / len(cs) if cs else 0.0
            cl = "core" if fany >= 0.95 else ("soft_core" if fany >= 0.85 else ("cloud" if fany < 0.05 else "shell"))
            classes[cl] += 1
            per = []
            for s in species:
                c = collections.Counter(state.get((rep, a)) for a in eval_asms if man[a]["species"] == s)
                per.append("%d/%d/%d/%d" % (c["intact"], c["lof"], c["partial"], c["absent"]))
            f.write(
                "%s\t%d\t%d\t%d\t%.3f\t%.3f\t%.3f\t%.3f\t%s\t%s\n"
                % (rep, len(ms) - 1, nmem[rep], len(st), fi, fp, fany, mcis, cl, "\t".join(per))
            )
    print(
        "%s %s: genotyped=%d, QC_pass=%d, dedup_used=%d, loci=%d->%d, unreliable_q=%d"
        % (cx, kind, len(asms), len(keep), len(eval_asms), len(lids), len(groups), len(unreliable))
    )
    print("occupancy classes (any_present: core>=0.95, soft_core>=0.85, shell, cloud<0.05):", dict(classes))


if __name__ == "__main__":
    main()
