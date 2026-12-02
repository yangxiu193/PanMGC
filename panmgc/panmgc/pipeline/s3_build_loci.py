#!/usr/bin/env python3
"""S3b (PanMGC v2): merge plantiSMASH clusters from all annotated assemblies of one complex into pan-MGC loci,
with within-locus frequency denoising (>=25% of detected syntenic clusters) to prevent pan-member inflation
from rare annotation chimeras when scaling to 100+ annotated genomes.

usage: s3_build_loci.py COMPLEX REF_ID ID [ID ...]
Writes s3/<complex>/loci.tsv, loci_meta.tsv, query.faa"""
import collections
import gzip
import math
import os
import re
import subprocess
import sys
import tarfile

W = os.environ.get("PANMGC_WORKDIR", os.path.abspath("./work"))
MMSEQS = os.environ.get("MMSEQS_BIN", "mmseqs")
MIN_BIO, JAC, MIN_ANCHOR, N_ANCHOR = 3, 0.4, 2, 10
CANON_FRAC = 0.25


def fasta(path):
    seqs, cur = {}, None
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith(">"):
                cur = line[1:].split()[0]
                seqs[cur] = []
            else:
                seqs[cur].append(line.strip())
    return {k: "".join(v).rstrip(".*").replace(".", "X").replace("*", "X") for k, v in seqs.items()}


def parse_clusters(asm):
    tf = tarfile.open(os.path.join(W, "s2", asm, "plantismash_out.tar.gz"))
    for m in tf.getmembers():
        if not re.search(r"\.cluster\d+\.gbk$", m.name):
            continue
        txt = tf.extractfile(m).read().decode("utf-8", "replace")
        ctype = re.search(r'/product="([^"]+)"', txt)
        genes, bio = [], {}
        for feat in re.split(r"\n     (?=CDS )", txt)[1:]:
            g = re.search(r'/gene="([^"]+)"', feat)
            if not g:
                continue
            genes.append(g.group(1))
            sm = " ".join(re.findall(r'/sec_met="([^"]+)"', feat, re.S))
            if "Kind: biosynthetic" in sm:
                doms = re.findall(r"([A-Za-z0-9_\-]+) \(E-value", sm.replace("\n", " "))
                bio[g.group(1)] = sorted(set(doms))
        yield os.path.basename(m.name).replace(".gbk", ""), (ctype.group(1) if ctype else "NA"), genes, bio


def main():
    cx, ref, ids = sys.argv[1], sys.argv[2], sys.argv[3:]
    out = os.path.join(W, "s3", cx)
    os.makedirs(out, exist_ok=True)
    prot, clusters = {}, []
    for a in ids:
        s2 = os.path.join(W, "s2", a)
        if not os.path.exists(os.path.join(s2, "done")):
            continue
        p = fasta(os.path.join(s2, "proteins.faa.gz"))
        rows = [l.rstrip("\n").split("\t") for l in open(os.path.join(s2, "genes.tsv"))][1:]
        g2m = {r[4]: r[5] for r in rows}
        by_chr = collections.defaultdict(list)
        for r in rows:
            by_chr[r[0]].append((int(r[1]), r[4]))
        for c in by_chr:
            by_chr[c].sort()
        pos = {r[4]: (r[0], int(r[1]), int(r[2])) for r in rows}
        for cid, ctype, genes, bio in parse_clusters(a):
            genes = [g for g in genes if g in pos]
            bio = {g: d for g, d in bio.items() if g in pos and g2m.get(g) in p}
            fams = {x for d in bio.values() for x in d}
            if len(bio) < MIN_BIO or len(fams) < 2:
                continue
            ch = pos[genes[0]][0]
            lst = [g for _, g in by_chr[ch]]
            i0 = lst.index(min(genes, key=lambda g: pos[g][1]))
            i1 = lst.index(max(genes, key=lambda g: pos[g][1]))
            left = list(reversed(lst[max(0, i0 - N_ANCHOR) : i0]))
            right = lst[i1 + 1 : i1 + 1 + N_ANCHOR]

            def tag(g, a=a):
                return "%s|%s" % (a, g2m[g])

            for g in list(bio) + left + right:
                if g2m.get(g) in p:
                    prot[tag(g)] = p[g2m[g]]
            clusters.append({
                "asm": a,
                "cid": cid,
                "type": ctype,
                "chr": ch,
                "start": min(pos[g][1] for g in genes),
                "end": max(pos[g][2] for g in genes),
                "bio": [tag(g) for g in bio],
                "left": [tag(g) for g in left if g2m.get(g) in p],
                "right": [tag(g) for g in right if g2m.get(g) in p],
                "domains": sorted(fams),
            })
    print(cx, "assemblies", len({c["asm"] for c in clusters}), "clusters kept", len(clusters), file=sys.stderr)
    tmp = os.path.join(out, "mm")
    os.makedirs(tmp, exist_ok=True)
    with open(os.path.join(tmp, "in.faa"), "w") as f:
        for k, v in prot.items():
            f.write(">%s\n%s\n" % (k, v))
    subprocess.run(
        [
            MMSEQS, "easy-cluster", os.path.join(tmp, "in.faa"), os.path.join(tmp, "fam"),
            os.path.join(tmp, "tmp"), "--min-seq-id", "0.5", "-c", "0.7", "--cov-mode", "0",
            "--threads", "8", "-v", "1",
        ],
        check=True,
    )
    fam = {}
    for l in open(os.path.join(tmp, "fam_cluster.tsv")):
        r, m = l.rstrip("\n").split("\t")
        fam[m] = r
    for c in clusters:
        c["F"] = {fam[x] for x in c["bio"] if x in fam}
        c["A"] = {fam[x] for x in c["left"] + c["right"] if x in fam}
    par = list(range(len(clusters)))

    def find(i):
        while par[i] != i:
            par[i] = par[par[i]]
            i = par[i]
        return i

    by_fam = collections.defaultdict(list)
    for i, c in enumerate(clusters):
        for x in c["F"]:
            by_fam[x].append(i)
    for i, c in enumerate(clusters):
        for j in {j for x in c["F"] for j in by_fam[x] if j > i}:
            d = clusters[j]
            if c["asm"] == d["asm"]:
                continue
            jac = len(c["F"] & d["F"]) / len(c["F"] | d["F"])
            if jac >= JAC and len(c["A"] & d["A"]) >= MIN_ANCHOR:
                par[find(i)] = find(j)
    groups = collections.defaultdict(list)
    for i in range(len(clusters)):
        groups[find(i)].append(clusters[i])
    loci, meta, query = [], [], {}
    ranked = sorted(groups.values(), key=lambda cs: -len({c["asm"] for c in cs}))
    for n, cs in enumerate(ranked, 1):
        rep = max(cs, key=lambda c: (c["asm"] == ref, len(c["F"])))
        allf = set().union(*[c["F"] for c in cs])
        # Within-detected-cluster frequency denoising (>=25% of clusters at this locus)
        n_asms_locus = len({c["asm"] for c in cs})
        fam_asm_cnt = collections.Counter()
        for x in allf:
            fam_asm_cnt[x] = len({c["asm"] for c in cs if x in c["F"]})
        min_sup = max(1, int(math.ceil(CANON_FRAC * n_asms_locus)))
        canonf = {x for x, cnt in fam_asm_cnt.items() if cnt >= min_sup}
        if len(canonf) < MIN_BIO:
            canonf = set(rep["F"])

        members = []
        for x in sorted(canonf):
            cand = [m for m in rep["bio"] if fam.get(m) == x] or [
                m for c in cs for m in c["bio"] if fam.get(m) == x
            ]
            members.append(cand[0])
        lid = "PMGC_%s_%03d" % (cx, n)
        for m in members + rep["left"] + rep["right"]:
            query[m] = prot[m]
        loci.append((lid, rep["asm"], ",".join(members), ",".join(rep["left"]), ",".join(rep["right"])))
        meta.append((
            lid, rep["asm"], rep["cid"], rep["type"], rep["chr"], rep["start"], rep["end"],
            len(members), n_asms_locus, len(cs),
            ";".join(sorted({c["type"] for c in cs})), ";".join(rep["domains"]), len(allf),
        ))
    ctl = os.path.join(out, "control_loci.tsv")
    if os.path.exists(ctl):
        cq, cur = {}, None
        for l in open(os.path.join(out, "control_query.faa")):
            if l.startswith(">"):
                cur = l[1:].strip()
                cq[cur] = ""
            else:
                cq[cur] += l.strip()
        for l in open(ctl):
            f = l.rstrip("\n").split("\t")
            if f[0] == "locus_id":
                continue
            loci.append(tuple(f[:5]))
            nm = len([x for x in f[2].split(",") if x])
            meta.append((f[0], f[1], "control", "control", f[5], f[6], f[7], nm, "", "", "control", "", nm))
            for m in ",".join(f[2:5]).split(","):
                if m:
                    query[m] = cq[m]
    with open(os.path.join(out, "loci.tsv"), "w") as f:
        f.write("locus_id\tref\tmembers\tanchors_left\tanchors_right\n")
        for r in loci:
            f.write("\t".join(map(str, r)) + "\n")
    with open(os.path.join(out, "loci_meta.tsv"), "w") as f:
        f.write(
            "locus_id\tref\tref_cluster\tref_type\tchrom\tstart\tend\tn_members\t"
            "n_assemblies_detected\tn_clusters\ttypes\tdomains\tn_union_fams\n"
        )
        for r in meta:
            f.write("\t".join(map(str, r)) + "\n")
    with open(os.path.join(out, "query.faa"), "w") as f:
        for k, v in query.items():
            f.write(">%s\n%s\n" % (k, v))
    print(cx, "loci", len(loci), "query proteins", len(query), file=sys.stderr)


if __name__ == "__main__":
    main()
