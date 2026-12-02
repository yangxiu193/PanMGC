#!/usr/bin/env python3
"""S4: genotype pan-MGC loci in one assembly from miniprot GFF hits.

A locus = member proteins + ordered flanking anchor proteins (left/right of the cluster in its
reference genome). For each locus in the target assembly:
  1. place the locus with anchors (best hits, identity >= ANCHOR_ID); choose the chromosome/region
     supported by most anchors;
  2. search members inside [region_start - PAD, region_end + PAD];
  3. call each member intact / disrupted / absent / relocated, and the locus
     intact / partial / absent / unresolved (absent only when both flanks are placed).
usage: s4_genotype.py loci.tsv query.faa hits.gff[.gz] assembly_id out.tsv"""
import collections
import gzip
import re
import sys

ANCHOR_ID = 0.80      # identity for an anchor hit to count
ANCHOR_MIN = 3        # anchors needed per flank to call that flank "placed"
PAD = 300_000         # bp searched beyond the anchor-defined region
COV_INTACT, COV_PRESENT = 0.80, 0.30
ID_PRESENT = 0.50


def read_fasta_len(path):
    L, cur = {}, None
    op = gzip.open if path.endswith(".gz") else open
    for line in op(path, "rt"):
        if line.startswith(">"):
            cur = line[1:].split()[0]
            L[cur] = 0
        else:
            L[cur] += len(line.strip())
    return L


def read_masked(path):
    """Query proteins containing a masked internal stop ('X') — annotated pseudogene-like models."""
    out, cur, seq = set(), None, []
    for line in open(path):
        if line.startswith(">"):
            if cur and "X" in "".join(seq):
                out.add(cur)
            cur, seq = line[1:].split()[0], []
        else:
            seq.append(line.strip())
    if cur and "X" in "".join(seq):
        out.add(cur)
    return out


def read_hits(path, qlen):
    hits = collections.defaultdict(list)
    op = gzip.open if path.endswith(".gz") else open
    for line in op(path, "rt"):
        if line.startswith("#") or "\tmRNA\t" not in line:
            continue
        f = line.rstrip("\n").split("\t")
        a = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
        t = a.get("Target", "").split()
        if len(t) < 3:
            continue
        q, qs, qe = t[0], int(t[1]), int(t[2])
        cov = (qe - qs + 1) / max(qlen.get(q, qe), 1)
        hits[q].append({"chr": f[0], "s": int(f[3]), "e": int(f[4]), "strand": f[6],
                        "id": float(a.get("Identity", 0)), "cov": min(cov, 1.0),
                        "fs": int(a.get("Frameshift", 0)), "stop": int(a.get("StopCodon", 0)),
                        "rank": int(a.get("Rank", 1))})
    return hits


def place(anchors, hits):
    pts = []
    for q in anchors:
        good = [h for h in hits.get(q, []) if h["id"] >= ANCHOR_ID and h["cov"] >= 0.5]
        if good:
            h = max(good, key=lambda x: (x["id"] * x["cov"]))
            pts.append((h["chr"], (h["s"] + h["e"]) // 2))
    return pts


def main():
    loci_f, qfa, gff, asm, out = sys.argv[1:6]
    qlen = read_fasta_len(qfa)
    pseudo_q = read_masked(qfa)
    hits = read_hits(gff, qlen)
    rows = []
    for line in open(loci_f):
        if line.startswith("locus_id"):
            continue
        lid, ref, members, left, right = line.rstrip("\n").split("\t")[:5]
        members = [m for m in members.split(",") if m]
        left = [m for m in left.split(",") if m]
        right = [m for m in right.split(",") if m]
        lp, rp = place(left, hits), place(right, hits)
        chrs = collections.Counter(c for c, _ in lp + rp)
        state, chrom, rs, re_ = "unresolved", "", 0, 0
        nl = nr = 0
        if chrs:
            chrom = chrs.most_common(1)[0][0]
            xs = sorted(p for c, p in lp + rp if c == chrom)
            med = xs[len(xs) // 2]
            xs = [x for x in xs if abs(x - med) < 3_000_000]  # drop stray anchors
            rs, re_ = min(xs) - PAD, max(xs) + PAD
            nl = sum(1 for c, p in lp if c == chrom and rs <= p <= re_)
            nr = sum(1 for c, p in rp if c == chrom and rs <= p <= re_)
        calls = []
        for m in members:
            hs = hits.get(m, [])
            inwin = [h for h in hs if h["chr"] == chrom and h["e"] >= rs and h["s"] <= re_
                     and h["id"] >= ID_PRESENT and h["cov"] >= COV_PRESENT]
            if inwin:
                h = max(inwin, key=lambda x: (x["cov"] * x["id"]))
                cn = sum(1 for x in inwin if x["cov"] >= COV_INTACT)
                # a stop inherited from a pseudogene-like query (masked 'X') is not evidence of LoF
                stop = h["stop"] if m not in pseudo_q else 0
                if h["cov"] < COV_INTACT:
                    st = "truncated"
                elif stop and not h["fs"] and h["id"] >= 0.95:
                    st = "lof_stop"   # clean premature stop: strict LoF evidence
                elif h["fs"] or stop:
                    st = "lof_fs"     # frameshift (often a miniprot splice artefact): reported, not counted as LoF
                else:
                    st = "intact"
                calls.append((m, st, h["id"], h["cov"], cn, "%d-%d" % (h["s"], h["e"])))
            else:
                far = [h for h in hs if h["id"] >= 0.9 and h["cov"] >= COV_INTACT]
                calls.append((m, "relocated" if far else "absent", 0.0, 0.0, 0, "0-0"))
        n = collections.Counter("intact" if c[1] == "lof_fs" else ("lof" if c[1] == "lof_stop" else c[1])
                                for c in calls)
        n_abs = n["absent"] + n["relocated"]
        flanks_ok = nl >= ANCHOR_MIN and nr >= ANCHOR_MIN
        one_flank = nl >= ANCHOR_MIN or nr >= ANCHOR_MIN
        if n_abs == len(calls):
            state = "absent" if flanks_ok else "unresolved"
        elif not one_flank:
            state = "unresolved"
        elif n["intact"] == len(calls):
            state = "intact"
        elif n_abs == 0 and n["truncated"] == 0:
            state = "lof"          # all members present, >=1 frameshift / premature stop
        else:
            state = "partial"      # >=1 member structurally missing or truncated
        rows.append((lid, asm, state, chrom, max(rs, 0), re_, nl, nr, n["intact"], n["lof"],
                     n["truncated"], n_abs, len(calls), ";".join("%s:%s:%.2f:%.2f:%d:%s" % c for c in calls)))
    with open(out, "w") as f:
        f.write("locus_id\tassembly\tstate\tchrom\twin_start\twin_end\tanchors_left\tanchors_right\t"
                "n_intact\tn_lof\tn_truncated\tn_absent\tn_members\tmember_calls\n")
        for r in rows:
            f.write("\t".join(map(str, r)) + "\n")


if __name__ == "__main__":
    main()
