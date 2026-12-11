#!/usr/bin/env python3
"""Normalise a GFF3 (NCBI / GWH / SGN / CuGenDB / IPK styles) to one protein-coding transcript per gene
(longest total CDS). Writes gene / mRNA / exon / CDS lines with clean IDs, plus a gene table
(seqid, start, end, strand, gene_id, mrna_id, cds_len) used later for synteny anchors.
Automatically maps GFF seqids like 'BGV006865_ch01' <-> FASTA '1' or 'chr01' when exact names differ.
Sequences shorter than MIN_SEQ (organelles, small unplaced scaffolds) are skipped when a
seqkit fx2tab length table is given.
usage: gff_longest.py in.gff3[.gz] out.gff3 out_genes.tsv [seq_lengths.tsv]"""
import collections
import gzip
import re
import sys


def attrs(s):
    d = {}
    for kv in s.strip().strip(";").split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            d[k.strip()] = v.strip()
    return d


def clean(x):
    return re.sub(r"[^A-Za-z0-9_.:\-]", "_", x)


def norm_chr_key(seqid):
    """Extract canonical chromosome token (e.g. 'BGV006865_ch01' -> '1', 'chr05' -> '5', 'chr1H' -> '1h')."""
    m = re.search(r"(?:^|[_\-.])(?:chr|chromosome|ch)0*([0-9]+[A-Za-z]?|[IVX]+)$", seqid, re.I)
    if m:
        return m.group(1).lower()
    if re.fullmatch(r"0*[0-9]+[A-Za-z]?", seqid):
        return re.sub(r"^0+(?=[0-9])", "", seqid).lower()
    return None


MIN_SEQ = 1_000_000


def main():
    src, out_gff, out_tab = sys.argv[1:4]
    keep_seq = None
    all_fa_seqs = set()
    key_to_fa = {}
    ambig_keys = set()
    if len(sys.argv) > 4:
        keep_seq = set()
        for l in open(sys.argv[4]):
            f = l.rstrip("\n").split("\t")
            if len(f) >= 2 and f[-1].strip().isdigit():
                fa_id = f[0].split()[0]
                all_fa_seqs.add(fa_id)
                if int(f[-1]) >= MIN_SEQ:
                    keep_seq.add(fa_id)
                    k = norm_chr_key(fa_id)
                    if k:
                        if k in key_to_fa and key_to_fa[k] != fa_id:
                            ambig_keys.add(k)
                        else:
                            key_to_fa[k] = fa_id
        for k in ambig_keys:
            key_to_fa.pop(k, None)

    def resolve_seq(seqid):
        if keep_seq is None:
            return seqid
        if seqid in keep_seq:
            return seqid
        if seqid in all_fa_seqs:
            return None  # present in FASTA, but shorter than MIN_SEQ
        k = norm_chr_key(seqid)
        if k and k in key_to_fa:
            return key_to_fa[k]
        return None

    op = gzip.open if src.endswith(".gz") else open
    genes, tx_parent, cds = {}, {}, collections.defaultdict(list)
    tx_types = {"mRNA", "transcript"}
    for line in op(src, "rt", encoding="utf-8", errors="replace"):
        if line.startswith("#") or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9:
            continue
        seq = resolve_seq(f[0])
        if seq is None:
            continue
        typ, a = f[2], attrs(f[8])
        if typ == "gene":
            gid = a.get("ID")
            if gid and a.get("gene_biotype", "protein_coding") in ("protein_coding", ""):
                genes[gid] = (seq, int(f[3]), int(f[4]), f[6])
        elif typ in tx_types:
            tid = a.get("ID")
            if tid:
                tx_parent[tid] = a.get("Parent", "").split(",")[0]
        elif typ == "CDS":
            par = a.get("Parent", "").split(",")[0]
            if par:
                cds[par].append((seq, int(f[3]), int(f[4]), f[6], f[7]))
    best = {}
    for tid, parts in cds.items():
        gid = tx_parent.get(tid) or tid
        L = sum(e - s + 1 for _, s, e, _, _ in parts)
        if gid not in best or L > best[gid][1]:
            best[gid] = (tid, L)
    rows = []
    for gid, (tid, L) in best.items():
        parts = sorted(cds[tid], key=lambda x: x[1])
        seq, strand = parts[0][0], parts[0][3]
        if any(p[0] != seq for p in parts):
            continue
        s, e = parts[0][1], max(p[2] for p in parts)
        rows.append((seq, s, e, strand, clean(gid), clean(tid) + ".m", L, parts))
    rows.sort(key=lambda r: (r[0], r[1]))
    with open(out_gff, "w") as g, open(out_tab, "w") as t:
        g.write("##gff-version 3\n")
        t.write("seqid\tstart\tend\tstrand\tgene\tmrna\tcds_len\n")
        for seq, s, e, strand, gid, mid, L, parts in rows:
            g.write("%s\tpan\tgene\t%d\t%d\t.\t%s\t.\tID=%s\n" % (seq, s, e, strand, gid))
            g.write("%s\tpan\tmRNA\t%d\t%d\t.\t%s\t.\tID=%s;Parent=%s\n" % (seq, s, e, strand, mid, gid))
            for i, (_, cs, ce, _, ph) in enumerate(parts, 1):
                g.write("%s\tpan\texon\t%d\t%d\t.\t%s\t.\tID=%s.e%d;Parent=%s\n" % (seq, cs, ce, strand, mid, i, mid))
                g.write("%s\tpan\tCDS\t%d\t%d\t.\t%s\t%s\tID=%s.c;Parent=%s\n" % (seq, cs, ce, strand, ph if ph in "012" else "0", mid, mid))
            t.write("%s\t%d\t%d\t%s\t%s\t%s\t%d\n" % (seq, s, e, strand, gid, mid, L))
    print("genes_in_gff", len(genes), "kept", len(rows), file=sys.stderr)


if __name__ == "__main__":
    main()
