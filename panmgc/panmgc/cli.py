#!/usr/bin/env python3
"""Command-line interface for PanMGC."""
import argparse
import os
import subprocess
import sys

try:
    from . import __version__
except ImportError:
    sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))
    from panmgc import __version__


def main(argv=None):
    parser = argparse.ArgumentParser(
        prog="panmgc",
        description="PanMGC: Pangenome-scale Metabolic Gene Cluster discovery and annotation-free synteny genotyping.",
    )
    parser.add_argument("--version", action="version", version=f"panmgc {__version__}")
    sub = parser.add_subparsers(dest="cmd", required=True)

    p_gff = sub.add_parser("normalize-gff", help="Normalize heterogeneous GFF3 + match chromosome IDs to FASTA")
    p_gff.add_argument("gff")
    p_gff.add_argument("out_gff")
    p_gff.add_argument("out_genes")
    p_gff.add_argument("--seq-lengths", default=None)

    p_mrg = sub.add_parser("merge", help="Merge plantiSMASH clusters across annotated genomes with frequency denoising")
    p_mrg.add_argument("complex")
    p_mrg.add_argument("ref_id")
    p_mrg.add_argument("assemblies", nargs="+")

    p_gt = sub.add_parser("genotype", help="Genotype pan-MGC loci from miniprot GFF alignments")
    p_gt.add_argument("loci_tsv")
    p_gt.add_argument("query_faa")
    p_gt.add_argument("hits_gff")
    p_gt.add_argument("assembly_id")
    p_gt.add_argument("out_tsv")

    p_mat = sub.add_parser("matrix", help="Build self-calibrated state & CIS matrices across QC-passing genomes")
    p_mat.add_argument("complex")
    p_mat.add_argument("locus_set")
    p_mat.add_argument("stage_dir")

    args = parser.parse_args(argv)
    srv_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "pipeline")
    if args.cmd == "normalize-gff":
        cmd = [sys.executable, os.path.join(srv_dir, "gff_longest.py"), args.gff, args.out_gff, args.out_genes]
        if args.seq_lengths:
            cmd.append(args.seq_lengths)
        sys.exit(subprocess.call(cmd))
    elif args.cmd == "merge":
        sys.exit(subprocess.call([sys.executable, os.path.join(srv_dir, "s3_build_loci.py"), args.complex, args.ref_id, *args.assemblies]))
    elif args.cmd == "genotype":
        sys.exit(subprocess.call([sys.executable, os.path.join(srv_dir, "s4_genotype.py"), args.loci_tsv, args.query_faa, args.hits_gff, args.assembly_id, args.out_tsv]))
    elif args.cmd == "matrix":
        sys.exit(subprocess.call([sys.executable, os.path.join(srv_dir, "s6_matrix.py"), args.complex, args.locus_set, args.stage_dir]))


if __name__ == "__main__":
    main()
