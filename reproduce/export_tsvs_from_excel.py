#!/usr/bin/env python3
"""Convert Source_Data.xlsx and Supplementary_Data.xlsx back into analysis/figure_data/*.tsv and analysis/results/*.tsv
so all R figure scripts (figures/render_fig1_fig2.R .. render_fig7_and_supp.R) run out-of-the-box."""
import csv
import os
import sys
import openpyxl

SHEET_TO_TSV = {
    ("Source_Data.xlsx", "Fig_1b"): "analysis/figure_data/fig1_denoise_benchmark.tsv",
    ("Source_Data.xlsx", "Fig_1c"): "analysis/figure_data/fig1_positive_controls.tsv",
    ("Source_Data.xlsx", "Fig_2a_Sectors"): "analysis/figure_data/fig2_circos_sectors.tsv",
    ("Source_Data.xlsx", "Fig_2a_Chords"): "analysis/figure_data/fig2_circos_chords.tsv",
    ("Source_Data.xlsx", "Fig_2b"): "analysis/figure_data/fig2_alluvial_4axis.tsv",
    ("Source_Data.xlsx", "Fig_2c"): "analysis/figure_data/fig2_all_panmgc_loci.tsv",
    ("Source_Data.xlsx", "Fig_3a"): "analysis/figure_data/fig3_domestication_volcano.tsv",
    ("Source_Data.xlsx", "Fig_3b_Genes"): "analysis/figure_data/fig3_synteny_genes.tsv",
    ("Source_Data.xlsx", "Fig_3b_Links"): "analysis/figure_data/fig3_synteny_links.tsv",
    ("Source_Data.xlsx", "Fig_3c"): "analysis/figure_data/fig3_showcase_haplotypes.tsv",
    ("Source_Data.xlsx", "Fig_3d"): "analysis/figure_data/fig3_rice_gj_xi_divergence.tsv",
    ("Source_Data.xlsx", "Fig_4a_4c"): "analysis/figure_data/fig4_ternary_12cx.tsv",
    ("Source_Data.xlsx", "Fig_4b"): "analysis/figure_data/fig4_subtelomere_te.tsv",
    ("Source_Data.xlsx", "Fig_4_H1_Control"): "analysis/figure_data/fig4_single_gene_h1.tsv",
    ("Source_Data.xlsx", "Fig_5a"): "analysis/figure_data/fig5_bipartite_arcs.tsv",
    ("Source_Data.xlsx", "Fig_5b"): "analysis/figure_data/fig5_perm_null_10000.tsv",
    ("Source_Data.xlsx", "Fig_5c_Other3"): "analysis/results/multiomics_coexp_pairs.tsv",
    ("Source_Data.xlsx", "Fig_6a"): "analysis/figure_data/fig6_barley_3stage_progression.tsv",
    ("Source_Data.xlsx", "Fig_6b"): "analysis/figure_data/fig6_panbart20_organ_heatmap.tsv",
    ("Source_Data.xlsx", "Fig_6c"): "analysis/figure_data/fig6_panbart20_coexp.tsv",
    ("Source_Data.xlsx", "Fig_6d"): "analysis/figure_data/fig6_panbart20_allele_coupling.tsv",
    ("Source_Data.xlsx", "Fig_7a_SuppFig_1"): "analysis/figure_data/fig1d_synthetic_benchmark.tsv",
    ("Source_Data.xlsx", "Fig_7b_SuppFig_2"): "analysis/figure_data/fig7_selection_dnds_pi_fst.tsv",
    ("Source_Data.xlsx", "Fig_7c_Perm10000"): "analysis/figure_data/fig7_h3k27me3_perm_10000.tsv",
    ("Source_Data.xlsx", "Fig_7d_TE_Vehicles"): "analysis/figure_data/fig7_te_superfamily_vehicles.tsv",
    ("Source_Data.xlsx", "Fig_7e_SuppFig_4"): "analysis/figure_data/fig7_structure_3d_coords.tsv",
    ("Source_Data.xlsx", "SuppFig_3a_TAD_Bins"): "analysis/figure_data/fig7_hic_tad_bins.tsv",
    ("Source_Data.xlsx", "SuppFig_3b_EpigLoci"): "analysis/figure_data/fig7_epigenetic_loci.tsv",
    ("Source_Data.xlsx", "SuppFig_4_Summary"): "analysis/figure_data/fig7_structure_summary.tsv",
    ("Source_Data.xlsx", "Fig_7e_DockedPoses"): "analysis/figure_data/fig7_docked_ligands_3d.tsv",
    ("Source_Data.xlsx", "Fig_7e_PocketAtoms"): "analysis/figure_data/fig7_pocket_atoms_3d.tsv",
    ("Source_Data.xlsx", "Fig_7e_DockSummary"): "analysis/figure_data/fig7_docking_affinity_summary.tsv",
    ("Source_Data.xlsx", "Fig_5b_7c_GeneTables"): "analysis/figure_data/fig5b_7c_gene_contingency.tsv",
    ("Source_Data.xlsx", "Fig_5b_7c_GeneIDs"): "analysis/figure_data/fig5b_7c_gene_ids.tsv",
    ("Supplementary_Data.xlsx", "SD1_Complex_Summary"): "analysis/figure_data/fig2_reference_blindspot.tsv",
    ("Supplementary_Data.xlsx", "SD6_Sensitivity_Checks"): "analysis/figure_data/fig3_sensitivity_checks.tsv",
    ("Supplementary_Data.xlsx", "SD10_Turnover_Regimes"): "analysis/results/all_turnover_regimes.tsv",
    ("Supplementary_Data.xlsx", "SD18_Split_Allele_Audit"): "analysis/figure_data/sd18_split_allele_audit.tsv",
}


def main():
    xlsx_dir = sys.argv[1] if len(sys.argv) > 1 else "."
    out_root = sys.argv[2] if len(sys.argv) > 2 else "."
    wbs = {}
    for (xfn, sname), rel_out in SHEET_TO_TSV.items():
        if xfn not in wbs:
            wbs[xfn] = openpyxl.load_workbook(os.path.join(xlsx_dir, xfn), read_only=True, data_only=True)
        ws = wbs[xfn][sname]
        dst = os.path.join(out_root, rel_out)
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        with open(dst, "w", encoding="utf-8", newline="") as f:
            w = csv.writer(f, delimiter="\t")
            for row in ws.iter_rows(values_only=True):
                w.writerow(["" if v is None else v for v in row])
    for wb in wbs.values():
        wb.close()
    print(f"Exported {len(SHEET_TO_TSV)} TSV tables into {out_root}")


if __name__ == "__main__":
    main()
