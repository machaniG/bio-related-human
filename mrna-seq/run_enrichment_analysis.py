#!/usr/bin/env python3
"""Run enrichment analysis for upregulated and downregulated genes and save pathway results."""

from __future__ import annotations

import argparse
from pathlib import Path

from enrichment_utils import (
    infer_contrast_label,
    load_annotation,
    load_existing_pathway_results,
    merge_deg_with_annotation,
    resolve_deg_file,
    run_enrichment,
    save_pathway_results,
    get_gene_symbols,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Run enrichment analysis and save enriched pathways")
    parser.add_argument("--input-dir", default="deseq_results", help="Directory containing DEG CSV files")
    parser.add_argument(
        "--contrast",
        default=None,
        help=(
            "Substring identifying which contrast to use when --input-dir holds multiple "
            "(e.g. 'treatment_shPR_vs_shGFP'). Required if the folder has more than one contrast."
        ),
    )
    parser.add_argument("--annotation", default="gene_annotation_mapping.csv", help="Annotation CSV with gene_id and symbol")
    parser.add_argument("--output-dir", default="GO_results", help="Directory for pathway outputs")
    parser.add_argument("--padj-threshold", type=float, default=0.05)
    parser.add_argument("--gene-sets", nargs="+", default=["GO_Biological_Process_2025"])
    parser.add_argument("--organism", default="human")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    repo_root = Path(__file__).resolve().parent
    annotation_df = load_annotation(Path(args.annotation))

    for direction in ["up", "down"]:
        deg_file = resolve_deg_file(Path(args.input_dir), direction, contrast=args.contrast)
        contrast_label = args.contrast or infer_contrast_label(deg_file, direction)
        merged_df = merge_deg_with_annotation(deg_file, annotation_df)
        gene_symbols = get_gene_symbols(merged_df)
        try:
            pathway_results = run_enrichment(
                gene_symbols,
                direction,
                gene_sets=args.gene_sets,
                organism=args.organism,
                padj_threshold=args.padj_threshold,
            )
        except ImportError:
            pathway_results = load_existing_pathway_results(
                direction, repo_root / args.output_dir, contrast_label=contrast_label
            )

        if pathway_results is None:
            pathway_results = load_existing_pathway_results(
                direction, repo_root / args.output_dir, contrast_label=contrast_label
            )

        output_path = Path(args.output_dir) / contrast_label / direction / "all_significant_pathways.csv"
        save_pathway_results(pathway_results, output_path)
        print(f"Saved {contrast_label}/{direction} enrichment results to {output_path}")


if __name__ == "__main__":
    main()
