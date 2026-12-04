#!/usr/bin/env python3
"""Load pathway results and merge them with log2 fold change and gene symbols for downstream interpretation."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from enrichment_utils import (
    build_pathway_gene_table,
    infer_contrast_label,
    load_annotation,
    load_existing_pathway_results,
    merge_deg_with_annotation,
    resolve_deg_file,
    save_pathway_gene_tables,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Merge pathway results with DESeq log2 fold changes")
    parser.add_argument("--input-dir", default="deseq2_results", help="Directory containing DEG CSV files")
    parser.add_argument(
        "--contrast",
        default=None,
        help=(
            "Substring identifying which contrast to use when --input-dir holds multiple "
            "(e.g. 'treatment_shPR_vs_shGFP'). Required if the folder has more than one contrast."
        ),
    )
    parser.add_argument("--annotation", default="gene_annotation_mapping.csv", help="Annotation CSV with gene_id and symbol")
    parser.add_argument("--pathway-results-dir", default="ora_results", help="Directory with saved pathway results")
    parser.add_argument("--output", default="ora_results/pathway_gene_table.csv", help="Merged output CSV")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    repo_root = Path(__file__).resolve().parent
    annotation_df = load_annotation(Path(args.annotation))

    frames = []
    labels = {"up": "upregulated", "down": "downregulated"}
    contrast_label = None
    for direction in ["up", "down"]:
        deg_file = resolve_deg_file(Path(args.input_dir), direction, contrast=args.contrast)
        contrast_label = args.contrast or infer_contrast_label(deg_file, direction)
        pathway_results = load_existing_pathway_results(
            direction, repo_root / args.pathway_results_dir, contrast_label=contrast_label
        )
        if pathway_results is None or pathway_results.empty:
            continue

        deg_df = merge_deg_with_annotation(deg_file, annotation_df)
        table = build_pathway_gene_table(pathway_results, deg_df, annotation_df, direction=labels[direction])
        if not table.empty:
            frames.append(table)

    output_path = Path(args.output)
    if args.output == "ora_results/pathway_gene_table.csv" and contrast_label:
        # user didn't override --output; namespace the default by contrast too
        output_path = Path(args.pathway_results_dir) / contrast_label / "pathway_gene_table.csv"

    if frames:
        combined = pd.concat(frames, ignore_index=True)
        combined = combined.sort_values(["Term", "abs_log2FoldChange"], ascending=[True, False])
        combined.reset_index(drop=True).to_csv(output_path, index=False)
        save_pathway_gene_tables(combined, output_path, pathway_results=None)
        print(f"Saved merged pathway-gene table to {output_path}")
    else:
        print("No pathway-gene rows were produced.")


if __name__ == "__main__":
    main()
