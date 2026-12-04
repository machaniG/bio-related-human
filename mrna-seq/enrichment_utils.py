from __future__ import annotations

import re
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import pandas as pd

try:
    import gseapy as gp
except ImportError:  # pragma: no cover - environment-specific
    gp = None


def resolve_project_root() -> Path:
    return Path(__file__).resolve().parent


def load_annotation(anno_file: str | Path, symbol_col: str = "symbol") -> pd.DataFrame:
    anno_path = Path(anno_file)
    if not anno_path.exists():
        raise FileNotFoundError(f"Annotation file not found: {anno_path}")

    anno_df = pd.read_csv(anno_path)
    if "gene_id" not in anno_df.columns:
        raise ValueError(f"Annotation file {anno_path} is missing a 'gene_id' column")
    if symbol_col not in anno_df.columns:
        raise ValueError(
            f"Annotation file {anno_path} is missing the '{symbol_col}' column"
        )

    return anno_df[["gene_id", symbol_col]].drop_duplicates(subset=["gene_id"]).set_index("gene_id")


_DIRECTION_ALIASES: Dict[str, List[str]] = {
    "up": ["up", "upregulated"],
    "down": ["down", "downregulated"],
}


def _normalize_direction(direction: str) -> str:
    """Map any accepted spelling ('up', 'upregulated', ...) to the canonical short form."""
    direction_lower = direction.lower()
    for canonical, aliases in _DIRECTION_ALIASES.items():
        if direction_lower in aliases:
            return canonical
    return direction_lower


def infer_contrast_label(deg_file: str | Path, direction: str) -> str:
    """Derive a filesystem-safe contrast label from a resolved DEG file name.

    e.g. 'treatment_shPR_vs_shGFP.up.csv' -> 'treatment_shPR_vs_shGFP'
         'mutant_shPR_vs_shGFP.down.csv'  -> 'mutant_shPR_vs_shGFP'
         'up.csv' (no contrast prefix)     -> 'default'
    """
    stem = Path(deg_file).name
    canonical = _normalize_direction(direction)
    aliases = _DIRECTION_ALIASES.get(canonical, [direction])

    for alias in aliases:
        for suffix in (f".{alias}.csv", f"_{alias}.csv", f".{alias}.tsv", f"_{alias}.tsv", f".{alias}.txt", f"_{alias}.txt"):
            if stem.endswith(suffix):
                label = stem[: -len(suffix)]
                return label if label else "default"
        if stem in {f"{alias}.csv", f"{alias}_genes.csv", f"{alias}.tsv", f"{alias}.txt"}:
            return "default"

    return Path(deg_file).stem


def resolve_deg_file(input_dir: str | Path, direction: str, contrast: Optional[str] = None) -> Path:
    """Locate the DEG file for a given direction ('up'/'down', or 'upregulated'/'downregulated').

    Supports two naming conventions:
      1. Exact: <input_dir>/up.csv, up_genes.csv, up.tsv, up.txt (and 'down' equivalents)
      2. Contrast-prefixed: <input_dir>/<any_prefix>.up.csv or <any_prefix>_up.csv
         e.g. treatment_shPR_vs_shGFP.up.csv, treatment_shPR_vs_shGFP.down.csv

    If a directory holds files from several contrasts (e.g. deseq_analysis.py saves
    "interaction", "mutant_vs_WT_shGFP", "treatment_shPR_vs_shGFP", ...), pass
    `contrast` (a substring, e.g. "treatment_shPR_vs_shGFP") to pick the right one.
    Without `contrast`, multiple matches raise an error listing the available contrasts.
    """
    input_dir = Path(input_dir)
    if not input_dir.exists():
        raise FileNotFoundError(f"Input directory not found: {input_dir}")

    canonical = _normalize_direction(direction)
    aliases = _DIRECTION_ALIASES.get(canonical, [direction])

    # 1. Exact filename matches (only meaningful when there's no contrast prefix at all)
    if not contrast:
        exact_candidates: List[Path] = []
        for alias in aliases:
            exact_candidates += [
                input_dir / f"{alias}.csv",
                input_dir / f"{alias}_genes.csv",
                input_dir / f"{alias}.tsv",
                input_dir / f"{alias}.txt",
            ]
        for candidate in exact_candidates:
            if candidate.exists():
                return candidate

    # 2. Contrast-prefixed matches, e.g. "treatment_shPR_vs_shGFP.up.csv"
    glob_patterns: List[str] = []
    for alias in aliases:
        glob_patterns += [f"*.{alias}.csv", f"*_{alias}.csv", f"*.{alias}.tsv", f"*_{alias}.tsv"]

    matches: List[Path] = []
    seen = set()
    for pattern in glob_patterns:
        for match in sorted(input_dir.glob(pattern)):
            if match not in seen:
                seen.add(match)
                matches.append(match)

    if contrast:
        matches = [m for m in matches if contrast in m.name]

    if len(matches) == 1:
        return matches[0]
    if len(matches) > 1:
        match_names = ", ".join(m.name for m in matches)
        raise FileNotFoundError(
            f"Multiple candidate DEG files found for direction '{direction}' in {input_dir}: "
            f"{match_names}. Pass --contrast '<name>' to pick one (a substring of the filename "
            f"is enough, e.g. --contrast treatment_shPR_vs_shGFP)."
        )

    if contrast:
        raise FileNotFoundError(
            f"No DEG file found for direction '{direction}' matching contrast '{contrast}' in {input_dir}."
        )
    raise FileNotFoundError(
        f"Could not find a DEG file for direction '{direction}' in {input_dir}. "
        f"Looked for exact names ({', '.join(aliases)}.csv/.tsv/.txt) and contrast-prefixed "
        f"names (*.{aliases[0]}.csv, *_{aliases[0]}.csv)."
    )


def merge_deg_with_annotation(
    deg_file: str | Path | pd.DataFrame,
    annotation_df: pd.DataFrame,
    symbol_col: str = "symbol",
) -> pd.DataFrame:
    if isinstance(deg_file, pd.DataFrame):
        deg_df = deg_file.copy()
    else:
        deg_path = Path(deg_file)
        if not deg_path.exists():
            raise FileNotFoundError(f"DEG file not found: {deg_path}")
        deg_df = pd.read_csv(deg_path)

    if "gene_id" not in deg_df.columns:
        raise ValueError(f"DEG data is missing a 'gene_id' column")

    if symbol_col in deg_df.columns:
        merged = deg_df.copy()
    else:
        annotation_to_merge = annotation_df.reset_index()
        merged = deg_df.merge(annotation_to_merge, on="gene_id", how="left")

    if symbol_col not in merged.columns:
        raise ValueError(
            f"Merged dataframe is missing '{symbol_col}'. Available columns: {list(merged.columns)}"
        )

    return merged


def get_gene_symbols(merged_df: pd.DataFrame, symbol_col: str = "symbol") -> List[str]:
    return [str(symbol) for symbol in merged_df[symbol_col].dropna().astype(str).unique().tolist() if str(symbol).strip()]


def run_enrichment(
    gene_symbols: Sequence[str],
    direction: str,
    gene_sets: Optional[Sequence[str]] = None,
    organism: str = "human",
    padj_threshold: float = 0.05,
) -> Optional[pd.DataFrame]:
    if not gene_symbols:
        return None

    if gp is None:
        raise ImportError("gseapy is not installed; enrichment could not be run.")

    enr = gp.enrichr(
        gene_list=list(gene_symbols),
        gene_sets=list(gene_sets or ["GO_Biological_Process_2025"]),
        organism=organism,
        outdir=None,
    )
    results = enr.results.copy()
    significant = results[results["Adjusted P-value"] < padj_threshold].copy()
    significant = significant.sort_values("Adjusted P-value").reset_index(drop=True)
    return significant if not significant.empty else None


def load_existing_pathway_results(
    direction: str, output_dir: str | Path, contrast_label: Optional[str] = None
) -> Optional[pd.DataFrame]:
    output_dir = Path(output_dir)
    canonical = _normalize_direction(direction)
    candidates = []
    if contrast_label:
        candidates.append(output_dir / contrast_label / canonical / "all_significant_pathways.csv")
    candidates += [
        output_dir / canonical / "all_significant_pathways.csv",
        output_dir / direction / "all_significant_pathways.csv",
        output_dir / f"{direction}_significant_GO_pathways.csv",
    ]

    repo_root = resolve_project_root()
    if canonical == "up":
        candidates.extend([
            repo_root / "Upregulated_significant_GO_pathways.csv",
            repo_root / "Upregulated_GO_pathways.csv",
        ])
    elif canonical == "down":
        candidates.extend([
            repo_root / "Downregulated_significant_GO_pathways.csv",
            repo_root / "Downregulated_GO_pathways.csv",
        ])

    for candidate in candidates:
        if candidate.exists():
            df = pd.read_csv(candidate)
            if "Term" in df.columns and "Genes" in df.columns:
                return df
    return None


def save_pathway_results(pathway_results: Optional[pd.DataFrame], output_path: str | Path) -> None:
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    if pathway_results is None:
        empty_df = pd.DataFrame(columns=["Term", "Adjusted P-value", "Genes"])
        empty_df.to_csv(output_path, index=False)
        return
    pathway_results.to_csv(output_path, index=False)


def parse_pathway_genes(raw_genes: object) -> List[str]:
    return [gene.strip() for gene in str(raw_genes).split(";") if str(gene).strip()]


def build_pathway_gene_table(
    pathway_results: pd.DataFrame,
    deg_df: pd.DataFrame,
    annotation_df: pd.DataFrame,
    direction: str = "upregulated",
    symbol_col: str = "symbol",
) -> pd.DataFrame:
    if pathway_results is None or pathway_results.empty:
        return pd.DataFrame(columns=["Term", "symbol", "log2FoldChange", "padj", "abs_log2FoldChange", "direction"])

    merged_df = merge_deg_with_annotation(deg_df, annotation_df, symbol_col=symbol_col)
    frames: List[pd.DataFrame] = []

    for _, row in pathway_results.iterrows():
        term = row.get("Term", "")
        genes = parse_pathway_genes(row.get("Genes", ""))
        if not genes:
            continue

        pathway_df = merged_df[merged_df[symbol_col].isin(genes)].copy()
        if pathway_df.empty:
            continue

        pathway_df = pathway_df[["gene_id", symbol_col, "log2FoldChange", "padj"]].copy()
        pathway_df["Term"] = term
        pathway_df["direction"] = direction
        pathway_df["abs_log2FoldChange"] = pathway_df["log2FoldChange"].abs()
        pathway_df = pathway_df.sort_values("abs_log2FoldChange", ascending=False)
        frames.append(pathway_df)

    if not frames:
        return pd.DataFrame(columns=["Term", "symbol", "log2FoldChange", "padj", "abs_log2FoldChange", "direction"])

    combined = pd.concat(frames, ignore_index=True)
    combined = combined.sort_values(["Term", "abs_log2FoldChange"], ascending=[True, False])
    return combined.reset_index(drop=True)


def save_pathway_gene_tables(
    pathway_gene_table: pd.DataFrame,
    output_path: str | Path,
    pathway_results: Optional[pd.DataFrame] = None,
) -> None:
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    pathway_gene_table.to_csv(output_path, index=False)

    if pathway_results is None or pathway_results.empty:
        return

    output_dir = output_path.parent / "per_pathway"
    output_dir.mkdir(parents=True, exist_ok=True)

    for term in sorted(pathway_gene_table["Term"].dropna().unique().tolist()):
        subset = pathway_gene_table[pathway_gene_table["Term"] == term].copy()
        safe_name = re.sub(r"[^\w\-]", "_", term)
        safe_name = re.sub(r"_+", "_", safe_name).strip("_")
        subset[["symbol", "log2FoldChange", "padj", "abs_log2FoldChange"]].to_csv(
            output_dir / f"{safe_name}_genes.csv", index=False
        )
