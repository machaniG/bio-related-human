import unittest

import pandas as pd

from enrichment_utils_original import build_pathway_gene_table


class PathwayGeneTableTests(unittest.TestCase):
    def test_build_pathway_gene_table_merges_symbols_and_sorts_by_abs_log2fc(self) -> None:
        deg_df = pd.DataFrame(
            [
                {"gene_id": "ENSG1", "log2FoldChange": -2.0, "padj": 0.01},
                {"gene_id": "ENSG2", "log2FoldChange": 3.5, "padj": 0.02},
                {"gene_id": "ENSG3", "log2FoldChange": 1.0, "padj": 0.03},
            ]
        )
        annotation_df = pd.DataFrame(
            [
                {"gene_id": "ENSG1", "symbol": "GENE_A"},
                {"gene_id": "ENSG2", "symbol": "GENE_B"},
                {"gene_id": "ENSG3", "symbol": "GENE_C"},
            ]
        )
        pathway_df = pd.DataFrame(
            [{"Term": "Cholesterol Biosynthetic Process", "Genes": "GENE_A;GENE_B"}]
        )

        result = build_pathway_gene_table(
            pathway_df,
            deg_df,
            annotation_df,
            direction="downregulated",
            symbol_col="symbol",
        )

        self.assertEqual(list(result["Term"]), ["Cholesterol Biosynthetic Process", "Cholesterol Biosynthetic Process"])
        self.assertEqual(list(result["symbol"]), ["GENE_B", "GENE_A"])
        self.assertEqual(result.iloc[0]["abs_log2FoldChange"], 3.5)
        self.assertEqual(result.iloc[1]["abs_log2FoldChange"], 2.0)


if __name__ == "__main__":
    unittest.main()
