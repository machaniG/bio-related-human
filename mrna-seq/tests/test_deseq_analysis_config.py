from pathlib import Path
import sys
import types


def test_default_counts_path_exists():
    repo_root = Path(__file__).resolve().parents[1]
    sys.path.insert(0, str(repo_root))

    pydeseq2_module = types.ModuleType("pydeseq2")
    pydeseq2_dds_module = types.ModuleType("pydeseq2.dds")

    class DummyDeseqDataSet:
        pass

    pydeseq2_dds_module.DeseqDataSet = DummyDeseqDataSet
    sys.modules["pydeseq2"] = pydeseq2_module
    sys.modules["pydeseq2.dds"] = pydeseq2_dds_module

    import deseq_analysis

    counts_path = (repo_root / deseq_analysis.CONFIG.counts_file).resolve()
    assert counts_path.exists(), f"Expected counts file at {counts_path}"
