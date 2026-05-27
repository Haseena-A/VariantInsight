"""
tests/test_pipeline.py
======================
Comprehensive test suite for the variant annotation pipeline.
All tests use only built-in Python + pandas/numpy — no VEP or SNPEff required.

Run:
    pytest tests/ -v
    pytest tests/ -v --tb=short
"""

import gzip
import pickle
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

# Make scripts importable
sys.path.insert(0, str(Path(__file__).parent.parent))


# ── fixtures ──────────────────────────────────────────────────────────────────

@pytest.fixture
def sample_vcf(tmp_path):
    """Write a minimal valid VCF.GZ and return its path."""
    vcf_content = (
        "##fileformat=VCFv4.2\n"
        "##reference=GRCh38\n"
        "##contig=<ID=chr17,length=83257441>\n"
        '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "chr17\t43044295\trs1\tC\tT\t100\tPASS\tDP=50\tGT\t0/1\n"
        "chr17\t43045802\trs2\tA\tG\t80\tPASS\tDP=45\tGT\t0/1\n"
        "chr17\t43057051\trs3\tG\tA\t30\t.\tDP=55\tGT\t1/1\n"
    )
    p = tmp_path / "test.vcf.gz"
    with gzip.open(p, "wt") as fh:
        fh.write(vcf_content)
    return str(p)


@pytest.fixture
def sample_df():
    """Return a realistic annotated variant DataFrame."""
    return pd.DataFrame({
        "CHROM":       ["chr17"] * 5 + ["chr13"] * 5,
        "POS":         [43044295, 43045802, 43057051, 43070927, 43091434,
                        32315474, 32319077, 32326241, 32332271, 32340271],
        "REF":         list("CAGCT") + list("GACGC"),
        "ALT":         list("TGATS") + list("TGGAT"),
        "QUAL":        [100, 100, 80, 100, 90, 100, 100, 100, 95, 50],
        "FILTER":      ["PASS"] * 9 + ["LowQual"],
        "SYMBOL":      ["BRCA1"] * 5 + ["BRCA2"] * 5,
        "Consequence": [
            "missense_variant", "stop_gained", "missense_variant",
            "frameshift_variant", "missense_variant",
            "missense_variant", "stop_gained", "frameshift_variant",
            "missense_variant", "synonymous_variant",
        ],
        "IMPACT":       ["MODERATE", "HIGH", "MODERATE", "HIGH", "MODERATE",
                         "MODERATE", "HIGH", "HIGH", "MODERATE", "LOW"],
        "IMPACT_SCORE": [3, 4, 3, 4, 3, 3, 4, 4, 3, 2],
        "gnomAD_AF":    [0.0001, 0.0, 0.0005, 0.0, 0.002,
                         0.0003, 0.0, 0.0, 0.001, 0.05],
        "CADD_PHRED":   [25.3, 35.0, 22.1, 32.5, 24.8,
                         26.1, 34.2, 31.8, 23.5, 15.2],
        "REVEL":        [0.65, 0.95, 0.45, 0.89, 0.62,
                         0.71, 0.93, 0.88, 0.55, 0.25],
        "CLIN_SIG":     [
            "Uncertain_significance", "Pathogenic", "Uncertain_significance",
            "Pathogenic", "Uncertain_significance",
            "Likely_pathogenic", "Pathogenic", "Pathogenic",
            "Uncertain_significance", "Benign",
        ],
        "SIFT":         ["deleterious"] * 8 + ["tolerated"] * 2,
        "PolyPhen":     ["probably_damaging"] * 7 + ["benign"] * 3,
    })


@pytest.fixture
def gene_df(sample_df):
    from scripts.annotate_genes import create_gene_summary
    return create_gene_summary(sample_df)


# ── 1. validate_vcf ───────────────────────────────────────────────────────────

class TestValidateVcf:
    def test_valid_vcf(self, sample_vcf):
        from scripts.validate_vcf import validate_vcf
        result = validate_vcf(sample_vcf)
        assert result["is_valid"] is True
        assert result["errors"] == []
        assert result["n_variants"] == 3

    def test_missing_file(self):
        from scripts.validate_vcf import validate_vcf
        result = validate_vcf("/does/not/exist.vcf.gz")
        assert result["is_valid"] is False
        assert len(result["errors"]) > 0

    def test_summary_stats(self, sample_vcf):
        from scripts.validate_vcf import vcf_summary_stats
        stats = vcf_summary_stats(sample_vcf)
        assert stats["total_variants"] == 3
        assert stats["snvs"] == 3
        assert stats["indels"] == 0
        assert "chr17" in stats["chromosomes"]

    def test_pass_variants(self, sample_vcf):
        from scripts.validate_vcf import vcf_summary_stats
        stats = vcf_summary_stats(sample_vcf)
        # 2 PASS + 1 '.' → both counted as PASS
        assert stats["pass_variants"] == 3

    def test_bad_vcf_no_chrom_header(self, tmp_path):
        from scripts.validate_vcf import validate_vcf
        p = tmp_path / "bad.vcf"
        p.write_text("##fileformat=VCFv4.2\nchr17\t100\t.\tA\tT\t.\t.\t.\n")
        result = validate_vcf(str(p))
        assert result["is_valid"] is False


# ── 2. load_example_data ──────────────────────────────────────────────────────

class TestLoadExampleData:
    def test_returns_dict(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        from scripts.load_example_data import load_clinvar_pathogenic_sample
        data = load_clinvar_pathogenic_sample()
        assert isinstance(data, dict)
        assert "vcf_path" in data
        assert "genome" in data
        assert "expected_results" in data

    def test_vcf_file_created(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        from scripts.load_example_data import load_clinvar_pathogenic_sample
        data = load_clinvar_pathogenic_sample()
        assert Path(data["vcf_path"]).exists()

    def test_vcf_is_valid(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        from scripts.load_example_data import load_clinvar_pathogenic_sample
        from scripts.validate_vcf import validate_vcf
        data = load_clinvar_pathogenic_sample()
        result = validate_vcf(data["vcf_path"])
        assert result["is_valid"] is True
        assert result["n_variants"] == 10


# ── 3. select_tool ────────────────────────────────────────────────────────────

class TestSelectTool:
    def test_human_clinical(self):
        from scripts.select_tool import select_annotation_tool
        t = select_annotation_tool("human", "clinical", "standard", ["clinical_significance"])
        assert t == "vep"

    def test_non_model_organism(self):
        from scripts.select_tool import select_annotation_tool
        t = select_annotation_tool("Arabidopsis", "research", "standard")
        assert t == "snpeff"

    def test_limited_resources(self):
        from scripts.select_tool import select_annotation_tool
        t = select_annotation_tool("human", "clinical", "limited")
        assert t == "snpeff"

    def test_regulatory_priority(self):
        from scripts.select_tool import select_annotation_tool
        t = select_annotation_tool("mouse", "research", "standard", ["regulatory_impacts"])
        assert t == "vep"

    def test_compare_tools_returns_dict(self):
        from scripts.select_tool import compare_tools
        result = compare_tools()
        assert "vep" in result
        assert "snpeff" in result
        assert "recommended" in result


# ── 4. filter_variants ────────────────────────────────────────────────────────

class TestFilterVariants:
    def test_filter_high_impact(self, sample_df):
        from scripts.filter_variants import filter_by_consequence
        result = filter_by_consequence(sample_df, impact=["HIGH"])
        assert all(result["IMPACT"] == "HIGH")
        assert len(result) == 4

    def test_filter_consequence_type(self, sample_df):
        from scripts.filter_variants import filter_by_consequence
        result = filter_by_consequence(sample_df, consequence_types=["stop_gained"])
        assert len(result) == 2
        assert all("stop_gained" in str(c) for c in result["Consequence"])

    def test_filter_frequency_rare(self, sample_df):
        from scripts.filter_variants import filter_by_frequency
        result = filter_by_frequency(sample_df, max_af=0.01)
        afs = pd.to_numeric(result["gnomAD_AF"], errors="coerce")
        assert (afs <= 0.01).all() or afs.isna().any()

    def test_filter_frequency_excludes_common(self, sample_df):
        from scripts.filter_variants import filter_by_frequency
        before = len(sample_df)
        result = filter_by_frequency(sample_df, max_af=0.01)
        # row with AF=0.05 should be excluded
        assert len(result) < before

    def test_filter_by_cadd(self, sample_df):
        from scripts.filter_variants import filter_by_pathogenicity
        result = filter_by_pathogenicity(sample_df, cadd_threshold=30)
        cadd_vals = pd.to_numeric(result["CADD_PHRED"], errors="coerce")
        assert (cadd_vals >= 30).all()

    def test_filter_by_quality(self, sample_df):
        from scripts.filter_variants import filter_by_quality
        result = filter_by_quality(sample_df, min_qual=90, require_pass=True)
        quals = pd.to_numeric(result["QUAL"], errors="coerce")
        assert (quals >= 90).all()
        assert all(f in ("PASS", ".") for f in result["FILTER"])

    def test_filter_high_confidence(self, sample_df):
        from scripts.filter_variants import filter_high_confidence
        result = filter_high_confidence(sample_df)
        assert len(result) > 0
        assert all(result["IMPACT"].isin(["HIGH", "MODERATE"]))

    def test_missing_column_graceful(self, sample_df):
        from scripts.filter_variants import filter_by_frequency
        df_no_af = sample_df.drop(columns=["gnomAD_AF"])
        result = filter_by_frequency(df_no_af, max_af=0.01)
        assert len(result) == len(df_no_af)   # returns unchanged


# ── 5. annotate_genes ─────────────────────────────────────────────────────────

class TestAnnotateGenes:
    def test_gene_summary_shape(self, sample_df):
        from scripts.annotate_genes import create_gene_summary
        gs = create_gene_summary(sample_df)
        assert "SYMBOL" in gs.columns
        assert len(gs) == 2   # BRCA1, BRCA2

    def test_variant_counts(self, sample_df):
        from scripts.annotate_genes import create_gene_summary
        gs = create_gene_summary(sample_df)
        gs = gs.set_index("SYMBOL")
        assert gs.loc["BRCA1", "N_Variants"] == 5
        assert gs.loc["BRCA2", "N_Variants"] == 5

    def test_impact_counts(self, sample_df):
        from scripts.annotate_genes import create_gene_summary
        gs = create_gene_summary(sample_df)
        gs = gs.set_index("SYMBOL")
        assert gs.loc["BRCA1", "N_HIGH_Impact"] == 2   # stop_gained + frameshift

    def test_aggregate_scores(self, sample_df):
        from scripts.annotate_genes import create_gene_summary
        gs = create_gene_summary(sample_df, aggregate_scores=["CADD_PHRED"])
        assert "Max_CADD_PHRED" in gs.columns

    def test_annotate_gene_summary_wrapper(self, sample_df):
        from scripts.annotate_genes import annotate_gene_summary
        gs = annotate_gene_summary(sample_df)
        assert gs is not None
        assert len(gs) == 2

    def test_missing_gene_column_returns_none(self, sample_df):
        from scripts.annotate_genes import annotate_gene_summary
        df_no_sym = sample_df.drop(columns=["SYMBOL"])
        gs = annotate_gene_summary(df_no_sym)
        assert gs is None

    def test_gene_burden(self, sample_df):
        from scripts.annotate_genes import calculate_gene_burden
        burden = calculate_gene_burden(sample_df)
        assert "Variant_Count" in burden.columns
        assert burden["Variant_Count"].sum() == 10


# ── 6. prioritize_variants ────────────────────────────────────────────────────

class TestPrioritizeVariants:
    def test_priority_score_added(self, sample_df):
        from scripts.prioritize_variants import prioritize_variants
        result = prioritize_variants(sample_df)
        assert "Priority_Score" in result.columns

    def test_scores_in_range(self, sample_df):
        from scripts.prioritize_variants import prioritize_variants
        result = prioritize_variants(sample_df)
        assert (result["Priority_Score"] >= 0).all()
        assert (result["Priority_Score"] <= 1).all()

    def test_sorted_descending(self, sample_df):
        from scripts.prioritize_variants import prioritize_variants
        result = prioritize_variants(sample_df)
        scores = result["Priority_Score"].tolist()
        assert scores == sorted(scores, reverse=True)

    def test_acmg_classify(self, sample_df):
        from scripts.prioritize_variants import acmg_classify
        result = acmg_classify(sample_df)
        assert "ACMG_Class" in result.columns
        valid_classes = {
            "Pathogenic", "Likely_pathogenic", "Uncertain_significance",
            "Likely_benign", "Benign",
        }
        assert set(result["ACMG_Class"].unique()).issubset(valid_classes)

    def test_acmg_pathogenic_identified(self, sample_df):
        from scripts.prioritize_variants import acmg_classify
        result = acmg_classify(sample_df)
        path_rows = result[result["ACMG_Class"] == "Pathogenic"]
        assert len(path_rows) > 0

    def test_acmg_criteria_column(self, sample_df):
        from scripts.prioritize_variants import acmg_classify
        result = acmg_classify(sample_df, output_criteria=True)
        assert "ACMG_Class_Criteria" in result.columns

    def test_custom_criteria(self, sample_df):
        from scripts.prioritize_variants import prioritize_variants
        criteria = [("IMPACT", "consequence_severity")]
        result = prioritize_variants(sample_df, criteria=criteria, weights=[1.0])
        assert "Priority_Score" in result.columns


# ── 7. export_results ─────────────────────────────────────────────────────────

class TestExportResults:
    def test_export_to_csv(self, sample_df, tmp_path):
        from scripts.export_results import export_to_csv
        out = tmp_path / "out.csv"
        export_to_csv(sample_df, out)
        loaded = pd.read_csv(out)
        assert len(loaded) == len(sample_df)

    def test_export_to_csv_column_subset(self, sample_df, tmp_path):
        from scripts.export_results import export_to_csv
        out = tmp_path / "out.csv"
        export_to_csv(sample_df, out, columns=["CHROM", "POS", "IMPACT"])
        loaded = pd.read_csv(out)
        assert list(loaded.columns) == ["CHROM", "POS", "IMPACT"]

    def test_export_all_creates_files(self, sample_df, gene_df, tmp_path):
        from scripts.export_results import export_all
        export_all(df=sample_df, gene_df=gene_df, output_dir=str(tmp_path))
        assert (tmp_path / "analysis_object.pkl").exists()
        assert (tmp_path / "all_variants.csv").exists()
        assert (tmp_path / "high_impact_variants.csv").exists()
        assert (tmp_path / "gene_summary.csv").exists()

    def test_pickle_contents(self, sample_df, gene_df, tmp_path):
        from scripts.export_results import export_all
        export_all(df=sample_df, gene_df=gene_df, output_dir=str(tmp_path))
        pkl_path = tmp_path / "analysis_object.pkl"
        with open(pkl_path, "rb") as fh:
            obj = pickle.load(fh)
        assert "variants" in obj
        assert "genes" in obj
        assert "n_variants" in obj
        assert obj["n_variants"] == len(sample_df)

    def test_export_all_no_gene_df(self, sample_df, tmp_path):
        from scripts.export_results import export_all
        export_all(df=sample_df, gene_df=None, output_dir=str(tmp_path))
        assert (tmp_path / "all_variants.csv").exists()


# ── 8. test_pickle_load ───────────────────────────────────────────────────────

class TestPickleLoad:
    def test_load_valid_pickle(self, sample_df, gene_df, tmp_path):
        from scripts.export_results import export_all
        from scripts.test_pickle_load import test_pickle_load
        export_all(df=sample_df, gene_df=gene_df, output_dir=str(tmp_path))
        pkl = str(tmp_path / "analysis_object.pkl")
        obj = test_pickle_load(pkl)
        assert obj is not None
        assert isinstance(obj, dict)

    def test_missing_pickle_returns_none(self, tmp_path):
        from scripts.test_pickle_load import test_pickle_load
        obj = test_pickle_load(str(tmp_path / "nonexistent.pkl"))
        assert obj is None


# ── 9. plot_variant_distribution ─────────────────────────────────────────────

class TestPlots:
    """Tests verify plots save without exceptions; image content not validated."""

    def test_consequence_distribution(self, sample_df, tmp_path):
        from scripts.plot_variant_distribution import plot_consequence_distribution
        out = str(tmp_path / "cons.png")
        plot_consequence_distribution(sample_df, out)
        assert Path(tmp_path / "cons.png").exists() or Path(tmp_path / "cons.svg").exists()

    def test_impact_by_chromosome(self, sample_df, tmp_path):
        from scripts.plot_variant_distribution import plot_impact_by_chromosome
        out = str(tmp_path / "impact.png")
        plot_impact_by_chromosome(sample_df, out)
        assert Path(tmp_path / "impact.png").exists() or Path(tmp_path / "impact.svg").exists()

    def test_pathogenicity_scores(self, sample_df, tmp_path):
        from scripts.plot_variant_distribution import plot_pathogenicity_scores
        out = str(tmp_path / "scores.png")
        plot_pathogenicity_scores(sample_df, output_file=out)
        assert Path(tmp_path / "scores.png").exists() or Path(tmp_path / "scores.svg").exists()

    def test_allele_frequency(self, sample_df, tmp_path):
        from scripts.plot_variant_distribution import plot_allele_frequency
        out = str(tmp_path / "af.png")
        plot_allele_frequency(sample_df, output_file=out)
        assert Path(tmp_path / "af.png").exists() or Path(tmp_path / "af.svg").exists()

    def test_gene_burden(self, gene_df, tmp_path):
        from scripts.plot_variant_distribution import plot_gene_burden
        out = str(tmp_path / "burden.png")
        plot_gene_burden(gene_df, output_file=out)
        assert Path(tmp_path / "burden.png").exists() or Path(tmp_path / "burden.svg").exists()

    def test_variant_quality(self, sample_df, tmp_path):
        from scripts.plot_variant_distribution import plot_variant_quality
        out = str(tmp_path / "qual.png")
        plot_variant_quality(sample_df, output_file=out)
        assert Path(tmp_path / "qual.png").exists() or Path(tmp_path / "qual.svg").exists()

    def test_missing_column_no_crash(self, sample_df, tmp_path):
        from scripts.plot_variant_distribution import plot_allele_frequency
        df_no_af = sample_df.drop(columns=["gnomAD_AF"])
        # Should print warning and return, not raise
        plot_allele_frequency(df_no_af, output_file=str(tmp_path / "af2.png"))


# ── 10. end-to-end simulated pipeline ────────────────────────────────────────

class TestEndToEnd:
    def test_full_pipeline_example(self, tmp_path, monkeypatch):
        """Run the entire pipeline (simulated annotation) and check outputs."""
        monkeypatch.chdir(tmp_path)
        sys.argv = ["run_pipeline.py", "--example", f"--output-dir={tmp_path}/results"]

        import importlib
        import run_pipeline as rp
        importlib.reload(rp)

        from scripts.load_example_data import load_clinvar_pathogenic_sample

        # Step 1
        data = load_clinvar_pathogenic_sample()
        vcf_path = data["vcf_path"]
        rp.step1_load_validate(vcf_path)

        # Step 2 — force simulated
        df = rp._simulated_df()
        tool = "simulated"

        # Step 3
        out_dir = tmp_path / "results"
        out_dir.mkdir()
        df, gene_df = rp.step3_analyse_visualise(df, str(out_dir))

        # Step 4
        rp.step4_export(df, gene_df, vcf_path, tool, str(out_dir))

        # Verify
        assert (out_dir / "analysis_object.pkl").exists()
        assert (out_dir / "all_variants.csv").exists()
        assert (out_dir / "gene_summary.csv").exists()
        assert (out_dir / "summary_report.xlsx").exists()

    def test_simulated_df_structure(self):
        import importlib
        import run_pipeline as rp
        importlib.reload(rp)
        df = rp._simulated_df()
        required_cols = ["CHROM", "POS", "REF", "ALT", "SYMBOL", "Consequence", "IMPACT"]
        for col in required_cols:
            assert col in df.columns, f"Missing column: {col}"
        assert len(df) == 10

    def test_acmg_on_simulated(self):
        import importlib
        import run_pipeline as rp
        importlib.reload(rp)
        from scripts.prioritize_variants import acmg_classify, prioritize_variants
        df = rp._simulated_df()
        df = prioritize_variants(df)
        df = acmg_classify(df, output_criteria=True)
        assert "ACMG_Class" in df.columns
        assert "Priority_Score" in df.columns
        # Known pathogenic variants should be classified
        path = df[df["CLIN_SIG"] == "Pathogenic"]
        assert len(path) > 0
