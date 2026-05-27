#!/usr/bin/env python3
"""
Genetic Variant Annotation Pipeline — Main Workflow Runner
===========================================================

Complete 4-step workflow:
  Step 1 — Load & validate VCF
  Step 2 — Annotate variants (VEP or SNPEff; or simulated if tools absent)
  Step 3 — Filter, prioritise, visualise
  Step 4 — Export all results

Usage
-----
  # Test run with built-in example data:
  python run_pipeline.py --example

  # Real data:
  python run_pipeline.py --vcf path/to/variants.vcf.gz \
      --genome GRCh38 --tool vep --use-case clinical \
      --output-dir results
"""

import argparse
import shutil
import sys
from pathlib import Path

# Make scripts importable when run from project root
sys.path.insert(0, str(Path(__file__).parent))

import numpy as np
import pandas as pd

from scripts.validate_vcf import validate_vcf, vcf_summary_stats
from scripts.load_example_data import load_clinvar_pathogenic_sample
from scripts.select_tool import select_annotation_tool
from scripts.filter_variants import filter_by_consequence, filter_by_frequency, filter_high_confidence
from scripts.annotate_genes import annotate_gene_summary
from scripts.prioritize_variants import prioritize_variants, acmg_classify
from scripts.plot_variant_distribution import (
    plot_consequence_distribution,
    plot_impact_by_chromosome,
    plot_pathogenicity_scores,
    plot_allele_frequency,
    plot_gene_burden,
    plot_variant_quality,
)
from scripts.export_results import export_all
from scripts.test_pickle_load import test_pickle_load


def _banner(title):
    print("\n" + "=" * 70)
    print(f"  {title}")
    print("=" * 70 + "\n")


def _simulated_df():
    """Return a realistic simulated annotated DataFrame for testing without VEP/SNPEff."""
    np.random.seed(42)
    return pd.DataFrame({
        "CHROM":       ["chr17"] * 5 + ["chr13"] * 5,
        "POS":         [43044295, 43045802, 43057051, 43070927, 43091434,
                        32315474, 32319077, 32326241, 32332271, 32340271],
        "REF":         list("CAGCT") + list("GACGC"),
        "ALT":         list("TGATS") + list("TGGAT"),
        "QUAL":        [100] * 10,
        "FILTER":      ["PASS"] * 10,
        "SYMBOL":      ["BRCA1"] * 5 + ["BRCA2"] * 5,
        "Consequence": [
            "missense_variant", "stop_gained", "missense_variant",
            "frameshift_variant", "missense_variant",
            "missense_variant", "stop_gained", "frameshift_variant",
            "missense_variant", "synonymous_variant",
        ],
        "IMPACT": ["MODERATE", "HIGH", "MODERATE", "HIGH", "MODERATE",
                   "MODERATE", "HIGH", "HIGH", "MODERATE", "LOW"],
        "IMPACT_SCORE": [3, 4, 3, 4, 3, 3, 4, 4, 3, 2],
        "gnomAD_AF":   [0.0001, 0.0, 0.0005, 0.0, 0.002,
                        0.0003, 0.0, 0.0, 0.001, 0.05],
        "SIFT":        ["deleterious"] * 8 + ["tolerated"] * 2,
        "PolyPhen":    ["probably_damaging"] * 7 + ["benign"] * 3,
        "CADD_PHRED":  [25.3, 35.0, 22.1, 32.5, 24.8, 26.1, 34.2, 31.8, 23.5, 15.2],
        "REVEL":       [0.65, 0.95, 0.45, 0.89, 0.62, 0.71, 0.93, 0.88, 0.55, 0.25],
        "CLIN_SIG":    [
            "Uncertain_significance", "Pathogenic", "Uncertain_significance",
            "Pathogenic", "Uncertain_significance",
            "Likely_pathogenic", "Pathogenic", "Pathogenic",
            "Uncertain_significance", "Benign",
        ],
    })


# ── Steps ─────────────────────────────────────────────────────────────────────

def step1_load_validate(vcf_path):
    _banner("STEP 1: LOAD AND VALIDATE DATA")
    results = validate_vcf(vcf_path)

    if not results["is_valid"]:
        print("✗ VCF validation failed:")
        for e in results["errors"]:
            print(f"  ERROR: {e}")
        sys.exit(1)

    for w in results["warnings"]:
        print(f"  WARNING: {w}")

    stats = vcf_summary_stats(vcf_path)
    print(f"✓ VCF is valid: {vcf_path}")
    print(f"  Total variants : {stats['total_variants']}")
    print(f"  SNVs           : {stats['snvs']}")
    print(f"  Indels         : {stats['indels']}")
    print(f"  Chromosomes    : {', '.join(stats['chromosomes'])}")
    print(f"  PASS variants  : {stats['pass_variants']}")
    print(f"  Samples        : {'yes' if results['has_samples'] else 'no'}")
    print("\n✓ Data loaded successfully!")
    return stats


def step2_annotate(vcf_path, genome, tool, use_case, output_dir):
    _banner("STEP 2: RUN ANNOTATION")

    vep_ok   = shutil.which("vep") is not None
    snpeff_ok = shutil.which("snpEff") is not None or shutil.which("snpeff") is not None

    print(f"Requested tool : {tool}")
    print(f"VEP available  : {vep_ok}")
    print(f"SNPEff available: {snpeff_ok}")

    if tool == "vep" and vep_ok:
        from scripts.run_vep import run_vep
        from scripts.parse_vep_output import parse_vep_vcf, annotate_impact_severity
        out_vcf = Path(output_dir) / "annotated.vep.vcf.gz"
        run_vep(vcf_path, str(out_vcf), genome=genome, everything=True, fork=4)
        df = parse_vep_vcf(str(out_vcf))
        df = annotate_impact_severity(df)
        print(f"✓ VEP annotation complete ({len(df)} records)")
        return df, "vep"

    if tool == "snpeff" and snpeff_ok:
        from scripts.run_snpeff import run_snpeff_simple
        from scripts.parse_snpeff_output import parse_snpeff_vcf, annotate_impact_severity
        out_vcf = Path(output_dir) / "annotated.snpeff.vcf"
        run_snpeff_simple(vcf_path, str(out_vcf), genome=genome)
        df = parse_snpeff_vcf(str(out_vcf))
        df = annotate_impact_severity(df)
        print(f"✓ SNPEff annotation complete ({len(df)} records)")
        return df, "snpeff"

    # Simulated fallback
    print("\n⚠  No annotation tool installed — using simulated data for testing.")
    print("   Install VEP : conda install -c bioconda ensembl-vep")
    print("   Install SNPEff: conda install -c bioconda snpeff")
    df = _simulated_df()
    print(f"✓ Simulated annotation ready ({len(df)} variants)\n")
    return df, "simulated"


def step3_analyse_visualise(df, output_dir):
    _banner("STEP 3: FILTER, PRIORITISE & VISUALISE")
    out = Path(output_dir)

    # Filtering
    print("Filtering variants ...")
    high_impact = filter_by_consequence(df, impact=["HIGH", "MODERATE"])
    rare        = filter_by_frequency(df, max_af=0.01)
    high_conf   = filter_high_confidence(df)
    print(f"  HIGH/MODERATE impact : {len(high_impact)} variants")
    print(f"  Rare (AF < 0.01)     : {len(rare)} variants")
    print(f"  High confidence      : {len(high_conf)} variants")

    # Prioritisation
    print("\nPrioritising variants ...")
    df = prioritize_variants(df)
    df = acmg_classify(df, output_criteria=True)
    acmg_counts = df["ACMG_Class"].value_counts()
    print("  ACMG classification:")
    for cls, n in acmg_counts.items():
        print(f"    {cls}: {n}")

    # Gene summaries
    print("\nGenerating gene summaries ...")
    gene_df = annotate_gene_summary(df)
    if gene_df is not None:
        print(f"  {len(gene_df)} genes summarised")
    else:
        print("  Warning: no gene summary (SYMBOL/Gene column missing)")

    # Visualisations
    print("\nGenerating visualisations (PNG + SVG) ...")
    plot_consequence_distribution(df, str(out / "consequence_distribution.png"))
    plot_impact_by_chromosome(df, str(out / "impact_by_chromosome.png"))
    plot_pathogenicity_scores(df, output_file=str(out / "pathogenicity_scores.png"))
    plot_allele_frequency(df, output_file=str(out / "allele_frequency.png"))
    plot_variant_quality(df, output_file=str(out / "variant_quality.png"))
    if gene_df is not None:
        plot_gene_burden(gene_df, output_file=str(out / "gene_burden.png"))

    print("\n✓ Visualisations complete!")
    return df, gene_df


def step4_export(df, gene_df, vcf_path, tool_name, output_dir):
    _banner("STEP 4: EXPORT RESULTS")
    export_all(
        df=df,
        gene_df=gene_df,
        original_vcf=vcf_path,
        output_dir=output_dir,
        tool_name=tool_name,
    )


def step_verify(output_dir):
    _banner("VERIFICATION: PICKLE LOADING")
    pkl = Path(output_dir) / "analysis_object.pkl"
    obj = test_pickle_load(str(pkl))
    if obj is None:
        print("✗ Pickle verification failed!")
        sys.exit(1)


def print_final_summary(output_dir, df, gene_df):
    _banner("WORKFLOW COMPLETE ✓")
    out = Path(output_dir)
    files = sorted(out.glob("*"))
    print(f"Output directory: {output_dir}/\n")
    print("Generated files:")
    for f in files:
        size = f.stat().st_size
        unit = "KB" if size < 1_000_000 else "MB"
        size_str = f"{size/1024:.1f} {unit}" if size < 1_000_000 else f"{size/1e6:.1f} {unit}"
        print(f"  {f.name:<45} {size_str}")
    print()
    print(f"Variants analysed : {len(df)}")
    if gene_df is not None:
        print(f"Genes summarised  : {len(gene_df)}")
    if "ACMG_Class" in df.columns:
        print(f"ACMG Pathogenic   : {int((df['ACMG_Class']=='Pathogenic').sum())}")


# ── CLI ────────────────────────────────────────────────────────────────────────

def parse_args():
    p = argparse.ArgumentParser(
        description="Genetic Variant Annotation Pipeline",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--vcf",        help="Input VCF/VCF.GZ file")
    p.add_argument("--genome",     default="GRCh38", help="Genome assembly (e.g. GRCh38, GRCh37)")
    p.add_argument("--tool",       choices=["vep", "snpeff", "auto"], default="auto",
                   help="Annotation tool. 'auto' selects based on use case.")
    p.add_argument("--use-case",   default="clinical",
                   choices=["clinical", "population", "cancer", "research"])
    p.add_argument("--resources",  default="standard",
                   choices=["high-performance", "standard", "limited"])
    p.add_argument("--output-dir", default="results")
    p.add_argument("--example",    action="store_true",
                   help="Run with built-in example data (BRCA1/2, GRCh38)")
    p.add_argument("--no-plots",   action="store_true", help="Skip plot generation")
    p.add_argument("--acmg",       action="store_true", help="Add ACMG classification (default: on)")
    return p.parse_args()


def main():
    args = parse_args()

    # Setup output directory
    out_dir = args.output_dir
    Path(out_dir).mkdir(exist_ok=True, parents=True)

    # Resolve VCF
    if args.example or args.vcf is None:
        data = load_clinvar_pathogenic_sample()
        vcf_path = data["vcf_path"]
        print(f"Using example data: {vcf_path}")
    else:
        vcf_path = args.vcf

    # Tool selection
    tool = args.tool
    if tool == "auto":
        tool = select_annotation_tool(
            organism="human", use_case=args.use_case, resources=args.resources,
            annotation_priorities=["clinical_significance", "pathogenicity_predictions"],
        )
        print(f"Auto-selected tool: {tool}")

    # Run pipeline
    step1_load_validate(vcf_path)
    df, actual_tool = step2_annotate(vcf_path, args.genome, tool, args.use_case, out_dir)

    if not args.no_plots:
        df, gene_df = step3_analyse_visualise(df, out_dir)
    else:
        from scripts.annotate_genes import annotate_gene_summary
        from scripts.prioritize_variants import prioritize_variants, acmg_classify
        df = prioritize_variants(df)
        df = acmg_classify(df, output_criteria=True)
        gene_df = annotate_gene_summary(df)

    step4_export(df, gene_df, vcf_path, actual_tool, out_dir)
    step_verify(out_dir)
    print_final_summary(out_dir, df, gene_df)


if __name__ == "__main__":
    main()
