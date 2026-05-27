"""
Export Results Module
Exports annotated variants to CSV, Excel (multi-sheet), filtered VCF, and pickle.
"""

import pickle
import sys
from pathlib import Path

try:
    import pandas as pd
except ImportError as exc:
    print(f"Missing dependency: {exc}")
    sys.exit(1)

_XLSXWRITER_OK = True
try:
    import xlsxwriter  # noqa: F401
except ImportError:
    _XLSXWRITER_OK = False


# ── low-level exporters ───────────────────────────────────────────────────────

def export_to_csv(df, output_file, columns=None):
    """Export DataFrame (or column subset) to CSV."""
    if columns:
        cols = [c for c in columns if c in df.columns]
        df = df[cols]
    df.to_csv(output_file, index=False)
    print(f"   Exported {len(df)} variants → {output_file}")


def export_to_excel(output_file, sheets, format_columns=True, freeze_panes=(1, 2)):
    """
    Write multiple DataFrames to a multi-sheet Excel workbook.

    Parameters
    ----------
    output_file : str
    sheets : dict           {sheet_name: pd.DataFrame}
    format_columns : bool   Apply conditional formatting on IMPACT / CLIN_SIG
    freeze_panes : tuple
    """
    if not _XLSXWRITER_OK:
        print("   WARNING: xlsxwriter not installed — skipping Excel export")
        print("   Install: pip install xlsxwriter")
        return

    with pd.ExcelWriter(str(output_file), engine="xlsxwriter") as writer:
        wb = writer.book
        hdr_fmt = wb.add_format(
            {"bold": True, "bg_color": "#D9E1F2", "border": 1, "align": "center", "valign": "vcenter"}
        )
        high_fmt = wb.add_format({"bg_color": "#FFC7CE", "font_color": "#9C0006"})
        mod_fmt  = wb.add_format({"bg_color": "#FFEB9C", "font_color": "#9C6500"})
        path_fmt = wb.add_format({"bg_color": "#FFC7CE", "font_color": "#9C0006"})

        for sheet_name, df in sheets.items():
            df.to_excel(writer, sheet_name=sheet_name[:31], index=False, startrow=0)
            ws = writer.sheets[sheet_name[:31]]

            # Header formatting
            for col_num, col_name in enumerate(df.columns):
                ws.write(0, col_num, col_name, hdr_fmt)

            # Auto-fit columns (max 50)
            for col_num, col_name in enumerate(df.columns):
                col_data = df[col_name].astype(str)
                max_len = min(max(col_data.str.len().max(), len(col_name)) + 2, 50)
                ws.set_column(col_num, col_num, max_len)

            if freeze_panes:
                ws.freeze_panes(*freeze_panes)

            if format_columns and "IMPACT" in df.columns:
                ic = df.columns.get_loc("IMPACT")
                ws.conditional_format(1, ic, len(df), ic, {"type": "text", "criteria": "containing", "value": "HIGH",     "format": high_fmt})
                ws.conditional_format(1, ic, len(df), ic, {"type": "text", "criteria": "containing", "value": "MODERATE", "format": mod_fmt})

            if format_columns and "CLIN_SIG" in df.columns:
                cc = df.columns.get_loc("CLIN_SIG")
                ws.conditional_format(1, cc, len(df), cc, {"type": "text", "criteria": "containing", "value": "Pathogenic", "format": path_fmt})

    print(f"   Exported {len(sheets)} sheets → {output_file}")


def export_to_vcf(df, original_vcf, output_file, add_filter_tag=None, compress=True, index=True):
    """
    Write filtered variants back to VCF format.
    Requires cyvcf2, bgzip, and tabix.
    """
    try:
        import cyvcf2
        import subprocess
    except ImportError:
        print("   WARNING: cyvcf2 not installed — skipping VCF export")
        return

    variant_set = set(
        (str(row["CHROM"]), int(row["POS"]), str(row["REF"]), str(row["ALT"]))
        for _, row in df.iterrows()
    )

    output_path = Path(output_file)
    temp_vcf = str(output_path.with_suffix(".vcf")) if compress else str(output_file)

    vcf_in = cyvcf2.VCF(str(original_vcf))
    vcf_out = cyvcf2.Writer(temp_vcf, vcf_in)
    n_written = 0

    for variant in cyvcf2.VCF(str(original_vcf)):
        for alt in variant.ALT:
            if (variant.CHROM, variant.POS, variant.REF, alt) in variant_set:
                if add_filter_tag:
                    variant.FILTER = add_filter_tag
                vcf_out.write_record(variant)
                n_written += 1
                break

    vcf_out.close()
    vcf_in.close()

    if compress and temp_vcf != str(output_file):
        subprocess.run(["bgzip", "-f", temp_vcf], check=True)
        compressed = temp_vcf + ".gz"
        if compressed != str(output_file):
            Path(compressed).rename(output_file)

    if index and str(output_file).endswith(".gz"):
        subprocess.run(["tabix", "-p", "vcf", "-f", str(output_file)], check=True)

    print(f"   Exported {n_written} variants → {output_file}")


# ── summary report ────────────────────────────────────────────────────────────

def export_summary_report(df, gene_df, output_file):
    """Build a multi-sheet Excel summary report."""
    stats = {
        "Metric": [
            "Total Variants", "High Impact", "Moderate Impact", "Low Impact",
            "Rare Variants (AF < 0.01)", "Genes Affected", "Avg Variants / Gene",
        ],
        "Value": [
            len(df),
            int((df["IMPACT"] == "HIGH").sum()) if "IMPACT" in df.columns else 0,
            int((df["IMPACT"] == "MODERATE").sum()) if "IMPACT" in df.columns else 0,
            int((df["IMPACT"] == "LOW").sum()) if "IMPACT" in df.columns else 0,
            int((pd.to_numeric(df.get("gnomAD_AF", pd.Series(dtype=float)), errors="coerce") < 0.01).sum()),
            len(gene_df) if gene_df is not None else 0,
            round(len(df) / len(gene_df), 2) if gene_df is not None and len(gene_df) > 0 else 0,
        ],
    }
    summary_df = pd.DataFrame(stats)

    if "Consequence" in df.columns:
        cons_list = []
        for cons in df["Consequence"].dropna():
            cons_list.extend(str(cons).split("&"))
        top_cons = pd.Series(cons_list).value_counts().head(10).reset_index()
        top_cons.columns = ["Consequence", "Count"]
    else:
        top_cons = pd.DataFrame()

    sheets = {"Summary": summary_df, "Top_Consequences": top_cons}
    if gene_df is not None and len(gene_df) > 0:
        sheets["Top_Genes"] = gene_df.head(20)
    sheets["All_Variants"] = df.head(1000)

    export_to_excel(output_file, sheets, format_columns=True)
    print(f"   Summary report → {output_file}")


# ── master export ─────────────────────────────────────────────────────────────

def export_all(df, gene_df=None, original_vcf=None, output_dir="results", tool_name="vep"):
    """
    Export all results in all formats.

    Creates in output_dir:
    ├── analysis_object.pkl          (for downstream skills)
    ├── all_variants.csv
    ├── high_impact_variants.csv
    ├── moderate_impact_variants.csv
    ├── rare_variants.csv
    ├── gene_summary.csv             (if gene_df provided)
    ├── summary_report.xlsx
    └── filtered_high_impact.vcf.gz  (if original_vcf provided)
    """
    output_path = Path(output_dir)
    output_path.mkdir(exist_ok=True, parents=True)

    print("\n" + "=" * 70)
    print("EXPORTING RESULTS")
    print("=" * 70 + "\n")

    # 1. Pickle — required for downstream skills
    print("1. Saving analysis object (pickle) ...")
    analysis_obj = {
        "variants": df,
        "genes": gene_df,
        "tool": tool_name,
        "n_variants": len(df),
        "n_genes": len(gene_df) if gene_df is not None else 0,
    }
    pkl_path = output_path / "analysis_object.pkl"
    with open(pkl_path, "wb") as fh:
        pickle.dump(analysis_obj, fh)
    print(f"   Saved: {pkl_path}")
    print(f"   Load : import pickle; obj = pickle.load(open('{pkl_path}', 'rb'))")

    # 2. All variants
    print("\n2. Exporting all variants ...")
    export_to_csv(df, output_path / "all_variants.csv")

    # 3. Impact-filtered variants
    print("\n3. Exporting impact-filtered variants ...")
    if "IMPACT" in df.columns:
        high = df[df["IMPACT"] == "HIGH"]
        if len(high) > 0:
            export_to_csv(high, output_path / "high_impact_variants.csv")
        mod_plus = df[df["IMPACT"].isin(["HIGH", "MODERATE"])]
        if len(mod_plus) > 0:
            export_to_csv(mod_plus, output_path / "moderate_impact_variants.csv")

    # 4. Rare variants
    af_col = next((c for c in ("gnomAD_AF", "AF") if c in df.columns), None)
    if af_col:
        rare = df[pd.to_numeric(df[af_col], errors="coerce") < 0.01]
        if len(rare) > 0:
            export_to_csv(rare, output_path / "rare_variants.csv")
            print(f"   {len(rare)} rare variants (AF < 0.01)")

    # 5. Gene summary
    if gene_df is not None and len(gene_df) > 0:
        print("\n4. Exporting gene summary ...")
        export_to_csv(gene_df, output_path / "gene_summary.csv")

    # 6. Excel summary report
    print("\n5. Generating summary report (Excel) ...")
    export_summary_report(df, gene_df, output_path / "summary_report.xlsx")

    # 7. Filtered VCF
    if original_vcf and "IMPACT" in df.columns:
        print("\n6. Exporting filtered VCF ...")
        high = df[df["IMPACT"] == "HIGH"]
        if len(high) > 0:
            try:
                export_to_vcf(high, original_vcf, output_path / "filtered_high_impact.vcf.gz")
            except Exception as exc:
                print(f"   Warning: VCF export failed: {exc}")

    print("\n" + "=" * 70)
    print("=== Export Complete ===")
    print("=" * 70)
    print(f"\nAll results saved to: {output_dir}/")
    print(f"  analysis_object.pkl ({len(df)} variants)")
    if "IMPACT" in df.columns:
        print(f"  high_impact_variants.csv ({int((df['IMPACT']=='HIGH').sum())} variants)")
    if gene_df is not None:
        print(f"  gene_summary.csv ({len(gene_df)} genes)")
    print("  summary_report.xlsx")
    print("\n✓ Export completed successfully!\n")


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser(description="Export annotated variants")
    p.add_argument("input_csv")
    p.add_argument("--gene-summary")
    p.add_argument("--output-dir", default="results")
    p.add_argument("--excel")
    p.add_argument("--original-vcf")
    args = p.parse_args()

    df = pd.read_csv(args.input_csv)
    gene_df = pd.read_csv(args.gene_summary) if args.gene_summary else None
    export_all(df, gene_df=gene_df, original_vcf=args.original_vcf, output_dir=args.output_dir)
