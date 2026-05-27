"""
Variant Visualization Module
Publication-quality plots using matplotlib/seaborn as the primary backend,
with plotnine + plotnine-prism as an optional higher-quality alternative.
Saves both PNG (300 DPI) and SVG for every plot.
"""

import sys
from pathlib import Path

try:
    import pandas as pd
    import numpy as np
except ImportError as exc:
    print(f"Missing dependency: {exc}")
    sys.exit(1)

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.patches as mpatches
    import seaborn as sns
    _MPL_AVAILABLE = True
except ImportError:
    _MPL_AVAILABLE = False

try:
    from plotnine import (
        ggplot, aes, geom_bar, geom_histogram, geom_vline, coord_flip,
        scale_fill_manual, scale_x_log10, labs, facet_wrap, theme, element_text, annotate,
    )
    from plotnine_prism import theme_prism
    _PLOTNINE_AVAILABLE = True
except ImportError:
    _PLOTNINE_AVAILABLE = False

if not _MPL_AVAILABLE and not _PLOTNINE_AVAILABLE:
    print("ERROR: Install matplotlib+seaborn or plotnine+plotnine-prism")
    sys.exit(1)

# ── helpers ──────────────────────────────────────────────────────────────────

IMPACT_COLORS = {
    "HIGH": "#D32F2F",
    "MODERATE": "#F57C00",
    "LOW": "#FBC02D",
    "MODIFIER": "#7CB342",
}
BLUE = "#0073C2"


def _save_plot(fig_or_plot, base_path, width=8, height=6, dpi=300):
    """
    Save a matplotlib Figure or plotnine ggplot in PNG and SVG.
    Always saves PNG. Falls back gracefully on SVG failure.
    """
    base = str(Path(base_path).with_suffix(""))
    png_path = f"{base}.png"
    svg_path = f"{base}.svg"

    # matplotlib Figure
    if hasattr(fig_or_plot, "savefig"):
        try:
            fig_or_plot.savefig(png_path, dpi=dpi, bbox_inches="tight")
            print(f"   Saved: {png_path}")
        except Exception as exc:
            print(f"   Warning: PNG save failed: {exc}")
        try:
            fig_or_plot.savefig(svg_path, bbox_inches="tight")
            print(f"   Saved: {svg_path}")
        except Exception as exc:
            print(f"   (SVG export failed: {exc})")
        plt.close(fig_or_plot)

    # plotnine ggplot
    else:
        try:
            fig_or_plot.save(png_path, width=width, height=height, dpi=dpi, format="png")
            print(f"   Saved: {png_path}")
        except Exception as exc:
            print(f"   Warning: PNG save failed: {exc}")
        try:
            fig_or_plot.save(svg_path, width=width, height=height, format="svg")
            print(f"   Saved: {svg_path}")
        except Exception as exc:
            print(f"   (SVG export failed: {exc})")


def _mpl_style():
    sns.set_theme(style="whitegrid", palette="muted")
    plt.rcParams.update({"figure.dpi": 150, "font.size": 11})


# ── plot functions ────────────────────────────────────────────────────────────

def plot_consequence_distribution(df, output_file="consequence_distribution.png", top_n=15):
    """Bar chart of variant consequence types."""
    print("Saving consequence distribution plot...")
    if "Consequence" not in df.columns:
        print("  Warning: Consequence column not found — skipping")
        return

    consequences = []
    for cons in df["Consequence"].dropna():
        consequences.extend(str(cons).split("&"))

    counts = pd.Series(consequences).value_counts().head(top_n).reset_index()
    counts.columns = ["Consequence", "Count"]
    counts = counts.sort_values("Count")

    if _PLOTNINE_AVAILABLE:
        plot = (
            ggplot(counts, aes(x="reorder(Consequence, Count)", y="Count"))
            + geom_bar(stat="identity", fill=BLUE)
            + coord_flip()
            + labs(title="Variant Consequence Distribution", x="Consequence Type", y="Count")
            + theme_prism()
            + theme(figure_size=(8, 6))
        )
        _save_plot(plot, output_file)
    else:
        _mpl_style()
        fig, ax = plt.subplots(figsize=(8, 6))
        ax.barh(counts["Consequence"], counts["Count"], color=BLUE)
        ax.set_xlabel("Number of Variants")
        ax.set_title("Variant Consequence Distribution")
        plt.tight_layout()
        _save_plot(fig, output_file)


def plot_impact_by_chromosome(df, output_file="impact_by_chromosome.png"):
    """Stacked bar chart: impact level per chromosome."""
    print("Saving impact by chromosome plot...")
    if "CHROM" not in df.columns or "IMPACT" not in df.columns:
        print("  Warning: CHROM or IMPACT column not found — skipping")
        return

    chrom_order = [str(i) for i in range(1, 23)] + ["X", "Y", "MT"]
    # Strip 'chr' prefix for sorting
    df2 = df.copy()
    df2["_chrom"] = df2["CHROM"].str.replace("chr", "", regex=False)
    grouped = df2.groupby(["_chrom", "IMPACT"]).size().unstack(fill_value=0)
    # Reindex to canonical order
    present = [c for c in chrom_order if c in grouped.index]
    grouped = grouped.reindex(present)

    if _PLOTNINE_AVAILABLE:
        plot_df = (
            df2.groupby(["_chrom", "IMPACT"]).size().reset_index(name="Count")
        )
        plot_df["_chrom"] = pd.Categorical(plot_df["_chrom"], categories=present, ordered=True)
        plot = (
            ggplot(plot_df, aes(x="_chrom", y="Count", fill="IMPACT"))
            + geom_bar(stat="identity", position="stack")
            + scale_fill_manual(values=IMPACT_COLORS)
            + labs(title="Variant Impact by Chromosome", x="Chromosome", y="Count", fill="Impact")
            + theme_prism()
            + theme(figure_size=(12, 5), axis_text_x=element_text(angle=45, hjust=1))
        )
        _save_plot(plot, output_file, width=12, height=5)
    else:
        _mpl_style()
        colors = [IMPACT_COLORS.get(i, "#999999") for i in grouped.columns]
        fig, ax = plt.subplots(figsize=(12, 5))
        bottom = np.zeros(len(grouped))
        for col, color in zip(grouped.columns, colors):
            ax.bar(range(len(grouped)), grouped[col], bottom=bottom, label=col, color=color)
            bottom += grouped[col].values
        ax.set_xticks(range(len(grouped)))
        ax.set_xticklabels(grouped.index, rotation=45, ha="right")
        ax.set_xlabel("Chromosome")
        ax.set_ylabel("Count")
        ax.set_title("Variant Impact by Chromosome")
        ax.legend(title="Impact", bbox_to_anchor=(1.01, 1))
        plt.tight_layout()
        _save_plot(fig, output_file)


def plot_pathogenicity_scores(
    df, scores=None, output_file="pathogenicity_scores.png"
):
    """Histogram of pathogenicity scores (CADD, REVEL, etc.)."""
    print("Saving pathogenicity scores plot...")
    scores = scores or ["CADD_PHRED", "REVEL"]
    plot_data = []
    for col in scores:
        if col in df.columns:
            vals = pd.to_numeric(df[col], errors="coerce").dropna()
            plot_data.extend({"Score": col, "Value": v} for v in vals)

    if not plot_data:
        print("  Warning: No valid score columns found — skipping")
        return

    score_df = pd.DataFrame(plot_data)

    if _PLOTNINE_AVAILABLE:
        plot = (
            ggplot(score_df, aes(x="Value", fill="Score"))
            + geom_histogram(bins=30, alpha=0.7, position="identity")
            + facet_wrap("~Score", scales="free")
            + labs(title="Pathogenicity Score Distributions", x="Score", y="Count")
            + theme_prism()
            + theme(figure_size=(10, 5))
        )
        _save_plot(plot, output_file, width=10, height=5)
    else:
        _mpl_style()
        score_names = score_df["Score"].unique()
        fig, axes = plt.subplots(1, len(score_names), figsize=(5 * len(score_names), 5))
        if len(score_names) == 1:
            axes = [axes]
        for ax, name in zip(axes, score_names):
            vals = score_df[score_df["Score"] == name]["Value"]
            ax.hist(vals, bins=30, color=BLUE, alpha=0.7, edgecolor="white")
            ax.set_title(name)
            ax.set_xlabel("Score")
            ax.set_ylabel("Count")
        fig.suptitle("Pathogenicity Score Distributions")
        plt.tight_layout()
        _save_plot(fig, output_file)


def plot_allele_frequency(df, population="gnomAD_AF", output_file="allele_frequency.png", log_scale=True):
    """Histogram of population allele frequencies."""
    print("Saving allele frequency plot...")
    col = population if population in df.columns else next(
        (c for c in ("AF", "gnomAD_AF") if c in df.columns), None
    )
    if col is None:
        print("  Warning: No allele frequency column found — skipping")
        return

    af = pd.to_numeric(df[col], errors="coerce").dropna()
    af = af[af > 0]
    if len(af) == 0:
        print("  Warning: No valid allele frequencies — skipping")
        return

    if _PLOTNINE_AVAILABLE:
        af_df = pd.DataFrame({"AF": af})
        plot = (
            ggplot(af_df, aes(x="AF"))
            + geom_histogram(bins=50, fill=BLUE, alpha=0.7)
            + labs(title="Allele Frequency Distribution", x="Allele Frequency", y="Count")
            + theme_prism()
            + theme(figure_size=(8, 6))
        )
        if log_scale:
            plot = plot + scale_x_log10()
        _save_plot(plot, output_file)
    else:
        _mpl_style()
        fig, ax = plt.subplots(figsize=(8, 6))
        ax.hist(af if not log_scale else np.log10(af), bins=50, color=BLUE, alpha=0.7, edgecolor="white")
        ax.set_xlabel("log10(Allele Frequency)" if log_scale else "Allele Frequency")
        ax.set_ylabel("Count")
        ax.set_title("Allele Frequency Distribution")
        plt.tight_layout()
        _save_plot(fig, output_file)


def plot_gene_burden(gene_df, top_n=20, output_file="gene_burden.png"):
    """Horizontal bar chart: top genes by variant count."""
    print("Saving gene burden plot...")
    if "N_Variants" not in gene_df.columns:
        print("  Warning: N_Variants column not found — skipping")
        return

    gene_col = "SYMBOL" if "SYMBOL" in gene_df.columns else "Gene"
    if gene_col not in gene_df.columns:
        print("  Warning: Gene column not found — skipping")
        return

    top = gene_df.nlargest(top_n, "N_Variants").copy()
    top = top.sort_values("N_Variants")

    if _PLOTNINE_AVAILABLE:
        plot = (
            ggplot(top, aes(x=f"reorder({gene_col}, N_Variants)", y="N_Variants"))
            + geom_bar(stat="identity", fill=BLUE)
            + coord_flip()
            + labs(title=f"Top {top_n} Genes by Variant Count", x="Gene", y="Count")
            + theme_prism()
            + theme(figure_size=(8, 8))
        )
        _save_plot(plot, output_file, width=8, height=8)
    else:
        _mpl_style()
        fig, ax = plt.subplots(figsize=(8, 8))
        ax.barh(top[gene_col], top["N_Variants"], color=BLUE)
        ax.set_xlabel("Number of Variants")
        ax.set_title(f"Top {top_n} Genes by Variant Count")
        plt.tight_layout()
        _save_plot(fig, output_file)


def plot_variant_quality(df, output_file="variant_quality.png"):
    """Histogram of QUAL scores with Q30 threshold line."""
    print("Saving variant quality plot...")
    if "QUAL" not in df.columns:
        print("  Warning: QUAL column not found — skipping")
        return

    qual = pd.to_numeric(df["QUAL"], errors="coerce").dropna()
    if len(qual) == 0:
        print("  Warning: No valid QUAL scores — skipping")
        return

    if _PLOTNINE_AVAILABLE:
        qual_df = pd.DataFrame({"Quality": qual})
        plot = (
            ggplot(qual_df, aes(x="Quality"))
            + geom_histogram(bins=50, fill=BLUE, alpha=0.7)
            + geom_vline(xintercept=30, linetype="dashed", color="red", size=1)
            + labs(title="Variant Quality Score Distribution", x="QUAL", y="Count")
            + theme_prism()
            + theme(figure_size=(8, 6))
        )
        _save_plot(plot, output_file)
    else:
        _mpl_style()
        fig, ax = plt.subplots(figsize=(8, 6))
        ax.hist(qual, bins=50, color=BLUE, alpha=0.7, edgecolor="white")
        ax.axvline(30, color="red", linestyle="--", linewidth=1.5, label="Q30 threshold")
        ax.set_xlabel("QUAL Score")
        ax.set_ylabel("Count")
        ax.set_title("Variant Quality Score Distribution")
        ax.legend()
        plt.tight_layout()
        _save_plot(fig, output_file)


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser(description="Plot variant distributions")
    p.add_argument("input_csv")
    p.add_argument("--output-dir", default="results")
    args = p.parse_args()

    Path(args.output_dir).mkdir(exist_ok=True)
    df = pd.read_csv(args.input_csv)
    print(f"Loaded {len(df)} variants")

    plot_consequence_distribution(df, f"{args.output_dir}/consequence_distribution.png")
    plot_impact_by_chromosome(df, f"{args.output_dir}/impact_by_chromosome.png")
    plot_pathogenicity_scores(df, output_file=f"{args.output_dir}/pathogenicity_scores.png")
    plot_allele_frequency(df, output_file=f"{args.output_dir}/allele_frequency.png")
    plot_variant_quality(df, output_file=f"{args.output_dir}/variant_quality.png")
