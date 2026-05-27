"""
Gene-Level Annotation Module
Creates gene-level summaries from variant DataFrames.
"""

import sys
from collections import defaultdict

try:
    import pandas as pd
    import numpy as np
except ImportError as exc:
    print(f"Missing dependency: {exc}")
    sys.exit(1)


def create_gene_summary(
    df,
    group_by="SYMBOL",
    count_variants=True,
    count_by_consequence=True,
    count_by_impact=True,
    include_most_severe=True,
    aggregate_scores=None,
    aggregation="max",
):
    """
    Create gene-level summary from variant annotations.

    Parameters
    ----------
    df : pd.DataFrame
    group_by : str              Column to group by (default: 'SYMBOL')
    count_variants : bool
    count_by_consequence : bool
    count_by_impact : bool
    include_most_severe : bool
    aggregate_scores : list     Score columns to aggregate (e.g. ['CADD_PHRED', 'REVEL'])
    aggregation : str           'max' | 'mean' | 'median'

    Returns
    -------
    pd.DataFrame
    """
    if group_by not in df.columns:
        raise ValueError(f"Column '{group_by}' not found in DataFrame")

    df_genes = df[df[group_by].notna()].copy()
    summary_data = {}

    for gene, gene_df in df_genes.groupby(group_by):
        gs = {}

        if count_variants:
            gs["N_Variants"] = len(gene_df)

        if count_by_impact and "IMPACT" in gene_df.columns:
            for level in ("HIGH", "MODERATE", "LOW", "MODIFIER"):
                gs[f"N_{level}_Impact"] = int((gene_df["IMPACT"] == level).sum())

        if count_by_consequence and "Consequence" in gene_df.columns:
            cons_counts = gene_df["Consequence"].value_counts()
            for cons, count in cons_counts.items():
                if pd.notna(cons):
                    key = str(cons).split("&")[0]
                    gs[f"N_{key}"] = int(count)

        if include_most_severe:
            if "IMPACT_SCORE" in gene_df.columns:
                idx = gene_df["IMPACT_SCORE"].idxmax()
            else:
                idx = gene_df.index[0]
            row = gene_df.loc[idx]
            for col in ("Consequence", "IMPACT", "HGVSp", "HGVS.p"):
                if col in row:
                    gs[f"Most_Severe_{col}"] = row[col]

        if aggregate_scores:
            for col in aggregate_scores:
                if col in gene_df.columns:
                    vals = pd.to_numeric(gene_df[col], errors="coerce").dropna()
                    if len(vals) > 0:
                        if aggregation == "max":
                            gs[f"Max_{col}"] = float(vals.max())
                        elif aggregation == "mean":
                            gs[f"Mean_{col}"] = float(vals.mean())
                        elif aggregation == "median":
                            gs[f"Median_{col}"] = float(vals.median())

        # Variant list (first 10)
        var_ids = []
        for _, row in gene_df.iterrows():
            if all(c in gene_df.columns for c in ("CHROM", "POS", "REF", "ALT")):
                var_ids.append(f"{row['CHROM']}:{row['POS']}:{row['REF']}>{row['ALT']}")
        gs["Variant_List"] = ";".join(var_ids[:10])

        summary_data[gene] = gs

    summary_df = pd.DataFrame.from_dict(summary_data, orient="index")
    summary_df.index.name = group_by
    summary_df = summary_df.reset_index()

    if "N_Variants" in summary_df.columns:
        summary_df = summary_df.sort_values("N_Variants", ascending=False)

    return summary_df


def annotate_gene_summary(df, group_by="SYMBOL", aggregate_scores=None):
    """
    Convenience wrapper around create_gene_summary.
    Returns None if no gene column is available.
    """
    col = group_by if group_by in df.columns else ("Gene" if "Gene" in df.columns else None)
    if col is None:
        print("Warning: No gene column found (SYMBOL or Gene) — skipping gene summary")
        return None
    return create_gene_summary(df, group_by=col, aggregate_scores=aggregate_scores)


def annotate_gene_sets(df, gene_sets):
    """
    Add boolean columns indicating gene-set membership.

    Parameters
    ----------
    df : pd.DataFrame    Gene summary DataFrame
    gene_sets : dict     {set_name: list_or_filepath}

    Returns
    -------
    pd.DataFrame
    """
    annotated = df.copy()
    for set_name, source in gene_sets.items():
        if isinstance(source, str):
            with open(source) as fh:
                genes = set(line.strip() for line in fh if line.strip())
        elif isinstance(source, (list, set)):
            genes = set(source)
        else:
            print(f"Warning: Invalid gene set format for '{set_name}'")
            continue
        gene_col = "SYMBOL" if "SYMBOL" in annotated.columns else "Gene"
        if gene_col in annotated.columns:
            annotated[f"In_{set_name}"] = annotated[gene_col].isin(genes)
    return annotated


def calculate_gene_burden(df, normalize_by_length=False, gene_lengths=None):
    """
    Count variant burden per gene, optionally normalised by gene length.

    Parameters
    ----------
    df : pd.DataFrame
    normalize_by_length : bool
    gene_lengths : dict or str   {gene: length} or path to TSV (gene\\tlength)

    Returns
    -------
    pd.DataFrame
    """
    gene_col = "SYMBOL" if "SYMBOL" in df.columns else "Gene"
    if gene_col not in df.columns:
        raise ValueError("No gene column found (SYMBOL or Gene)")

    burden = df.groupby(gene_col).size().reset_index(name="Variant_Count")

    if normalize_by_length and gene_lengths:
        if isinstance(gene_lengths, str):
            length_df = pd.read_csv(gene_lengths, sep="\t", names=["gene", "length"])
            gene_lengths = dict(zip(length_df["gene"], length_df["length"]))
        burden["Gene_Length"] = burden[gene_col].map(gene_lengths)
        burden["Normalized_Burden"] = (
            burden["Variant_Count"] / burden["Gene_Length"] * 1000
        )

    return burden.sort_values("Variant_Count", ascending=False)


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser(description="Create gene-level summary")
    p.add_argument("input_csv")
    p.add_argument("output_csv")
    p.add_argument("--aggregate-scores", nargs="+")
    args = p.parse_args()

    df = pd.read_csv(args.input_csv)
    print(f"Loaded {len(df)} variants")
    gs = create_gene_summary(df, aggregate_scores=args.aggregate_scores)
    gs.to_csv(args.output_csv, index=False)
    print(f"Wrote {len(gs)} gene summaries to {args.output_csv}")
