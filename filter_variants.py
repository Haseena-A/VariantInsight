"""
Variant Filtering Module
Filters annotated variants by consequence, frequency, quality, and pathogenicity.
"""

import sys

try:
    import pandas as pd
    import numpy as np
except ImportError as exc:
    print(f"Missing dependency: {exc}")
    sys.exit(1)

HIGH_IMPACT_CONSEQUENCES = {
    "transcript_ablation", "splice_acceptor_variant", "splice_donor_variant",
    "stop_gained", "frameshift_variant", "stop_lost", "start_lost",
    "transcript_amplification",
}
MODERATE_IMPACT_CONSEQUENCES = {
    "inframe_insertion", "inframe_deletion", "missense_variant", "protein_altering_variant",
}
LOW_IMPACT_CONSEQUENCES = {
    "splice_region_variant", "incomplete_terminal_codon_variant",
    "start_retained_variant", "stop_retained_variant", "synonymous_variant",
}


def filter_by_consequence(df, impact=None, consequence_types=None, consequence_levels=None):
    """
    Filter by impact levels or specific consequence types.

    Parameters
    ----------
    df : pd.DataFrame
    impact : list, optional         e.g. ['HIGH', 'MODERATE']
    consequence_types : list, optional  specific SO terms
    consequence_levels : list, optional alias for `impact` (backwards compat)

    Returns
    -------
    pd.DataFrame
    """
    impact = impact or consequence_levels
    filtered = df.copy()

    if impact:
        if "IMPACT" not in filtered.columns:
            print("Warning: IMPACT column not found — skipping impact filter")
        else:
            filtered = filtered[filtered["IMPACT"].isin(impact)]

    if consequence_types:
        if "Consequence" not in filtered.columns:
            print("Warning: Consequence column not found — skipping consequence filter")
        else:
            target = set(consequence_types)

            def _has(cons_str):
                if pd.isna(cons_str):
                    return False
                return bool(set(c.strip() for c in str(cons_str).split("&")) & target)

            filtered = filtered[filtered["Consequence"].apply(_has)]

    return filtered


def filter_by_frequency(df, max_af=0.01, population="gnomAD_AF", missing_as_rare=True):
    """
    Keep variants whose population AF ≤ max_af.

    Parameters
    ----------
    df : pd.DataFrame
    max_af : float
    population : str   column name
    missing_as_rare : bool  treat NaN frequency as rare

    Returns
    -------
    pd.DataFrame
    """
    if population not in df.columns:
        # Try fallback
        for col in ("AF", "gnomAD_AF", "gnomAD_AF_popmax"):
            if col in df.columns:
                population = col
                break
        else:
            print(f"Warning: Frequency column '{population}' not found — returning all variants")
            return df

    filtered = df.copy()
    filtered[population] = pd.to_numeric(filtered[population], errors="coerce")
    if missing_as_rare:
        mask = (filtered[population] <= max_af) | filtered[population].isna()
    else:
        mask = filtered[population] <= max_af
    return filtered[mask]


def filter_by_pathogenicity(
    df, sift=None, polyphen=None, cadd_threshold=None, revel_threshold=None,
    clinvar=None, require_all=False,
):
    """
    Filter by pathogenicity predictions (OR logic by default).

    Parameters
    ----------
    sift : str              'deleterious' | 'tolerated'
    polyphen : str          'probably_damaging' | 'possibly_damaging' | 'benign'
    cadd_threshold : float  minimum CADD_PHRED score
    revel_threshold : float minimum REVEL score
    clinvar : list          ClinVar significance values to keep
    require_all : bool      AND instead of OR logic

    Returns
    -------
    pd.DataFrame
    """
    masks = []

    if sift and "SIFT" in df.columns:
        masks.append(df["SIFT"].str.contains(sift, case=False, na=False))

    if polyphen and "PolyPhen" in df.columns:
        masks.append(df["PolyPhen"].str.contains(polyphen, case=False, na=False))

    if cadd_threshold is not None and "CADD_PHRED" in df.columns:
        scores = pd.to_numeric(df["CADD_PHRED"], errors="coerce")
        masks.append(scores >= cadd_threshold)

    if revel_threshold is not None and "REVEL" in df.columns:
        scores = pd.to_numeric(df["REVEL"], errors="coerce")
        masks.append(scores >= revel_threshold)

    if clinvar and "CLIN_SIG" in df.columns:
        masks.append(df["CLIN_SIG"].isin(clinvar))

    if not masks:
        return df

    combined = masks[0]
    for m in masks[1:]:
        combined = combined & m if require_all else combined | m
    return df[combined]


def filter_by_quality(df, min_qual=30, require_pass=True):
    """Filter by QUAL score and FILTER field."""
    filtered = df.copy()
    if "QUAL" in filtered.columns and min_qual is not None:
        filtered["QUAL"] = pd.to_numeric(filtered["QUAL"], errors="coerce")
        filtered = filtered[filtered["QUAL"] >= min_qual]
    if require_pass and "FILTER" in filtered.columns:
        filtered = filtered[filtered["FILTER"].isin(["PASS", "."])]
    return filtered


def filter_coding_variants(df):
    """Keep only coding + splice-site variants."""
    coding = HIGH_IMPACT_CONSEQUENCES | MODERATE_IMPACT_CONSEQUENCES | LOW_IMPACT_CONSEQUENCES
    return filter_by_consequence(df, consequence_types=list(coding))


def filter_high_confidence(df, max_af=0.01, min_cadd=20, impact_levels=None):
    """
    Combined high-confidence filter for clinical analysis:
    rare (AF < max_af) + HIGH/MODERATE impact + CADD > min_cadd.
    """
    impact_levels = impact_levels or ["HIGH", "MODERATE"]
    filtered = filter_by_consequence(df, impact=impact_levels)
    filtered = filter_by_frequency(filtered, max_af=max_af)
    if "CADD_PHRED" in filtered.columns:
        filtered = filter_by_pathogenicity(filtered, cadd_threshold=min_cadd)
    return filtered


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser(description="Filter annotated variants")
    p.add_argument("input_csv")
    p.add_argument("output_csv")
    p.add_argument("--impact", nargs="+", choices=["HIGH", "MODERATE", "LOW", "MODIFIER"])
    p.add_argument("--max-af", type=float, default=0.01)
    p.add_argument("--min-cadd", type=float)
    p.add_argument("--high-confidence", action="store_true")
    args = p.parse_args()

    df = pd.read_csv(args.input_csv)
    print(f"Loaded {len(df)} variants")

    if args.high_confidence:
        filtered = filter_high_confidence(df)
    else:
        filtered = df.copy()
        if args.impact:
            filtered = filter_by_consequence(filtered, impact=args.impact)
        filtered = filter_by_frequency(filtered, max_af=args.max_af)
        if args.min_cadd:
            filtered = filter_by_pathogenicity(filtered, cadd_threshold=args.min_cadd)

    filtered.to_csv(args.output_csv, index=False)
    print(f"Wrote {len(filtered)} filtered variants to {args.output_csv}")
