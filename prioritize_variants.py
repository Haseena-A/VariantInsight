"""
Variant Prioritization Module
Scores and classifies variants by pathogenicity using weighted criteria
and a simplified ACMG/AMP implementation.
"""

import sys

try:
    import pandas as pd
    import numpy as np
except ImportError as exc:
    print(f"Missing dependency: {exc}")
    sys.exit(1)


def prioritize_variants(df, criteria=None, weights=None, output_column="Priority_Score"):
    """
    Score each variant with a weighted combination of pathogenicity criteria.

    Parameters
    ----------
    df : pd.DataFrame
    criteria : list of (column, criterion_type) tuples
        criterion_type ∈ {'clinical_significance','consequence_severity',
                          'pathogenicity_score','allele_frequency','loss_of_function'}
    weights : list of float   (must sum ≈ 1.0)
    output_column : str

    Returns
    -------
    pd.DataFrame  (with Priority_Score column, sorted descending)
    """
    if criteria is None:
        criteria = [
            ("CLIN_SIG", "clinical_significance"),
            ("IMPACT", "consequence_severity"),
            ("CADD_PHRED", "pathogenicity_score"),
            ("gnomAD_AF", "allele_frequency"),
        ]
        # Only keep criteria whose columns exist
        criteria = [(col, ct) for col, ct in criteria if col in df.columns]

    if weights is None:
        weights = [1.0 / len(criteria)] * len(criteria)

    if len(criteria) != len(weights):
        raise ValueError("len(criteria) must equal len(weights)")

    total = sum(weights)
    if not np.isclose(total, 1.0):
        weights = [w / total for w in weights]

    _scorers = {
        "clinical_significance": _score_clinical_significance,
        "consequence_severity": _score_consequence_severity,
        "pathogenicity_score": _score_pathogenicity,
        "allele_frequency": _score_allele_frequency,
        "loss_of_function": _score_lof,
    }

    scores = []
    for (col, ctype), weight in zip(criteria, weights):
        if col not in df.columns:
            continue
        fn = _scorers.get(ctype)
        if fn is None:
            print(f"Warning: Unknown criterion type '{ctype}'")
            continue
        scores.append(fn(df[col]) * weight)

    df = df.copy()
    df[output_column] = sum(scores) if scores else 0.0
    return df.sort_values(output_column, ascending=False)


def _score_clinical_significance(series):
    mapping = {
        "Pathogenic": 1.0,
        "Likely_pathogenic": 0.8,
        "Pathogenic/Likely_pathogenic": 1.0,
        "Uncertain_significance": 0.3,
        "Likely_benign": 0.1,
        "Benign": 0.0,
        "Benign/Likely_benign": 0.0,
    }

    def _map(val):
        if pd.isna(val):
            return 0.5
        s = str(val)
        for k, v in mapping.items():
            if k.lower() in s.lower():
                return v
        return 0.5

    return series.apply(_map)


def _score_consequence_severity(series):
    return series.map({"HIGH": 1.0, "MODERATE": 0.7, "LOW": 0.3, "MODIFIER": 0.1}).fillna(0.5)


def _score_pathogenicity(series):
    """Normalise CADD-like score (10→0, 40→1)."""
    num = pd.to_numeric(series, errors="coerce")
    return ((num - 10) / 30).clip(0, 1).fillna(0.5)


def _score_allele_frequency(series):
    """Rarer = higher score. AF < 0.001 → 1.0, AF > 0.01 → 0.0."""
    num = pd.to_numeric(series, errors="coerce")
    return (1.0 - num / 0.01).clip(0, 1).fillna(1.0)


def _score_lof(series):
    return series.apply(lambda x: 1.0 if pd.notna(x) and x else 0.0)


def acmg_classify(df, classify_column="ACMG_Class", output_criteria=False):
    """
    Classify variants using a simplified ACMG/AMP rule set.

    NOTE: For clinical use, manual expert review and full ACMG criteria
    application is required. This implementation is for research triage only.

    Parameters
    ----------
    df : pd.DataFrame
    classify_column : str
    output_criteria : bool   Add column listing which criteria were met

    Returns
    -------
    pd.DataFrame
    """
    classifications = []
    criteria_met_list = []

    for _, row in df.iterrows():
        criteria = []
        path_score = 0
        benign_score = 0

        # PVS1 — LOF in gene where LOF is disease mechanism
        if row.get("IMPACT") == "HIGH":
            lof_terms = ("stop_gained", "frameshift", "splice_acceptor", "splice_donor")
            if any(t in str(row.get("Consequence", "")) for t in lof_terms):
                path_score += 8
                criteria.append("PVS1")

        # PS1 — Same AA change as established pathogenic
        if "Pathogenic" in str(row.get("CLIN_SIG", "")):
            path_score += 4
            criteria.append("PS1")

        # PM1 — In mutational hotspot / critical domain
        if row.get("IMPACT") in ("HIGH", "MODERATE"):
            path_score += 2
            criteria.append("PM1")

        # PM2 — Absent or very low in population databases
        gnomad = pd.to_numeric(row.get("gnomAD_AF"), errors="coerce")
        if pd.isna(gnomad) or gnomad < 0.0001:
            path_score += 2
            criteria.append("PM2")

        # PP3 — Computational evidence supports pathogenicity
        cadd = pd.to_numeric(row.get("CADD_PHRED"), errors="coerce")
        revel = pd.to_numeric(row.get("REVEL"), errors="coerce")
        if (pd.notna(cadd) and cadd > 20) or (pd.notna(revel) and revel > 0.5):
            path_score += 1
            criteria.append("PP3")

        # BA1 — AF > 5% (stand-alone benign)
        if pd.notna(gnomad) and gnomad > 0.05:
            benign_score += 8
            criteria.append("BA1")

        # BS1 — AF > 1% (strong benign)
        elif pd.notna(gnomad) and gnomad > 0.01:
            benign_score += 4
            criteria.append("BS1")

        # BP4 — Synonymous / modifier
        if row.get("IMPACT") == "MODIFIER" or row.get("Consequence") == "synonymous_variant":
            benign_score += 1
            criteria.append("BP4")

        # Classification
        if path_score >= 10 or ("PVS1" in criteria and path_score >= 6):
            cls = "Pathogenic"
        elif path_score >= 6:
            cls = "Likely_pathogenic"
        elif benign_score >= 8:
            cls = "Benign"
        elif benign_score >= 4:
            cls = "Likely_benign"
        else:
            cls = "Uncertain_significance"

        classifications.append(cls)
        criteria_met_list.append(",".join(criteria) if criteria else "")

    df = df.copy()
    df[classify_column] = classifications
    if output_criteria:
        df[f"{classify_column}_Criteria"] = criteria_met_list
    return df


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser(description="Prioritize and classify variants")
    p.add_argument("input_csv")
    p.add_argument("output_csv")
    p.add_argument("--acmg", action="store_true")
    args = p.parse_args()

    df = pd.read_csv(args.input_csv)
    print(f"Loaded {len(df)} variants")
    df = prioritize_variants(df)
    if args.acmg:
        df = acmg_classify(df, output_criteria=True)
    df.to_csv(args.output_csv, index=False)
    print(f"Wrote {len(df)} prioritized variants to {args.output_csv}")
