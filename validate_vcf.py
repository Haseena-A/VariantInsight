"""
VCF Validation Module
Validates VCF files before annotation: format, headers, coordinates, alleles.
"""

import sys
import gzip
from pathlib import Path


def validate_vcf(vcf_path):
    """
    Validate a VCF file for correct format, headers, and data integrity.

    Parameters
    ----------
    vcf_path : str or Path
        Path to VCF or VCF.GZ file

    Returns
    -------
    dict
        {
            'is_valid': bool,
            'errors': list of str,
            'warnings': list of str,
            'n_variants': int,
            'has_samples': bool,
        }
    """
    vcf_path = Path(vcf_path)
    errors = []
    warnings = []
    n_variants = 0
    has_samples = False

    if not vcf_path.exists():
        return {"is_valid": False, "errors": [f"File not found: {vcf_path}"],
                "warnings": [], "n_variants": 0, "has_samples": False}

    opener = gzip.open if str(vcf_path).endswith(".gz") else open

    try:
        has_fileformat = False
        has_chrom_header = False
        required_cols = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]

        with opener(vcf_path, "rt") as fh:
            for lineno, line in enumerate(fh, 1):
                line = line.rstrip("\n")

                if line.startswith("##fileformat=VCF"):
                    has_fileformat = True
                    continue

                if line.startswith("##"):
                    continue

                if line.startswith("#CHROM"):
                    cols = line.split("\t")
                    for req in required_cols:
                        if req not in cols:
                            errors.append(f"Missing required column: {req}")
                    has_chrom_header = True
                    has_samples = len(cols) > 9
                    continue

                if not has_chrom_header:
                    warnings.append(f"Line {lineno}: data before #CHROM header")
                    continue

                # Validate data line
                parts = line.split("\t")
                if len(parts) < 8:
                    errors.append(f"Line {lineno}: fewer than 8 columns")
                    continue

                chrom, pos, vid, ref, alt, qual, filt, info = parts[:8]

                # POS must be integer > 0
                try:
                    ipos = int(pos)
                    if ipos < 1:
                        errors.append(f"Line {lineno}: POS < 1 ({pos})")
                except ValueError:
                    errors.append(f"Line {lineno}: POS not an integer ({pos})")

                # REF/ALT must contain only ACGTN.,*
                for base in ref.upper():
                    if base not in "ACGTN":
                        warnings.append(f"Line {lineno}: unexpected REF base '{base}'")
                        break

                n_variants += 1

                if n_variants > 5_000_000:
                    warnings.append("Large VCF (>5M variants) — consider splitting by chromosome")
                    break

        if not has_fileformat:
            warnings.append("Missing ##fileformat=VCFv4.x header (recommended)")
        if not has_chrom_header:
            errors.append("Missing #CHROM header line")

    except Exception as exc:
        errors.append(f"Could not read file: {exc}")

    is_valid = len(errors) == 0
    return {
        "is_valid": is_valid,
        "errors": errors,
        "warnings": warnings,
        "n_variants": n_variants,
        "has_samples": has_samples,
    }


def vcf_summary_stats(vcf_path):
    """
    Compute basic summary statistics from a VCF file.

    Parameters
    ----------
    vcf_path : str or Path
        Path to VCF or VCF.GZ

    Returns
    -------
    dict
        {
            'total_variants': int,
            'snvs': int,
            'indels': int,
            'chromosomes': list,
            'pass_variants': int,
        }
    """
    vcf_path = Path(vcf_path)
    opener = gzip.open if str(vcf_path).endswith(".gz") else open

    total = snvs = indels = pass_v = 0
    chroms = set()
    in_data = False

    with opener(vcf_path, "rt") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("#"):
                if line.startswith("#CHROM"):
                    in_data = True
                continue
            if not in_data:
                continue

            parts = line.split("\t")
            if len(parts) < 8:
                continue

            chrom, pos, vid, ref, alt, qual, filt, info = parts[:8]
            total += 1
            chroms.add(chrom)

            alts = alt.split(",")
            for a in alts:
                if len(ref) == 1 and len(a) == 1 and a not in (".", "*"):
                    snvs += 1
                elif a not in (".", "*"):
                    indels += 1

            if filt in ("PASS", "."):
                pass_v += 1

    return {
        "total_variants": total,
        "snvs": snvs,
        "indels": indels,
        "chromosomes": sorted(chroms),
        "pass_variants": pass_v,
    }


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description="Validate a VCF file")
    parser.add_argument("vcf", help="VCF or VCF.GZ file to validate")
    args = parser.parse_args()

    results = validate_vcf(args.vcf)
    stats = vcf_summary_stats(args.vcf) if results["is_valid"] else {}

    if results["is_valid"]:
        print(f"✓ VCF is valid: {args.vcf}")
        print(f"  Total variants : {stats.get('total_variants', 'N/A')}")
        print(f"  SNVs           : {stats.get('snvs', 'N/A')}")
        print(f"  Indels         : {stats.get('indels', 'N/A')}")
        print(f"  Chromosomes    : {', '.join(stats.get('chromosomes', []))}")
        print(f"  PASS variants  : {stats.get('pass_variants', 'N/A')}")
    else:
        print(f"✗ VCF validation failed: {args.vcf}")
        for e in results["errors"]:
            print(f"  ERROR   : {e}")

    for w in results.get("warnings", []):
        print(f"  WARNING : {w}")

    sys.exit(0 if results["is_valid"] else 1)
