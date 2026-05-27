# Genetic Variant Annotation Pipeline

End-to-end pipeline for annotating genomic variants in VCF files with functional effects, clinical significance, and pathogenicity predictions. Supports **Ensembl VEP** and **SNPEff**, with a simulated-data mode for immediate testing without installing annotation tools.

```
VCF file → Validate → Annotate (VEP/SNPEff) → Filter + Prioritise → Visualise → Export
```

---

## Quick Start

```bash
# 1. Clone and install dependencies
git clone https://github.com/your-org/variant-annotation-pipeline.git
cd variant-annotation-pipeline
pip install -r requirements.txt

# 2. Run with built-in example data (no VEP/SNPEff required)
python run_pipeline.py --example

# 3. Run your own VCF
python run_pipeline.py --vcf path/to/variants.vcf.gz --genome GRCh38 --use-case clinical
```

Results are written to `results/` (configurable with `--output-dir`).

---

## Project Structure

```
variant-annotation-pipeline/
├── run_pipeline.py              ← Main workflow runner (CLI entry point)
├── requirements.txt
├── setup.py
├── pytest.ini
├── .gitignore
│
├── scripts/                     ← All pipeline modules
│   ├── validate_vcf.py          Step 1 — VCF format validation
│   ├── load_example_data.py     Built-in BRCA1/2 test data (GRCh38, 10 variants)
│   ├── select_tool.py           VEP vs SNPEff auto-selection logic
│   ├── install_tools.py         conda-based tool installation helper
│   ├── run_vep.py               VEP wrapper
│   ├── run_snpeff.py            SNPEff wrapper
│   ├── parse_vep_output.py      VEP VCF → pandas DataFrame
│   ├── parse_snpeff_output.py   SNPEff VCF → pandas DataFrame
│   ├── filter_variants.py       Filter by impact, frequency, pathogenicity, quality
│   ├── annotate_genes.py        Gene-level summaries and burden analysis
│   ├── prioritize_variants.py   Weighted scoring + simplified ACMG/AMP classification
│   ├── plot_variant_distribution.py  Publication-quality plots (PNG + SVG)
│   ├── export_results.py        CSV / Excel / VCF / pickle export
│   └── test_pickle_load.py      Downstream pickle compatibility check
│
└── tests/
    └── test_pipeline.py         52 pytest tests (no VEP/SNPEff required)
```

---

## Installation

### Python dependencies

```bash
pip install -r requirements.txt
```

Or install the package in editable mode:

```bash
pip install -e ".[dev]"
```

### Annotation tools (choose one or both)

**Ensembl VEP** — recommended for human clinical analysis:

```bash
conda install -c bioconda ensembl-vep

# Install cache (15–20 GB, one-time, ~30–60 min):
vep_install -a c -s homo_sapiens -y GRCh38
```

**SNPEff** — faster, lighter, 38 000+ genomes:

```bash
conda install -c bioconda snpeff

# Download database for your genome:
snpEff download GRCh38.105
```

The pipeline detects which tools are installed and falls back to simulated data if neither is available, so you can develop and test without installing them.

---

## Usage

### Command-line interface

```
python run_pipeline.py [OPTIONS]

Options:
  --vcf PATH          Input VCF or VCF.GZ file
  --genome STR        Genome assembly (default: GRCh38)
  --tool {vep,snpeff,auto}
                      Annotation tool (default: auto)
  --use-case {clinical,population,cancer,research}
                      Analysis context (default: clinical)
  --resources {high-performance,standard,limited}
                      Affects tool auto-selection (default: standard)
  --output-dir PATH   Results directory (default: results)
  --example           Use built-in BRCA1/2 test data
  --no-plots          Skip visualisation step
```

### Examples

```bash
# Built-in test data (works without VEP/SNPEff)
python run_pipeline.py --example

# Human clinical analysis with VEP
python run_pipeline.py \
  --vcf patient_wes.vcf.gz \
  --genome GRCh38 \
  --tool vep \
  --use-case clinical \
  --output-dir results/patient_001

# Mouse research with SNPEff
python run_pipeline.py \
  --vcf mouse_variants.vcf.gz \
  --genome GRCm39 \
  --tool snpeff \
  --use-case research

# Non-model organism (auto-selects SNPEff)
python run_pipeline.py \
  --vcf arabidopsis.vcf.gz \
  --genome TAIR10 \
  --tool auto
```

### Python API

Each module can be used independently:

```python
# Validate VCF
from scripts.validate_vcf import validate_vcf, vcf_summary_stats
result = validate_vcf("variants.vcf.gz")
print(result["is_valid"], result["errors"])

# Parse VEP output
from scripts.parse_vep_output import parse_vep_vcf, annotate_impact_severity
df = parse_vep_vcf("annotated.vep.vcf.gz", most_severe_only=True)
df = annotate_impact_severity(df)

# Filter
from scripts.filter_variants import filter_high_confidence
df_hc = filter_high_confidence(df, max_af=0.01, min_cadd=20)

# Gene summaries
from scripts.annotate_genes import create_gene_summary
gene_df = create_gene_summary(df, aggregate_scores=["CADD_PHRED", "REVEL"])

# ACMG classification
from scripts.prioritize_variants import prioritize_variants, acmg_classify
df = prioritize_variants(df)
df = acmg_classify(df, output_criteria=True)

# Export everything
from scripts.export_results import export_all
export_all(df=df, gene_df=gene_df, original_vcf="variants.vcf.gz", output_dir="results")
```

---

## Outputs

All outputs are written to `--output-dir` (default: `results/`):

| File | Description |
|------|-------------|
| `analysis_object.pkl` | Pickled dict — load in downstream scripts |
| `all_variants.csv` | All annotated variants |
| `high_impact_variants.csv` | HIGH impact only |
| `moderate_impact_variants.csv` | HIGH + MODERATE impact |
| `rare_variants.csv` | gnomAD AF < 1% |
| `gene_summary.csv` | Per-gene variant counts and scores |
| `summary_report.xlsx` | Multi-sheet Excel (Summary, Consequences, Top Genes, Variants) |
| `filtered_high_impact.vcf.gz` | Filtered VCF (requires cyvcf2 + bgzip) |
| `consequence_distribution.png/.svg` | Variant type bar chart |
| `impact_by_chromosome.png/.svg` | Stacked impact-per-chromosome bar chart |
| `pathogenicity_scores.png/.svg` | CADD / REVEL score distributions |
| `allele_frequency.png/.svg` | gnomAD AF histogram |
| `variant_quality.png/.svg` | QUAL score histogram with Q30 line |
| `gene_burden.png/.svg` | Top genes by variant count |

### Loading the pickle in downstream analysis

```python
import pickle

obj = pickle.load(open("results/analysis_object.pkl", "rb"))
df       = obj["variants"]   # pd.DataFrame — all variants
gene_df  = obj["genes"]      # pd.DataFrame — gene summaries
tool     = obj["tool"]       # 'vep' | 'snpeff' | 'simulated'
n        = obj["n_variants"] # int
```

---

## Testing

```bash
# Run all 52 tests
pytest

# With coverage report
pytest --cov=scripts --cov-report=term-missing

# Run a specific test class
pytest tests/test_pipeline.py::TestFilterVariants -v

# Run a single test
pytest tests/test_pipeline.py::TestExportResults::test_pickle_contents -v
```

All 52 tests pass without VEP or SNPEff installed.

### Test coverage

| Module | Tests |
|--------|-------|
| `validate_vcf` | valid VCF, missing file, bad header, stats |
| `load_example_data` | file creation, validation of output |
| `select_tool` | human/clinical → vep, non-model → snpeff, limited resources → snpeff |
| `filter_variants` | impact, consequence, frequency, CADD, quality, missing columns |
| `annotate_genes` | counts, impact breakdown, score aggregation, burden |
| `prioritize_variants` | score range, sort order, ACMG classes, criteria output |
| `export_results` | CSV, Excel, pickle structure, all-in-one export |
| `test_pickle_load` | valid load, missing file |
| `plot_variant_distribution` | all 6 plot types, missing column graceful |
| End-to-end | full simulated pipeline, output file existence |

---

## Module Reference

### `validate_vcf.py`

```python
validate_vcf(vcf_path)       → dict  # is_valid, errors, warnings, n_variants
vcf_summary_stats(vcf_path)  → dict  # total, snvs, indels, chromosomes, pass
```

### `filter_variants.py`

```python
filter_by_consequence(df, impact=None, consequence_types=None)
filter_by_frequency(df, max_af=0.01, population='gnomAD_AF', missing_as_rare=True)
filter_by_pathogenicity(df, sift=None, polyphen=None, cadd_threshold=None,
                         revel_threshold=None, clinvar=None, require_all=False)
filter_by_quality(df, min_qual=30, require_pass=True)
filter_high_confidence(df, max_af=0.01, min_cadd=20, impact_levels=['HIGH','MODERATE'])
```

### `annotate_genes.py`

```python
create_gene_summary(df, group_by='SYMBOL', aggregate_scores=None, aggregation='max')
annotate_gene_summary(df)          # convenience wrapper, returns None if no gene col
calculate_gene_burden(df, normalize_by_length=False)
annotate_gene_sets(df, gene_sets)  # {set_name: list_or_filepath}
```

### `prioritize_variants.py`

```python
prioritize_variants(df, criteria=None, weights=None)
acmg_classify(df, classify_column='ACMG_Class', output_criteria=False)
```

ACMG criteria implemented: PVS1, PS1, PM1, PM2, PP3, BA1, BS1, BP4.
**For clinical use, expert manual review is required.**

### `export_results.py`

```python
export_all(df, gene_df=None, original_vcf=None, output_dir='results', tool_name='vep')
export_to_csv(df, output_file, columns=None)
export_to_excel(output_file, sheets, format_columns=True)
export_summary_report(df, gene_df, output_file)
```

---

## Tool Selection Logic

`select_annotation_tool()` returns `'vep'` or `'snpeff'` based on:

| Condition | Tool |
|-----------|------|
| Non-model organism | SNPEff (38 000+ genomes) |
| `resources='limited'` | SNPEff (smaller cache) |
| Clinical use + `clinical_significance` priority | VEP |
| `regulatory_impacts` in priorities | VEP |
| ≥2 of: pathogenicity, protein domains, conservation | VEP |
| Human, no other constraint | VEP |
| Other model organism | SNPEff |

---

## Clinical Disclaimer

ACMG classification in this pipeline is a **simplified research implementation** intended for variant triage only. It does not replace expert clinical interpretation. For diagnostic or clinical reporting purposes, variants must be reviewed by a qualified clinical geneticist following full ACMG/AMP guidelines.

---

## References

- McLaren W et al. (2016) The Ensembl Variant Effect Predictor. *Genome Biology* 17:122.
- Cingolani P et al. (2012) A program for annotating and predicting the effects of SNPs, SnpEff. *Fly* 6(2):80-92.
- Richards S et al. (2015) Standards and guidelines for the interpretation of sequence variants. *Genetics in Medicine* 17(5):405-424.

---

## License

MIT License. VEP is Apache 2.0; SNPEff is LGPLv3 — both permit commercial use.
