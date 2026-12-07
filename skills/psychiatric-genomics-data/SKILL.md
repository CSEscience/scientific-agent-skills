---
name: psychiatric-genomics-data
description: Retrieves psychiatric genomics reference data from three sources - Psychiatric Genomics Consortium (PGC) GWAS summary statistics, PsychENCODE and brainSCOPE brain functional genomics, and the BrainSpan developmental brain transcriptome. Use when a task needs schizophrenia, bipolar disorder, major depression or other PGC sumstats, PsychENCODE eQTLs, single-cell or bulk brain expression, or region- and age-specific human brain expression for a gene set such as mitochondrial genes. Covers access tiers, data-use terms, file contracts and provenance.
license: MIT
compatibility: Requires Python 3.10+ with requests and pandas. Needs network access to pgc.unc.edu, figshare.com, brainspan.org, brainscope.gersteinlab.org and nda.nih.gov. Individual-level PsychENCODE data needs an approved NDA Data Access Request.
metadata:
  version: "1.0"
  skill-author: CSEscience
  last-reviewed: "2026-12-07"
---

# Psychiatric Genomics Data: PGC, PsychENCODE, BrainSpan

## When to use

Use this skill to locate, download and correctly read:

- **PGC** GWAS summary statistics (schizophrenia, bipolar disorder, depression, ADHD, autism, PTSD and others).
- **PsychENCODE** adult brain functional genomics: bulk resources from Phase I and the single-cell **brainSCOPE** resource from Phase II.
- **BrainSpan** bulk expression across brain regions from early prenatal stages to adulthood.

A typical use is asking whether a gene set (for example nuclear and mtDNA-encoded
mitochondrial genes) differs by brain region, developmental stage, cell type or
diagnosis, and whether psychiatric GWAS signal falls on that set.

**Not covered.** None of these sources holds CSF or blood measurements, and
BrainSpan has no psychiatric cases. For GWAS Catalog, GTEx, gnomAD or Open Targets
use `database-lookup`; for enrichment statistics use `pathway-enrichment`; for
single-cell analysis use `scanpy`.

## Evidence labels used in this skill

This first version was written without download access to the data hosts, so no
example below was run against live files. Each claim carries one of two labels.

- **[checked]**: read on the source's own page on 2026-12-07.
- **[guess]**: recalled from earlier knowledge or inferred, not confirmed in that
  review. Confirm against the downloaded file or its README before relying on it.

Every code block is illustrative until run. Rediscover URLs before new work.

## 1. Choose the source

| Question | Source | Access |
|---|---|---|
| Which variants or genes associate with a disorder? | PGC sumstats | Open after accepting terms [checked] |
| Is a gene differentially expressed in cases, per adult cortical cell type? | brainSCOPE key resources | Open [checked] |
| Which variants regulate a gene's expression in adult brain? | PsychENCODE Phase I eQTLs, brainSCOPE scQTLs | Open [checked] |
| How does expression vary by brain region and age? | BrainSpan | Open [checked] |
| Individual-level genotypes, FASTQs, per-donor data | PsychENCODE through NDA | Controlled [checked] |

Details, identifiers and citations are in
[references/sources.md](references/sources.md).

## 2. PGC summary statistics

1. Open the [PGC download page](https://pgc.unc.edu/for-researchers/download-results/).
   It lists roughly 70 datasets by phenotype group with a short ID such as
   `scz2022`, `bip2024` or `mdd2025`, and most rows link to a figshare DOI [checked].
2. Read and follow the terms before downloading [checked]: research use only, no
   redistribution or cross-posting, no attempt to identify participants, no
   prenatal risk or predictive tests, commercial use needs prior permission from
   the PGC Data Access Committee, and the matching PGC publication must be cited.
   **Never commit, upload or mirror PGC files.**
3. Resolve the figshare article to its files, then download and checksum.

```python
import hashlib, pathlib, requests

ARTICLE_ID = 19426775  # scz2022 [checked]; take other IDs from the PGC page
art = requests.get(f"https://api.figshare.com/v2/articles/{ARTICLE_ID}", timeout=60)
art.raise_for_status()
for f in art.json()["files"]:
    # download_url is documented [checked]; name, size and computed_md5 are [guess]
    print(f.get("name"), f.get("size"), f.get("computed_md5"), f["download_url"])
```

Public figshare articles need no authentication [checked]. Pick files by name
after reading the article's README: one article often holds several ancestries,
sex strata and a README, and some files exclude cohorts such as 23andMe [guess].

4. Inspect before parsing. Recent PGC files use a `.vcf.tsv.gz` layout, for
   example `PGC3_SCZ_wave3.european.autosome.public.v3.vcf.tsv.gz`, tab-separated
   with `#` comment lines [checked]. Older files use other layouts and column names.

```python
import gzip, pandas as pd

path = "PGC3_SCZ_wave3.european.autosome.public.v3.vcf.tsv.gz"
with gzip.open(path, "rt") as fh:           # read the header block first
    meta = [line for _, line in zip(range(120), fh) if line.startswith("#")]
df = pd.read_csv(path, sep="\t", comment="#", dtype={"CHROM": str})
```

Column names such as `CHROM, ID, POS, A1, A2, FCAS, FCON, IMPINFO, BETA, SE, PVAL,
NCAS, NCON, NEFF`, and GRCh37 coordinates, are **[guess]**. Establish from the
header or README, per file: genome build, effect allele, whether the effect is
`BETA` or `OR`, ancestry, sample size definition and imputation-quality field.

5. Record the dataset ID, figshare DOI and version, file name, checksum, retrieval
   date and the publication to cite alongside any result.

Exceptions on the PGC page [checked]: Alzheimer's files are hosted at ctg.cncr.nl,
`mdd2019edinburgh` at datashare.ed.ac.uk, and suicide-attempt data need a request form.

## 3. PsychENCODE

PsychENCODE data moved from Synapse to the NIMH Data Archive (NDA); the consortium
states the legacy transfer is complete and offers a
[Synapse-to-NDA search](https://www.psychencode.org/synapse-to-nda-search) [checked].
Do not build new work on old Synapse IDs.

### Open, summary-level resources

**brainSCOPE (Phase II, single-cell, 388 adult DLPFC samples)** at
<https://brainscope.gersteinlab.org/> [checked]. Key resource files:

| Content | File pattern | Notes |
|---|---|---|
| Sample metadata | `PEC2_sample_metadata.txt` | Diagnosis, cohort, covariates |
| Differential expression | `PEC2_deg_results.csv` | Per cell type, by disorder |
| Pseudobulk expression | `[celltype].expr.bed.gz` | One file per cell type |
| Single-cell expression | `[*]-annotated_matrix.txt.gz` | Per sample |
| scQTLs | `[celltype]_sig_QTLs.dat` | Significant cell-type eQTLs |
| Regulatory networks | `[celltype]_GRN.txt` | |
| scCRE regions | `merged_peaks_[celltype].bed` | snATAC peaks |

All file patterns are [checked] on the key-resources page; column layouts are not.
Start from <https://brainscope.gersteinlab.org/key_resource_files.html> rather
than constructing file URLs. Code is at
<https://github.com/gersteinlab/PsychENCODE_SingleCell_Integrative/>.

**Phase I integrative resource (bulk, Wang et al. 2018)** at
<http://resource.psychencode.org> [checked as the consortium's stated address;
host not reached in review]. It distributes derived files such as gene expression
matrices, eQTL, isoQTL and chromatin QTL sets, enhancers and Hi-C-derived links.
File names of the form `DER-xx_...` and hg19 coordinates are [guess].

### Controlled, individual-level data

Raw FASTQs and genotypes are protected [checked]. Access runs through NDA
(<https://nda.nih.gov/pec>): submit one Data Access Request per permission group
from the Data Permissions Dashboard, with institutional Signing Official sign-off
and NIH Data Access Committee approval; access lasts one year [checked]. Use is
limited to health, medical and biomedical research and excludes population-origin
or ancestry studies [checked]. This skill does not automate NDA downloads; after
approval use NDA's own Query and Download tools. Never place NDA credentials in
code, notebooks or commits.

## 4. BrainSpan

Download archives from the Allen Institute [checked]:

| Dataset | URL |
|---|---|
| RNA-seq, Gencode v10, summarized to genes | `https://www.brainspan.org/api/v2/well_known_file_download/267666525` |
| RNA-seq, Gencode v10, summarized to exons | `https://www.brainspan.org/api/v2/well_known_file_download/267666524` |
| Exon microarray, summarized to genes | `https://www.brainspan.org/api/v2/well_known_file_download/267666527` |
| Exon microarray, probe sets | `https://www.brainspan.org/api/v2/well_known_file_download/267666526` |

The RNA-seq gene archive holds `expression_matrix.csv` (genes by samples, RPKM,
first column a row number, no header), `rows_metadata.csv` (genes, same order as
rows) and `columns_metadata.csv` (samples, same order as columns) [checked from
the dataset readme; "no header" is [guess]]. The same files are mirrored at
[NeMO](https://data.nemoarchive.org/other/grant/brainspan/transcriptome/bulk/RNAseqDevelopmentalTranscriptomeDataset/RnaseqGencode_v10_SummarizedToGenes/) [checked].

```python
import io, zipfile, pandas as pd, requests

URL = "https://www.brainspan.org/api/v2/well_known_file_download/267666525"
z = zipfile.ZipFile(io.BytesIO(requests.get(URL, timeout=600).content))
rows = pd.read_csv(z.open("rows_metadata.csv"))
cols = pd.read_csv(z.open("columns_metadata.csv"))
expr = pd.read_csv(z.open("expression_matrix.csv"), header=None, index_col=0)
assert expr.shape == (len(rows), len(cols)), "matrix and metadata disagree"
expr.index, expr.columns = rows["gene_symbol"].values, cols.index
```

Metadata column names (`gene_symbol`, `ensembl_gene_id`, `entrez_id`, `age`,
`gender`, `structure_acronym`, `donor_id`) and the size (about 524 samples, 42
donors, 8 post-conception weeks to 40 years) are [guess]; print the headers first.

## 5. Region-specific expression of a gene set

The pattern below serves questions such as "are mitochondrial genes expressed
differently across regions or developmental windows".

```python
import numpy as np

genes = ["NDUFS1", "SDHA", "UQCRC1", "COX4I1", "ATP5F1A", "MT-ND1", "MT-CO1"]
found = [g for g in genes if g in expr.index]
missing = sorted(set(genes) - set(found))      # report, never drop silently

log_expr = np.log2(expr.loc[found] + 1)
tidy = (log_expr.T.join(cols[["structure_acronym", "age", "donor_id"]])
        .melt(id_vars=["structure_acronym", "age", "donor_id"],
              var_name="gene", value_name="log2_rpkm"))
by_region = tidy.groupby(["gene", "structure_acronym"])["log2_rpkm"].median().unstack()
```

Rules that keep the result honest:

- **Gene symbols.** BrainSpan uses Gencode v10 (2011). Map current symbols through
  Ensembl gene IDs; many mitochondrial genes were renamed (for example
  `ATP5A1` to `ATP5F1A`) [guess for specific pairs]. Take the mitochondrial set
  from MitoCarta3.0 rather than a keyword search.
- **mtDNA-encoded genes.** Check that `MT-` genes are present and how they were
  quantified before comparing them with nuclear genes; poly-A selection and
  multi-mapping handling affect them strongly [guess for BrainSpan specifics].
- **Donors are the unit.** Several regions come from one donor. Model donor as a
  random effect or aggregate per donor; do not treat samples as independent.
- **Age confounds region.** Coverage of regions differs by age. Stratify by
  developmental window before comparing regions.
- **RPKM is within-sample.** Use rank-based or log-scale comparisons and avoid
  claims about absolute abundance across genes.
- **BrainSpan is normative.** Case-control contrasts come from PsychENCODE
  (`PEC2_deg_results.csv`), which is adult DLPFC only, not multi-region.
- **Mitochondrial signal tracks cell composition and tissue quality.** Neuron
  fraction, pH, RIN and post-mortem interval shift mitochondrial transcripts;
  check that these covariates were modelled before interpreting a difference.

## 6. Linking GWAS signal to a gene set

Use a dedicated gene-set method (for example MAGMA or stratified LD score
regression) with the LD reference matching the sumstats ancestry and build.
Selecting genes by nearest top hit and then testing overlap is not a valid
enrichment test. Report the gene-set definition, window, ancestry and number of
genes tested.

## Reporting checklist

- Source, dataset ID, version or DOI, file name, checksum, retrieval date.
- Genome build and gene annotation version for every file joined.
- Data-use terms that apply, and the publication cited for each dataset.
- Which claims rest on [guess] items that were confirmed during the analysis.
