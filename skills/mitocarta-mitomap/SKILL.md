---
name: mitocarta-mitomap
description: Retrieves and queries MitoCarta3.0 (nuclear and mtDNA-encoded mitochondrial proteome, sub-mitochondrial localization, 149 MitoPathways gene sets) and MITOMAP (human mtDNA disease variants, polymorphisms, GenBank frequencies, rCRS gene loci). Supports annotating differential-expression or proteomics tables with mitochondrial membership, building MitoPathways GMT files for enrichment, and looking up mtDNA variants by position, gene, disease, or status. Use for mitochondrial gene lists, OXPHOS complex subunits, mtDNA variant interpretation context, and mitochondrial analyses of brain, CSF, or blood data.
license: MIT
compatibility: Requires Python 3.10+ with pandas; reading the MitoCarta .xls workbook also needs xlrd>=2.0. Needs network access to personal.broadinstitute.org and mitomap.org, or locally saved copies of their files.
metadata:
  version: "1.0"
  skill-author: Cihan
  last-reviewed: "2026-12-07"
---

# MitoCarta3.0 and MITOMAP

## When to use

Use this skill to answer "is this gene mitochondrial, where in the organelle, and in which
pathway" (MitoCarta3.0), and "what is known about this mtDNA variant or locus" (MITOMAP).
Typical tasks:

- Flag and annotate mitochondrial genes in a differential-expression, proteomics, or GWAS
  gene table.
- Build MitoPathways gene sets (OXPHOS complexes I-V, mitochondrial ribosome, TCA cycle,
  mtDNA maintenance, and others) for enrichment testing.
- Look up reported mtDNA variants by rCRS position, gene, disease label, or status.

Do not use it for nuclear variant pathogenicity (use ClinVar or gnomAD through
`database-lookup`), for the enrichment statistics themselves (use `pathway-enrichment`),
or for clinical interpretation of a patient's mtDNA variant. MITOMAP is a literature
compendium, not a clinical classification service.

## Verification status of this skill

Checked on 2026-12-07 by reading the live pages. The automated environment used for this
review could not download from `personal.broadinstitute.org` or `mitomap.org`, so the
helper script was tested against synthetic fixtures, **not** the real files. Items tagged
`[UNVERIFIED]` below are recalled or inferred and must be confirmed on first real use.

| Claim | Status |
| --- | --- |
| MitoCarta3.0 file names, sizes, 1136 human / 1140 mouse genes, 149 pathways | Verified on the Broad pages |
| GMX layout: row 1 names, row 2 dotted hierarchy, then gene symbols | Verified from the file text |
| MITOMAP `disease.cgi` column names and example rows | Verified from the page text |
| MITOMASTER web-service endpoint and parameters | Verified on the MITOMAP page |
| `.xls` sheet names and full column list | `[UNVERIFIED]` |
| `disease.cgi` is tab-delimited; `polymorphisms.cgi` has the same layout | `[UNVERIFIED]` |
| rCRS gene coordinates in `scripts/mito_data.py` | `[UNVERIFIED]` recalled from MITOMAP GenomeLoci; spot checks pass |
| Reuse licenses of both resources | `[UNVERIFIED]` neither page states terms |

## 1. Obtain the files

MitoCarta3.0 is a fixed 2020 release (workbooks re-posted 2023-03-21). Files are listed at
the [Broad download directory](https://personal.broadinstitute.org/scalvo/MitoCarta3.0/)
and described on the [MitoCarta3.0 page](https://www.broadinstitute.org/mitocarta/mitocarta30-inventory-mammalian-mitochondrial-proteins-and-pathways).

| File | Content |
| --- | --- |
| `Human.MitoCarta3.0.xls` (9.7 MB) | 1136 human genes with evidence, sub-mitochondrial localization, pathways; plus scores for about 20,000 genes |
| `Mouse.MitoCarta3.0.xls` (10 MB) | 1140 mouse genes, same layout |
| `Human.MitoPathways3.0.gmx` (98 KB) | 149 pathway gene sets, human symbols |
| `Human.MitoCarta3.0.bed` / `Mouse.MitoCarta3.0.bed` | Gene coordinates, hg19 and mm10 |

MITOMAP is updated continuously, so record the retrieval date. Sources:

- Disease-associated variants: <https://mitomap.org/cgi-bin/disease.cgi>
- General polymorphisms: <https://mitomap.org/cgi-bin/polymorphisms.cgi> `[UNVERIFIED]`
- Full PostgreSQL dump: <https://mitomap.org/downloads/mitomap.dump.sql.gz>, dated by
  <https://mitomap.org/downloads/dump-date.txt>. The schema has 80+ tables; prefer the two
  text tables unless a field is missing from them.
- GenBank allele counts and reference sequences (rCRS, RSRS): the
  [Mitobank page](https://mitomap.org/foswiki/bin/view/MITOMAP/Mitobank).

From the skill root, download with validation (rejects HTML error pages, prints SHA-256):

```bash
python scripts/mito_data.py download human_xls Human.MitoCarta3.0.xls
python scripts/mito_data.py download human_gmx Human.MitoPathways3.0.gmx
python scripts/mito_data.py download mitomap_disease mitomap_disease.tsv
```

If a host is unreachable, download the same URLs in a browser and pass local paths. Save
the URL, retrieval date, and checksum next to any analysis output.

## 2. Annotate a gene table with MitoCarta

```python
from scripts.mito_data import load_mitocarta, annotate_genes
import pandas as pd

carta = load_mitocarta("Human.MitoCarta3.0.xls")   # needs xlrd
print(len(carta), "genes;", int(carta["is_mtdna"].sum()), "mtDNA-encoded")
assert len(carta) == 1136, "unexpected gene count; check the sheet"

de = pd.read_csv("de_results.csv")                 # your table, one row per gene
notes = annotate_genes(de["gene"], carta)
de = pd.concat([de, notes.drop(columns="Symbol")], axis=1)
print(de["in_mitocarta"].value_counts())
```

Or `python scripts/mito_data.py annotate Human.MitoCarta3.0.xls de_results.csv --gene-column gene`.

`load_mitocarta` selects the single sheet whose name contains `MitoCarta3.0`; if that
fails it lists the sheet names so you can pass `sheet=`. Expected columns `[UNVERIFIED]`
include `Symbol`, `HumanGeneID`, `EnsemblGeneID_mapping_version_20200130`,
`MitoCarta3.0_Evidence`, `MitoCarta3.0_SubMitoLocalization` (Matrix, MIM, IMS, MOM,
Membrane, unknown) and `MitoCarta3.0_MitoPathways` (pipe-separated). Print
`carta.columns` once and adjust.

Checks that matter:

- **Identifiers.** Matching is on exact HGNC symbols as of the 2020 release. Symbols
  change; after joining, list unmatched genes you expected to be mitochondrial, and
  prefer joining on Entrez or Ensembl IDs when your table has them.
- **Species.** Use the mouse workbook for mouse data. Do not upper-case mouse symbols
  into the human list.
- **Background.** For enrichment of mitochondrial genes among hits, the background is
  the genes detected in your assay, not the genome.
- **Membership is not exclusivity.** Many MitoCarta proteins are dual-localized, and the
  inventory is built largely from mouse tissue proteomics, so tissue-specific absence
  or presence in human brain is not established by list membership.

## 3. Build MitoPathways gene sets

```bash
python scripts/mito_data.py gmx2gmt Human.MitoPathways3.0.gmx mitopathways.gmt
```

```python
from scripts.mito_data import parse_gmx
sets = parse_gmx("Human.MitoPathways3.0.gmx")
assert len(sets) == 149
oxphos = {k: v for k, v in sets.items() if v["hierarchy"].startswith("OXPHOS")}
```

Each entry keeps the dotted hierarchy (for example
`Mitochondrial_central_dogma.mtDNA_maintainance.mtDNA_replication`; the misspelling is
upstream's). Pathways are nested, so parent and child sets overlap heavily: correct for
multiple testing across all sets tested, and report the hierarchy level rather than
treating 149 results as independent. Hand the GMT to the `pathway-enrichment` skill.

## 4. Query MITOMAP variants

```bash
python scripts/mito_data.py variants mitomap_disease.tsv --gene MT-ND6 --status Cfrm
python scripts/mito_data.py variants mitomap_disease.tsv --pos 3243
```

```python
from scripts.mito_data import parse_mitomap_table, filter_variants, genes_at
table = parse_mitomap_table("mitomap_disease.tsv")
rare = filter_variants(table, disease="LHON", max_gbfreq=0.5)   # percent
print(genes_at(8527))   # ['MT-ATP8', 'MT-ATP6'] overlapping reading frames
```

Columns of `disease.cgi`: `id`, `pos`, `ref`, `alt`, `aachange`, `homoplasmy`,
`heteroplasmy`, `disease`, `status`, `pubmed_ids`, `gbcnt`, `gbfreq`. The parser adds
`genes` from rCRS coordinates.

How to read them:

- `pos` is on **rCRS, NC_012920.1** (16,569 bp). GRCh37 `chrM` in older UCSC hg19 is a
  different sequence (NC_001807); confirm your calls use rCRS before joining.
- `status` mixes MITOMAP's own labels with expert-panel classes. `Reported` means one or
  more publications claimed an association, not that it is established. `Cfrm` marks
  MITOMAP-confirmed variants; bracketed tags such as `[P]`, `[LP]` appear to be ClinGen
  classifications `[UNVERIFIED]`. Many `Reported` rows are common haplogroup markers.
- `homoplasmy` / `heteroplasmy` are `+`, `-`, or `nr` (not reported), describing the
  published cases, not your sample.
- `gbcnt` and `gbfreq` are the count and **percent** of MITOMAP's GenBank full-length
  set (66,801 sequences on 2026-07-15). GenBank is not a population sample: ancestry is
  uneven and patient sequences are included. Use gnomAD mtDNA or HelixMTdb for
  population frequency and heteroplasmy distributions.
- Rows are not normalized. Indels, multi-allelic notations such as `C-C(2-8)`, and
  duplicated positions occur; do not assume one row per variant.

For annotating a batch of variants or whole sequences (haplogroup, conservation,
MitoTIP), MITOMAP offers the MITOMASTER web service, documented at
<https://mitomap.org/mitomaster/webservice.cgi>: POST multipart to
`https://mitomap.org/mitomaster/websrvc.cgi` with `file`, `fileType` (`sequences` or
`snvlist`) and `output` (`detail`, `summary`, `hsd`), or GET with `gb=<accession>`.
Illustrative only, not run for this skill. **Do not upload identifiable or
consent-restricted sequences to an external service** without approval; mtDNA is
identifying.

## 5. Using both in expression and biomarker studies

For brain, CSF, or blood comparisons (for example psychiatric cohorts):

1. Annotate results (section 2) and test MitoPathways sets (section 3). Analyze the 13
   mtDNA-encoded mRNAs separately from nuclear-encoded genes: they are polycistronic,
   scale with mtDNA copy number, and can dominate libraries, so their apparent
   regulation differs in mechanism from nuclear genes.
2. Check library type. Poly-A selection, rRNA depletion, and single-nucleus protocols
   capture mitochondrial transcripts very differently; nuclei contain almost no mtDNA
   transcripts, so "percent mito" there reflects ambient RNA.
3. In postmortem brain, model pH, agonal state, postmortem interval, and RNA integrity.
   Mitochondrial gene expression is strongly sensitive to agonal-pH state, which has
   produced spurious case-control differences
   ([Vawter et al. 2006](https://pubmed.ncbi.nlm.nih.gov/16636682/)).
4. Account for cell-type composition (neuron/glia ratio in tissue; platelets and
   leukocyte subsets in blood), since mitochondrial content differs by cell type.
5. Treat an mtDNA variant found in RNA-seq reads as a candidate only: nuclear
   mitochondrial pseudogenes (NUMTs), RNA modification sites, and heteroplasmy
   thresholds all produce false calls. Section 4 gives literature context, not proof.

## Citing and reuse

- MitoCarta3.0: Rath S, et al. *Nucleic Acids Res* 2021;49:D1541-D1547.
  [PMID 33174596](https://pubmed.ncbi.nlm.nih.gov/33174596/).
- MITOMAP/MITOMASTER: Lott MT, et al. *Curr Protoc Bioinformatics* 2013.
  [PMID 25489354](https://pubmed.ncbi.nlm.nih.gov/25489354/). Also give the
  MITOMAP retrieval date.
- Neither download page states a data license `[UNVERIFIED]`. Confirm terms with each
  resource before redistributing their files; this skill ships none of their data.
