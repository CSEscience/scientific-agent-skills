# Sources, identifiers and citations

Reviewed 2026-12-07. **[checked]** means read on the source's page or PubMed in
that review; **[guess]** means recalled and not confirmed.

## PGC

- Download page and terms: <https://pgc.unc.edu/for-researchers/download-results/> [checked]
- Hosting: figshare, DOI pattern `10.6084/m9.figshare.<article_id>` [checked]
- figshare public API: `GET https://api.figshare.com/v2/articles/{id}`, files listed
  in the article object, each with a `download_url`; no authentication for public
  articles [checked in figshare docs]

| PGC ID | Phenotype | figshare article | Status |
|---|---|---|---|
| `scz2022` | Schizophrenia | 19426775 | [checked] |
| `bip2024` | Bipolar disorder | 27216117 | [checked] |
| `mdd2025` | Major depression | 27061255 | [checked] |

`scz2022` main file: `PGC3_SCZ_wave3.european.autosome.public.v3.vcf.tsv.gz`,
figshare file 34517828 [checked on a third-party page, not on figshare itself].

Take every other ID from the PGC page; do not infer article numbers.

Citation for `scz2022`: Trubetskoy et al., Nature 2022,
[doi:10.1038/s41586-022-04434-5](https://doi.org/10.1038/s41586-022-04434-5),
PMID 35396580 [checked]. Citations for `bip2024` and `mdd2025` are listed on the
PGC page and in each figshare README; they were not confirmed in this review.

## PsychENCODE

- Consortium data page: <https://www.psychencode.org/data> [checked]
- NDA landing page: <https://nda.nih.gov/pec> [checked]
- Data Permissions Dashboard: <https://nda.nih.gov/user/dashboard/data_permissions> [checked]
- Permission groups: "PsychENCODE (PEC)" covers all collections except C5230;
  C5230 uses an autism-specific group [checked]
- Phase I integrative resource: <http://resource.psychencode.org> [checked as listed]
- Phase II brainSCOPE: <https://brainscope.gersteinlab.org/> (also listed as
  `brainscope.psychencode.org`) [checked]
- PsychSCREEN browser: <https://psychscreen.wenglab.org/psychscreen> [checked]
- Legacy Synapse project for brainSCOPE raw data: `syn51111084` [checked on the
  brainSCOPE page; superseded by NDA according to the consortium]

Citations [checked in PubMed]:

- Wang et al., Science 2018, Phase I integrative resource,
  [doi:10.1126/science.aat8464](https://doi.org/10.1126/science.aat8464), PMID 30545857.
- Emani et al., Science 2024, brainSCOPE,
  [doi:10.1126/science.adi5199](https://doi.org/10.1126/science.adi5199), PMID 38781369.
- Li et al., Science 2018, developmental and neuropsychiatric integrative analysis,
  [doi:10.1126/science.aat7615](https://doi.org/10.1126/science.aat7615), PMID 30545854.

## BrainSpan

- Download documentation: <https://brain-map.org/support/documentation/brainspan---downloading-data> [checked]
- Download page: <https://www.brainspan.org/static/download.html> [checked]
- API documentation: <https://brain-map.org/support/documentation/brainspan-api---developmental-transcriptome> [not read]
- Historical RPKM files (Gencode v3c, before October 2013): well-known files
  267666528 (exons) and 267666529 (genes) [checked]. Do not mix with v10 files.
- Prenatal laser-microdissection microarray: one archive per brain, well-known
  files 278442900, 278444085, 278444090, 278444094 (15 to 21 post-conception
  weeks) [checked]
- Supplemental directories under `http://download.alleninstitute.org/brainspan/`:
  `Methylation/`, `MicroRNA/`, `MRF/`, `MRI_DTI_data_for_prenatal_specimens/` [checked]
- NeMO mirror also carries `BrainSpan.DLPFC.expression_matrix.csv` and
  `BrainSpan.HIPPOCAMPUS.expression_matrix.csv` (2018 derivatives, provenance
  not documented in the readme) [checked]

Citations [checked in PubMed]:

- Kang et al., Nature 2011, spatio-temporal transcriptome,
  [doi:10.1038/nature10110](https://doi.org/10.1038/nature10110), PMID 21614001.
- Miller et al., Nature 2014, prenatal transcriptional landscape,
  [doi:10.1038/nature13185](https://doi.org/10.1038/nature13185), PMID 24695229.

Follow the Allen Institute citation policy and terms of use shown on the
download page [guess that a specific citation string is required].

## Mitochondrial gene set

MitoCarta3.0: Rath et al., Nucleic Acids Research 2021,
[doi:10.1093/nar/gkaa1011](https://doi.org/10.1093/nar/gkaa1011) [guess: not
re-confirmed in this review]. Use its Ensembl IDs to join against Gencode v10.
