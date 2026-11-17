# Yeast expression datasets

Each row in the table is one prepared expression matrix from a single experiment or sample group. Each CSV contains 256 unique *Saccharomyces cerevisiae* ORFs. The adjacent JSON records the selected samples, preparation rules, source files, and checksums. The CSV and JSON pairs are eligible for version control. The CSVs use LF so checkouts preserve their recorded SHA-256 hashes.

| Experiment | Genes × samples | Prepared files | Source |
| --- | ---: | --- | --- |
| Diauxic shift, 0–20.5 h | 256 × 7 | [CSV](gse28_orf256.csv) · [Provenance](gse28_orf256.provenance.json) | [GSE28](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE28), GPL57 |
| Yeast metabolic cycle, T1–T36 | 256 × 36 | [CSV](gse3431_orf256.csv) · [Provenance](gse3431_orf256.provenance.json) | [GSE3431](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE3431), GPL90 |
| Cell cycle after alpha-factor synchronization, 0–120 min | 256 × 25 | [CSV](gse4987_orf256.csv) · [Provenance](gse4987_orf256.provenance.json) | [GSE4987](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE4987) |
| Nutrient-limited growth, submitted sample order | 256 × 36 | [CSV](gse8825_orf256.csv) · [Provenance](gse8825_orf256.provenance.json) | [GSE8825](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE8825), GPL884 |
| W303-1a salt stress, replicate 1, 0–15 min | 256 × 7 | [CSV](gse13097_orf256.csv) · [Provenance](gse13097_orf256.provenance.json) | [GSE13097](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE13097), GPL4565 |
| Cell-cycle CCA samples, ordered by time | 256 × 17 | [CSV](gse13232_orf256.csv) · [Provenance](gse13232_orf256.provenance.json) | [GSE13232](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE13232), GPL1864 |
| DBY8268 heat shock, first measurement group | 256 × 6 | [CSV](gse15147_orf256.csv) · [Provenance](gse15147_orf256.provenance.json) | [GSE15147](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE15147) |
| Spellman CDC15 cell cycle, 40–260 min | 256 × 23 | [CSV](spellman_cdc15_orf256.csv) · [Provenance](spellman_cdc15_orf256.provenance.json) | [MINE-curated CDC15](https://www.exploredata.net/Downloads/Gene-Expression-Data-Set) |

Set `[data] source = "csv"` in an experiment config and point `[data].path` to the chosen CSV relative to the config file. The cooperative study uses GSE4987 and CDC15 for development and GSE3431, GSE8825, and GSE13232 for confirmation. [Study config](../configs/cooperative_study.toml)

## Preparation

- **GEO.** Keep unique ORFs with finite values and a range above `1e-12` across the selected samples. Where the matrix uses probe IDs, join them to the platform ORF annotation and discard ambiguous mappings. Select the 256 lowest SHA-256 ranks of `accession|ORF`, then sort by ORF. The values are the submitted measurements. The project adds no normalization or imputation.
- **CDC15.** The MINE source has 4,381 rows. Keep the 4,367 unique, complete, varying ORF profiles, sort by ORF, sample 256 with `random.Random(22140)`, and sort the chosen rows by ORF before export. The recorded source and CSV hashes identify the exact input and output.

For regeneration, download the series matrices and platform SOFT files using the URLs in the provenance JSON files. Keep them locally in `data/`. Run `python -m scripts.prepare_geo_holdout` for GSE4987 and GSE15147, or `python -m scripts.prepare_geo_validation` for GSE28 and GSE13097. Those source files were downloaded on 2026-11-16. To rebuild the three cooperative confirmation matrices, call the latter script's `freeze_matrix` in a separate directory with the sample order from each provenance file. The GSE3431 platform hash refers to the GPL90 excerpt through `!platform_table_end`. [Holdout preparation](../scripts/prepare_geo_holdout.py) · [Probe mapping and export](../scripts/prepare_geo_validation.py)

## Local annotation cache

The KEGG analysis loads a dated yeast snapshot from `data/kegg_sce_20261116/`, using [genes.tsv](https://rest.kegg.jp/list/sce), [pathways.tsv](https://rest.kegg.jp/list/pathway/sce), [links.tsv](https://rest.kegg.jp/link/pathway/sce), and [release.txt](https://rest.kegg.jp/info/pathway). Use a separate dated directory for a new retrieval and pass matching `--snapshot` and `--retrieved-on` values to the analysis script. The script records content hashes. [KEGG analysis script](../scripts/analyze_kegg.py)
