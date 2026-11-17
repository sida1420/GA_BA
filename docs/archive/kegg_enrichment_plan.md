# KEGG enrichment for the fresh yeast studies

Use all 16 saved biclusters from the fresh validation. The input grid contains
two methods, four optimizer seeds and the GSE28 and GSE13097 yeast subsets.
Each matrix's background is the complete set of 256 ORFs that the optimizers
could select. Read the gene memberships separately from the selected condition
IDs. Verify both exports against the saved optimization artifacts.

Download and retain a local academic-use snapshot of KEGG's budding yeast
reference annotations (`sce`). Store the catalog of recognized KEGG genes,
pathway names, pathway membership links, and PATHWAY release information.
Match exact systematic ORF IDs. Report recognized IDs and the subset linked
to at least one pathway. Keep the 256-gene background and all selected genes
in their original denominators. Genes without a pathway record contribute
zero recorded pathway memberships.

Test every yeast pathway with at least three background members. Include
pathways with zero selected overlap in the multiple-testing family. For
background size N, pathway size K within the background, selected count n,
and observed overlap k, use the right-tail hypergeometric probability
P(X ≥ k). Report expected overlap nK/N and fold enrichment k/(nK/N).
Adjust the entire set of tests across both studies, methods, and all seeds
using Benjamini–Yekutieli at 0.05 to account for dependence among overlapping
pathways and repeated searches. Freeze this protocol before inspecting results.

Save the full test table, mapping coverage, and pathway recurrence across
optimizer seeds. Report the strongest results with adjusted probabilities
and overlapping ORFs. The seeds are repeated searches on each matrix and
provide a stability check. The tests characterize annotated gene membership
in selected biclusters and do not measure pathway activity or direction.

Build a shared offline report and a Chapter 4.5 draft from cached inputs.
Use a separate analysis script to preserve the frozen optimizer source hash.
Verify the exact probabilities with tests and use an independent review of
the results and exports.

## Results

The 16 biclusters yielded 416 tests, including 285 with zero overlap. GSE28
contributed 28 pathways per run and GSE13097 contributed 24. Twenty tests
had raw p below 0.05. The global adjustment gave 1.00 for every test.

The smallest raw p was 0.007602 for the GSE28 metabolic pathways map
`sce01100`, with eight of 22 selected genes overlapping versus 3.27
expected. Seven runs across both methods tied with the same eight ORFs.
GSE13097's strongest result was yeast autophagy `sce04138` for scaled
bat-only seed 211, with two genes overlapping versus 0.246 expected and
raw p of 0.018339. Both results had adjusted p of 1.00.
[Metabolic pathways map](https://www.kegg.jp/pathway/sce01100) · [Yeast autophagy](https://www.kegg.jp/pathway/sce04138)

The background catalog matched 236 of 256 GSE28 ORFs and 243 of 256
GSE13097 ORFs by exact ID. Counts with a pathway link were 108 and 100.
The eligible backgrounds and all selected genes remained in their original
denominators. KEGG reference annotations and the restricted gene subsets
limit the scope of the biological interpretation.

## Verification

The full suite passed 448 tests. Independent review reconstructed the 16
biclusters, both backgrounds and all 104 recurrence rows. Exact integer
hypergeometric counts and rational Benjamini–Yekutieli calculations
reproduced all 416 probabilities. The shared report rebuilt with network
access and all optimizer entry points blocked. The final report shows the
recurrence table and separates seed markers vertically.
[Artifact audit](../../results/optimizer_study/kegg_validation/artifact_audit.json)

[Shared report](../../results/optimizer_study/kegg_validation/report.html) · [Chapter 4.5 draft](../kegg_enrichment_results.md)

[KEGG REST API](https://www.kegg.jp/kegg/rest/) · [Yeast reference](https://www.kegg.jp/kegg-bin/show_organism?org=sce)
[SciPy hypergeometric distribution](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.hypergeom.html) · [SciPy FDR adjustment](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.false_discovery_control.html)
