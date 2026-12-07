# Corrected retained-FASTA statistics for Table S1 and Fig. S10

All 5,821 versioned accessions in Table S1 were remeasured from the archived, chromosome-filtered FASTAs for those accession versions. Use the accession to join the corrected values to S1. The table includes the published values for comparison, the original sample identifier and both published UMAP coordinates. [Corrected S1 fields](table_s1_retained_fasta.tsv) · [Corrected Fig. S10 overlays](fig_s10_retained_fasta.pdf)

The 122,672 retained FASTA records contain 6,315,453,249,536 bp in total. Fractional changes in the table below use an absolute tolerance of 10⁻¹².

| Metric | Published | Corrected | Assemblies with differing values |
| --- | ---: | ---: | ---: |
| Median retained scaffold N50 | 7 (zero-based index) | 39,663,708 bp | 5,821 |
| Median retained scaffold L50 | — | 8 records | Newly reported |
| Continuous gaps across all assemblies | 4,177,789,924 | 49,652,569 | 5,749 |
| Median GC content | 24.7052% | 38.5560% | 5,821 |
| Median fraction of Ns | 0.0079134% | 0.0079134% | 0 |

## Definitions

- **Scaffold N50** is the length in bases of the record that first brings the cumulative length to at least half the retained total after records are sorted longest first. **Scaffold L50** counts the records through that point, starting at one. The published derived `scaffold_N50` held a zero-based index. S1 also carries a distinct NCBI assembly N50 for submitted scaffolds.
- **Number of gaps** counts each continuous run of at least ten Ns in a FASTA record once, including runs spanning wrapped lines. Boundaries between FASTA records terminate a run. The original implementation counted nonoverlapping blocks of ten Ns within each run.
- **GC content** divides all G and C bases by all retained bases, including Ns and other ambiguous bases. The original field counted uppercase G and C and averaged per-record fractions, giving each chromosome record the same weight. **Fraction Ns** divides the number of Ns by the same total span. Both corrected base counts are case-insensitive.

The original record counts, total spans, shortest and longest record lengths, and median and mean record lengths agree for every assembly. The original zero-based index plus one agrees with the corrected L50 for every assembly.

## Fig. S10 and downstream use

The four corrected overlays show scaffold N50 in Mb (A), gaps (B), GC percentage (C) and N percentage (D). Each point uses the corresponding sample's published UMAP coordinates. A and B have color scales linear up to one unit and logarithmic above one. C and D have linear color scales. The plots use the retained FASTA for both assembly size and base content.

EGT's FASTA summary populates S1 and its plotting function reads these fields to color the existing embedding in S10. Among the supplementary workbook headers in the published ZIP, these four fields occur in S1 alone. The nine-stage analysis scripts in this repository take inputs such as marker locations and phylogenetic trees and contain no references to these FASTA metrics. This replay recomputes the metadata and redraws the four overlays. [Original statistic calculation](https://github.com/conchoecia/egt/blob/d135408071ed733ac605dbd5ea5412540f6fef9c/src/egt/annotate_sample_df.py#L222-L276) · [EGT overlay fields](https://github.com/conchoecia/egt/blob/d135408071ed733ac605dbd5ea5412540f6fef9c/src/egt/phylotreeumap_plotdfs.py#L950-L960) · [Published analysis stages](../../pipeline/README.md)

## Reproduce

Use the supplementary Tables S1 to S15 and S17 ZIP (`bb41b60490698e06227e55778289b459bc888b3724a2b17d3ddfa159c74fc294` SHA-256), the [accession manifest](inputs.tsv) and the archived Chrombase directory containing both `GenDB_annotated_chr` and `GenDB_unannotated_chr`. The manifest records each accession.version, source directory and published retained span in bases. For each assembly the replay reads its `.chr.fasta.gz`. It checks the retained span against S1 before writing a result. [Supplementary data](https://doi.org/10.1126/sciadv.adz5561)

Run these commands from this directory in an environment with Python, pandas, numpy, openpyxl, matplotlib and EGT containing the [corrected FASTA statistics](https://github.com/conchoecia/egt/blob/fc263a5c9136cdb06085aaad1030be37bf15b117/src/egt/fasta_stats.py). The EGT implementation used here has SHA-256 `ff632dec46d5d091bd96b8724018fdccc576c307b74504e0e1882789f3a7e048`. For a parallel replay, use the same `--shards N` for each run and a distinct `--shard` from zero through N−1. Collation requires all 5,821 accessions.

```sh
python recompute.py inputs.tsv "$CHROMBASE_DATABASE" stats
python collate.py sciadv.adz5561_tables_s1_to_s15_and_s17.zip stats table_s1_retained_fasta.tsv
python overlays.py table_s1_retained_fasta.tsv fig_s10_retained_fasta.pdf
```
