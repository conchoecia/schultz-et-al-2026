# Accession membership of Tables S1, S2 and S4

The two final Chrombase lists dated September 6, 2025 contain 5,821 assembly accessions across 4,454 NCBI taxon IDs. The public-annotation route supplied 1,089 assemblies and the protein-projection route supplied 4,732. These accession versions and routes agree with Table S1. All 5,821 sample identifiers also appear in Table S4. [Accession membership and recorded decisions](membership.tsv)

Table S2 contains 5,674 of those assemblies. The archived step-4 analysis found another 147 samples in the reciprocal-best-hit inputs whose taxon IDs were absent from the calibrated tree. Every missing sample and taxon ID in S2 matches that exclusion log. The log records a mismatch between the calibrated tree and custom phylogeny nodes and the exclusion of these samples to avoid topology conflicts. [Archived step-4 exclusions](calibrated_tree_exclusions.tsv) · [Archived analysis workflow](https://doi.org/10.5061/dryad.m905qfvbv)

## Reproduce the comparison

Download the supplementary Tables S1 to S15 and S17 ZIP from the paper and run the following from this directory. The script checks the paired sample and taxon IDs in S2, the S4 sample IDs, and the assembly accessions and annotation routes in S1 against the compact [input list](../fasta-statistics-v1/inputs.tsv). [Supplementary data for the paper](https://doi.org/10.1126/sciadv.adz5561)

```sh
python replay.py sciadv.adz5561_tables_s1_to_s15_and_s17.zip membership.tsv
```

To repeat the comparison from the original Chrombase download lists, append `--archived-manifests annotated_chr_notembargoed_20250906.tsv unannotated_chr_notembargoed_humanfilt_20250906.tsv`. Both inputs produce the same membership table.

| Source file | SHA-256 |
| --- | --- |
| Supplementary tables ZIP | `bb41b60490698e06227e55778289b459bc888b3724a2b17d3ddfa159c74fc294` |
| September 6 annotated manifest | `51e5fc876294a9f9c0f8de4616eff8f3d588df3a19e7fb1b7d0b05edb5a72174` |
| September 6 unannotated, human-filtered manifest | `98f4350c6ca99802ce04f5c5a0a38ad291e663e0960687268115e006b180e52d` |
