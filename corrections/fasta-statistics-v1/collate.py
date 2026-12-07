"""Join corrected retained-FASTA measurements to the recorded S1 and S10 data."""
import argparse
import csv
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd


CORRECTED = ["scaffold_N50", "scaffold_L50", "GC_content", "fraction_Ns", "number_of_gaps"]


def collate(published, directory):
    records = []
    for path in sorted(directory.glob("*.tsv")):
        with path.open() as stream:
            record, = csv.DictReader(stream, delimiter="\t")
        if path.stem != record["accession"]:
            raise ValueError(f"Accession mismatch in {path}")
        records.append(record)

    original = published.set_index("Assembly Accession", verify_integrity=True)
    replay = pd.DataFrame(records).set_index("accession", verify_integrity=True).apply(pd.to_numeric)
    if set(replay.index) != set(original.index):
        difference = set(replay.index) ^ set(original.index)
        raise ValueError(f"Incomplete cohort, accession difference {difference}")
    replay = replay.loc[original.index]

    for field in ["genome_size", "num_scaffolds", "longest_scaffold", "smallest_scaffold", "median_scaffold_length"]:
        if not replay[field].eq(original[field]).all():
            raise ValueError(f"Archived and rerun retained FASTA disagree on {field}")
    # Fractional means passed through Excel's finite precision.
    if not np.allclose(replay.mean_scaffold_length, original.mean_scaffold_length, rtol=1e-13, atol=0):
        raise ValueError("Archived and rerun retained FASTA disagree on mean scaffold length")
    if not replay.scaffold_L50.eq(original.scaffold_N50 + 1).all():
        raise ValueError("The published zero-based index disagrees with the new one-based L50")
    for field in CORRECTED:
        if field in original:
            replay["published_" + field] = original[field]
    replay[["UMAP1", "UMAP2", "sample"]] = original[["UMAP1", "UMAP2", "sample"]]
    return replay.sort_index()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tables")
    parser.add_argument("statistics", type=Path)
    parser.add_argument("output")
    args = parser.parse_args()
    with zipfile.ZipFile(args.tables) as archive, archive.open("adz5561_table_s1.xlsx") as member:
        s1 = pd.read_excel(member, skiprows=1)
    collate(s1, args.statistics).to_csv(args.output, sep="\t", index_label="accession")
