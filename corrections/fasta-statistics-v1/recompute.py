"""Recompute retained-FASTA statistics for a manifest or one disjoint shard."""
import argparse
import csv
import os
import sys
import tempfile
from pathlib import Path

from egt.fasta_stats import fasta_statistics


def write_result(final, accession, stats):
    stream = tempfile.NamedTemporaryFile("w", dir=final.parent, delete=False)
    temporary = Path(stream.name)
    try:
        with stream:
            writer = csv.DictWriter(stream, fieldnames=["accession", *stats], delimiter="\t")
            writer.writeheader()
            writer.writerow(dict(accession=accession, **stats))
        os.replace(temporary, final)
    finally:
        temporary.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path, help="TSV of accession, route and published_retained_bp")
    parser.add_argument("database", type=Path, help="parent of both GenDB build directories")
    parser.add_argument("output", type=Path)
    parser.add_argument("--shards", type=int, default=1)
    parser.add_argument("--shard", type=int, default=0)
    args = parser.parse_args()
    if not 0 <= args.shard < args.shards:
        parser.error("shard must be in [0, shards)")
    args.output.mkdir(exist_ok=True, parents=True)
    with args.manifest.open() as stream:
        samples = list(csv.DictReader(stream, delimiter="\t"))
    if len({row["accession"] for row in samples}) != len(samples):
        parser.error("duplicate accession in manifest")

    failures = 0
    for row in samples[args.shard::args.shards]:
        accession, route = row["accession"], row["route"]
        if route not in ("annotated", "unannotated"):
            raise ValueError(f"Unknown annotation route for {accession}")
        fasta = (args.database / f"GenDB_{route}_chr" / "odp_ncbi_genome_db/output/source_data" /
                 f"{route}_genomes" / accession / f"{accession}.chr.fasta.gz")
        try:
            stats = fasta_statistics(fasta)
            if int(row["published_retained_bp"]) != stats["genome_size"]:
                raise ValueError("Retained span differs from Table S1")
            write_result(args.output / (accession + ".tsv"), accession, stats)
        except (OSError, EOFError, ValueError) as error:
            print(accession, error, file=sys.stderr, flush=True)
            failures += 1
    return bool(failures)


if __name__ == "__main__":
    sys.exit(main())
