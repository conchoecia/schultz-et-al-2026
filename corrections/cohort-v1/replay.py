"""Reconstruct published cohort membership from accession- and taxon-level evidence."""
import argparse
import zipfile
from pathlib import Path

import pandas as pd


ACCESSION = "Assembly Accession"
HERE = Path(__file__).resolve().parent


def read_routes(manifests):
    if manifests:
        frames = []
        for path, route in zip(manifests, ["downloaded", "projected"]):
            frames.append(pd.read_csv(path, sep="\t", usecols=[ACCESSION]).assign(route=route))
        return pd.concat(frames, ignore_index=True)
    path = HERE.parent / "fasta-statistics-v1" / "inputs.tsv"
    routes = pd.read_csv(path, sep="\t", usecols=["accession", "route"])
    routes["route"] = routes.route.map({"annotated": "downloaded", "unannotated": "projected"})
    if routes.route.isna().any():
        raise ValueError("Unknown annotation route in input accession list")
    return routes.rename(columns={"accession": ACCESSION})


def replay(tables, manifests, exclusion_log):
    fields = [
        "sample", ACCESSION, "taxid", "Assembly BioSample Accession",
        "Assembly Paired Assembly Accession", "Assembly Linked Assembly Accession",
        "Assembly Linked Assembly Type", "from_rbh",
    ]
    with zipfile.ZipFile(tables) as archive:
        def read(number, columns):
            with archive.open(f"adz5561_table_s{number}.xlsx") as member:
                return pd.read_excel(member, skiprows=1, usecols=columns)

        s1 = read(1, fields)
        s2 = read(2, ["species", "taxid"]).rename(columns={"species": "sample"})
        s4 = read(4, ["sample"])

    routes = read_routes(manifests)
    if s1[ACCESSION].duplicated().any() or s1["sample"].duplicated().any() or routes[ACCESSION].duplicated().any():
        raise ValueError("Duplicate sample or assembly in the intake cohort")
    if set(s1[ACCESSION]) != set(routes[ACCESSION]) or set(s1["sample"]) != set(s4["sample"]) or s4["sample"].duplicated().any():
        raise ValueError("S1, S4 and the archived download cohort disagree")
    out = routes.merge(s1, on=ACCESSION, validate="one_to_one")
    if not out.route.eq(out.from_rbh.map({True: "projected", False: "downloaded"})).all():
        raise ValueError("Annotation routes differ between S1 and the manifests")

    exclusions = pd.read_csv(exclusion_log, comment="#", sep="\t", names=["sample", "taxid"])
    membership = out["sample"].isin(s2["sample"])
    identity = ["sample", "taxid"]
    for observed, subset in [(s2, out[membership]), (exclusions, out[~membership])]:
        if observed["sample"].duplicated().any() or set(observed[identity].itertuples(index=False, name=None)) != set(subset[identity].itertuples(index=False, name=None)):
            raise ValueError("S2 membership differs from the recorded step-4 calibrated-tree exclusions")
    out["S1"] = True
    out["S4"] = True
    out["S2"] = membership
    out["S2_reason"] = membership.map({True: "retained", False: "step 4: taxon missing from calibrated tree"})
    return out.drop(columns="from_rbh").sort_values(ACCESSION)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tables_zip")
    parser.add_argument("output")
    parser.add_argument("--archived-manifests", nargs=2, metavar=("ANNOTATED_TSV", "UNANNOTATED_TSV"),
                        help="Read the original September selection tables instead of the compact input list.")
    args = parser.parse_args()
    result = replay(args.tables_zip, args.archived_manifests, HERE / "calibrated_tree_exclusions.tsv")
    result.to_csv(args.output, sep="\t", index=False)
