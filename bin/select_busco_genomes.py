#!/usr/bin/env python3
"""Select representative genome FASTAs for BUSCO using GTDB-Tk taxonomy."""

import argparse
import csv
import sys
from pathlib import Path


def read_classifications(path):
    with path.open(encoding="utf-8", newline="") as summary:
        reader = csv.DictReader(summary, delimiter="\t")
        if not {"user_genome", "classification"}.issubset(reader.fieldnames or []):
            raise ValueError(f"{path}: expected user_genome and classification columns")
        classifications = {}
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"{path}:{reader.line_num}: inconsistent number of columns")
            genome = row["user_genome"]
            if not genome.strip() or genome in classifications:
                raise ValueError(f"{path}:{reader.line_num}: missing or duplicate genome ID {genome!r}")
            classifications[genome] = row["classification"].strip()
        return classifications


def select_genomes(directory, classification):
    classifications = read_classifications(classification)
    genomes = sorted(directory.glob("*.fa"))
    if not genomes:
        raise ValueError(f"{directory}: expected at least one representative genome")

    selected = Path("busco_genomes")
    included = 0
    missing = []
    with Path("busco_routing.tsv").open("w", encoding="utf-8", newline="") as routing:
        writer = csv.writer(routing, delimiter="\t", lineterminator="\n")
        writer.writerow(["bin_id", "classification", "busco_decision"])
        for genome in genomes:
            genome_id = genome.stem
            taxonomy = classifications.get(genome_id, "")
            if taxonomy.split(";", 1)[0].strip() == "d__Bacteria":
                writer.writerow([genome_id, taxonomy, "skip_bacterial"])
                continue
            included += 1
            if not taxonomy:
                missing.append(genome_id)
            writer.writerow([genome_id, taxonomy, "run" if taxonomy else "run_no_classification"])
            selected.mkdir(exist_ok=True)
            (selected / genome.name).symlink_to(genome.resolve(strict=True))
    if not included:
        Path("NO_FILE").touch(exist_ok=False)

    print(f"BUSCO selection: {included} of {len(genomes)} representative genomes")
    if missing:
        print(f"BUSCO will check {len(missing)} representatives with missing classifications; see busco_routing.tsv")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("representatives", type=Path)
    parser.add_argument("classification", type=Path)
    args = parser.parse_args()
    try:
        select_genomes(args.representatives, args.classification)
    except (OSError, ValueError) as error:
        sys.exit(str(error))


if __name__ == "__main__":
    main()
