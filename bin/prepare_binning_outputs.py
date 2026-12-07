#!/usr/bin/env python3
"""Publish stable genome names and retain records unassigned by binning."""

import argparse
import csv
import gzip
import re
import sys
from pathlib import Path


def fasta_records(path):
    """Yield first-token IDs and exact FASTA records, including line endings."""
    with path.open("rb") as stream:
        compressed = stream.read(2) == b"\x1f\x8b"
        stream.seek(0)
        if compressed:
            with gzip.GzipFile(fileobj=stream) as uncompressed:
                yield from parse_fasta(uncompressed, path)
        else:
            yield from parse_fasta(stream, path)


def parse_fasta(stream, path):
    identifier = None
    record = []
    seen = set()
    for line in stream:
        if line.startswith(b">"):
            if identifier is not None:
                yield identifier, record
            fields = line[1:].split()
            if not fields:
                raise ValueError(f"{path}: empty FASTA identifier")
            identifier = fields[0]
            if identifier in seen:
                raise ValueError(f"{path}: duplicate FASTA identifier {identifier!r}")
            seen.add(identifier)
            record = [line]
        elif identifier is not None:
            record.append(line)
        elif line.strip():
            raise ValueError(f"{path}: content before the first FASTA header")
    if identifier is not None:
        yield identifier, record


def bin_id(origin, source):
    suffix = ".fa.gz" if source.name.endswith(".fa.gz") else ".fa"
    stem = source.name[:-len(suffix)]
    # Escape everything outside this set, including the escape character.
    # A reversible encoding avoids collisions from punctuation replacement.
    allowed = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789.-"
    escaped = "".join(chr(byte) if byte in allowed else f"_{byte:02X}"
                      for byte in stem.encode("utf-8"))
    return f"{origin}__{escaped}"


def candidate_paths(origin, directory):
    if "semibin" in origin:
        return sorted(directory.glob("*.fa.gz"))
    paths = sorted(directory.glob("*.fa"))
    if origin.endswith("metabat"):
        # MetaBAT2's numbered genomes share a directory with optional FASTA sidecars.
        sidecars = {"metabat.unbinned.fa", "metabat.lowDepth.fa", "metabat.tooShort.fa"}
        paths = [path for path in paths if path.name not in sidecars]
        for path in paths:
            if not re.fullmatch(r"metabat\.[0-9]+\.fa", path.name):
                raise ValueError(f"{path}: unexpected MetaBAT2 genome filename")
    return paths


def write_bin(source, dest, allowed_ids):
    count = 0
    assigned = set()
    with dest.open("xb") as output:
        for identifier, record in fasta_records(source):
            if identifier not in allowed_ids:
                raise ValueError(f"{source}: FASTA identifier {identifier!r} is absent from its input")
            output.writelines(record)
            assigned.add(identifier)
            count += 1
    if not count:
        raise ValueError(f"{source}: candidate genome FASTA contains no records")
    return assigned


def prepare(args):
    assembly_ids = {identifier for identifier, _ in fasta_records(args.assembly)}
    unbinned_input = args.assembly
    unbinned_input_ids = assembly_ids
    if args.reject_dir:
        rejects = sorted(args.reject_dir.glob("*_non_eukaryotic.fasta"))
        if len(rejects) > 1:
            raise ValueError(f"{args.reject_dir}: multiple REMAG filter-reject FASTAs")
        unbinned_input = rejects[0] if rejects else None
        unbinned_input_ids = set()
        if unbinned_input is not None:
            for identifier, _ in fasta_records(unbinned_input):
                if identifier not in assembly_ids:
                    raise ValueError(f"{unbinned_input}: FASTA identifier {identifier!r} is absent from the assembly")
                unbinned_input_ids.add(identifier)

    genome_dir = Path("genome_bins")
    unbinned_dir = Path("unbinned")
    genome_dir.mkdir()
    unbinned_dir.mkdir()

    assigned = set()
    genome_count = 0
    with Path("bin_manifest.tsv").open("w", encoding="utf-8", newline="") as manifest:
        writer = csv.writer(manifest, delimiter="\t", lineterminator="\n")
        writer.writerow(["sample", "bin_id", "origin", "source_basename"])
        for origin, directory in sorted(args.candidate):
            secondary = origin.startswith("remag_reject_")
            input_ids = unbinned_input_ids if secondary else assembly_ids
            for source in candidate_paths(origin, Path(directory)):
                identifier = bin_id(origin, source)
                identifiers = write_bin(source, genome_dir / f"{identifier}.fa", input_ids)
                if args.reject_dir and not secondary and identifiers & unbinned_input_ids:
                    raise ValueError(f"{source}: REMAG genome contains IDs from the filter-reject FASTA")
                if not args.reject_dir or secondary:
                    assigned.update(identifiers)
                writer.writerow([args.sample, identifier, origin, source.name])
                genome_count += 1

    count = 0
    with (unbinned_dir / "unbinned.fa").open("wb") as output:
        if unbinned_input is not None:
            # Use original assembly records even when REMAG rewrites FASTA formatting.
            for identifier, record in fasta_records(args.assembly):
                if identifier in unbinned_input_ids and identifier not in assigned:
                    output.writelines(record)
                    count += 1

    genome_route = "eligible_for_drep" if genome_count else "skipped_no_candidates"
    Path("binning_counts.tsv").write_text(
        "genome_candidates\tunbinned_contigs\tgenome_route\n"
        f"{genome_count}\t{count}\t{genome_route}\n", encoding="utf-8"
    )
    print(f"{args.sample}: {genome_count} genome candidates, {count} unbinned contigs")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--assembly", required=True, type=Path)
    parser.add_argument("--candidate", nargs=2, action="append", required=True, metavar=("ORIGIN", "DIRECTORY"))
    parser.add_argument("--reject-dir", type=Path)
    args = parser.parse_args()
    try:
        prepare(args)
    except (OSError, ValueError) as error:
        sys.exit(f"{args.sample}: {error}")


if __name__ == "__main__":
    main()
