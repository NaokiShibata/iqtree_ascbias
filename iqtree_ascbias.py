#!/usr/bin/env python3
"""Remove IQ-TREE invariant sites from a PHYLIP alignment for +ASC models."""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path


LOGGER = logging.getLogger(__name__)


IUPAC_BASES = {
    "A": frozenset("A"),
    "C": frozenset("C"),
    "G": frozenset("G"),
    "T": frozenset("T"),
    "U": frozenset("T"),
    "R": frozenset("AG"),
    "Y": frozenset("CT"),
    "S": frozenset("GC"),
    "W": frozenset("AT"),
    "K": frozenset("GT"),
    "M": frozenset("AC"),
    "B": frozenset("CGT"),
    "D": frozenset("AGT"),
    "H": frozenset("ACT"),
    "V": frozenset("ACG"),
    "N": frozenset(),
    "X": frozenset(),
    ".": frozenset(),
    "~": frozenset(),
    "!": frozenset(),
    "O": frozenset(),
    "?": frozenset(),
    "-": frozenset(),
}


def read_phylip(path: Path) -> tuple[list[str], list[str]]:
    """Read a sequential PHYLIP alignment."""
    lines = [line.rstrip() for line in path.read_text(encoding="utf-8").splitlines()]
    if not lines:
        raise ValueError(f"empty PHYLIP file: {path}")

    header = lines[0].split()
    if len(header) < 2:
        raise ValueError(f"invalid PHYLIP header in {path}: {lines[0]}")

    try:
        taxa_count = int(header[0])
        site_count = int(header[1])
    except ValueError as error:
        raise ValueError(f"invalid PHYLIP header in {path}: {lines[0]}") from error

    if taxa_count <= 0:
        raise ValueError(f"taxon count must be positive in {path}: {taxa_count}")
    if site_count <= 0:
        raise ValueError(f"site count must be positive in {path}: {site_count}")

    names: list[str] = []
    sequences: list[str] = []
    line_index = 1

    for _ in range(taxa_count):
        while line_index < len(lines) and not lines[line_index].strip():
            line_index += 1
        if line_index >= len(lines):
            raise ValueError(f"missing sequence rows in {path}")

        parts = lines[line_index].split()
        line_index += 1
        if len(parts) < 2:
            raise ValueError(f"invalid sequence row in {path}: {lines[line_index - 1]}")

        name = parts[0]
        sequence = "".join(parts[1:])

        while len(sequence) < site_count and line_index < len(lines):
            sequence += "".join(lines[line_index].split())
            line_index += 1

        if len(sequence) != site_count:
            raise ValueError(
                f"sequence length mismatch for {name}: expected {site_count}, found {len(sequence)}"
            )

        names.append(name)
        sequences.append(sequence.upper())

    return names, sequences


def possible_bases(char: str) -> frozenset[str]:
    try:
        return IUPAC_BASES[char.upper()]
    except KeyError as error:
        raise ValueError(f"unsupported alignment character: {char}") from error


def is_iqtree_invariant(column: list[str]) -> bool:
    """Return True when at least one unambiguous state can explain the whole site."""
    observed = [possible_bases(char) for char in column]
    observed = [bases for bases in observed if bases]
    if not observed:
        return True

    common = set(observed[0])
    for bases in observed[1:]:
        common &= set(bases)

    return bool(common)


def remove_invariant_sites(
    names: list[str],
    sequences: list[str],
) -> tuple[list[str], int, int]:
    if not sequences or not sequences[0]:
        raise ValueError("empty alignment: no taxa or no sites")
    site_count = len(sequences[0])
    keep_indexes = [
        index
        for index in range(site_count)
        if not is_iqtree_invariant([sequence[index] for sequence in sequences])
    ]

    if not keep_indexes:
        raise ValueError("no variable sites remain after removing invariant sites")

    filtered_sequences = [
        "".join(sequence[index] for index in keep_indexes) for sequence in sequences
    ]
    removed_count = site_count - len(keep_indexes)

    return filtered_sequences, len(keep_indexes), removed_count


def write_phylip(path: Path, names: list[str], sequences: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as handle:
        handle.write(f"{len(names)} {len(sequences[0])}\n")
        for name, sequence in zip(names, sequences):
            handle.write(f"{name} {sequence}\n")


def filter_phylip(input_path: Path, output_path: Path) -> tuple[int, int, int]:
    names, sequences = read_phylip(input_path)
    filtered_sequences, kept_count, removed_count = remove_invariant_sites(names, sequences)
    write_phylip(output_path, names, filtered_sequences)
    return len(names), kept_count, removed_count


def configure_logging(verbosity: int, quiet: bool, log_file: Path | None) -> None:
    if quiet:
        level = logging.ERROR
    elif verbosity >= 2:
        level = logging.DEBUG
    elif verbosity == 1:
        level = logging.INFO
    else:
        level = logging.WARNING

    handlers: list[logging.Handler] = [logging.StreamHandler()]
    if log_file is not None:
        log_file.parent.mkdir(parents=True, exist_ok=True)
        handlers.append(logging.FileHandler(log_file, encoding="utf-8"))

    logging.basicConfig(
        level=level,
        format="%(levelname)s: %(message)s",
        handlers=handlers,
    )


def parse_args(argv: list[str]) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Remove invariant sites from a sequential PHYLIP alignment before running "
            "IQ-TREE with a +ASC model."
        )
    )
    parser.add_argument(
        "-i",
        "--input",
        required=True,
        type=Path,
        help="input PHYLIP alignment",
    )
    parser.add_argument(
        "-o",
        "--output",
        required=True,
        type=Path,
        help="output PHYLIP alignment",
    )
    parser.add_argument(
        "-v",
        "--verbose",
        action="count",
        default=0,
        help="increase logging verbosity; use -vv for debug logs",
    )
    parser.add_argument(
        "-q",
        "--quiet",
        action="store_true",
        help="only log errors",
    )
    parser.add_argument(
        "--log-file",
        type=Path,
        help="write logs to this file in addition to stderr",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(sys.argv[1:] if argv is None else argv)
    configure_logging(args.verbose, args.quiet, args.log_file)

    try:
        LOGGER.info("Reading PHYLIP alignment: %s", args.input)
        taxa_count, kept_count, removed_count = filter_phylip(args.input, args.output)
    except Exception as error:
        LOGGER.error("%s", error)
        return 1

    LOGGER.warning(
        "Wrote %s: %d taxa, %d variable sites retained, %d invariant sites removed",
        args.output,
        taxa_count,
        kept_count,
        removed_count,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
