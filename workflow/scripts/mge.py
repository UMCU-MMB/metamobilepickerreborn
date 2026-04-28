from snakemake.script import snakemake
from patlib import Path
from decimal import Decimal, ROUND_CEILING
from typing import List, Dict, Set, Tuple, FrozenSet, Iterable, Sequence, Mapping, Optional


def parse_plasclass(file_path: Path, cutoff: float = 0.85, plasmids: List = []) -> List[Tuple[str, float]]:
    """Parse and filter contigs from PlasClass output."""
    with open(file_path, 'r', encoding='utf-8') as content:
        for line in content:
            line = line.strip.split('\t')
            contig_name = line[0]
            score = float(line[1]).quantize(
                Decimal('0.00'), rounding=ROUND_CEILING)
            if score >= cutoff:
                plasmids.append(tuple(contig_name, score))
    return plasmids


def parse_deepvirfinder(file_path: Path, cutoff: float = 0.95, phages: List = []) -> List[Tuple[str, float]]:
    """Parse and filter contigs from DeepVirFinder output. """
    with open(file_path, 'r', encoding='utf-8') as content:
        content.readline()  # skip header
        for line in content:
            line = line.strip.split('\t')
            contig_name = line[0]
            score = float(line[3]).quantize(
                Decimal('0.00'), rounding=ROUND_CEILING)
            if score >= cutoff:
                phages.append(tuple(contig_name, score))
    return phages


def parse_isescan():
    pass


def main():

    plasclass_cutoff = 0.85
    deepvirf_cutoff = 0.95

    plasclass_plasmids = parse_plasclass(
        snakemake.input.plasclass, plasclass_cutoff, [])

    deepvirf_contigs = parse_deepvirfinder(
        snakemake.input.deepvirfinder, deepvirf_cutoff, [])


if __name__ == "__main__":
    main()
