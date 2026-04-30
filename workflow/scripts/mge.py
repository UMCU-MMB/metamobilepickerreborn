from pathlib import Path
from collections import defaultdict
import json
from typing import Dict
import argparse


def parse_args(argv=None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="")
    parser.add_argument(
        "--coverage",
        help="samtools coverage tsv outpout",
        type=Path,
        required=True,
    )
    parser.add_argument(
        "--plasclass",
        help="plasclass tsv outpout",
        type=Path,
        required=True,
    )
    parser.add_argument(
        "--isescan",
        help="isescan tsv output",
        type=Path,
        required=True,
    )
    parser.add_argument(
        "--deepvirfinder",
        help="deepvirfinder tsv output",
        type=Path,
        required=True,
    )
    parser.add_argument(
        "--abricate",
        help="abricate csv output",
        type=Path,
        required=True,
    )
    parser.add_argument(
        "--phage_cutoff",
        help="cutoff value for deepvirfinder score",
        type=float,
        default=0.95,
        required=False,
    )
    parser.add_argument(
        "--plasmid_cutoff",
        help="cutoff value for plasclass score",
        type=float,
        default=0.85,
        required=False,
    )
    parser.add_argument(
        "--output",
        help="name of output file",
        type=str,
        required=True,
    )

    return parser.parse_args(argv)


def make_contig() -> Dict:
    """Create empty contig dictionary."""
    return {
        "name": None,
        "alignment": {
            "length": None,
            "numreads": None,
            "covbases": None,
            "coverage": None,
            "meandepth": None,
            "meanbaseq": None,
            "meanmapq": None,
        },
        "plasmid_score": None,
        "phage_score": None,
        "abricate_hits": defaultdict(lambda: defaultdict(list)),
        "isescan_hits": defaultdict(list),
    }


def populate_contigs(contigs: defaultdict, cov_file: Path) -> defaultdict:
    with open(cov_file, "r", encoding="utf-8") as content:
        content.readline()  # skip header
        for line in content:
            line = line.strip().split("\t")
            name = line[0].strip("#")
            contigs[name]["name"] = name
            contigs[name]["alignment"]["length"] = line[2]
            contigs[name]["alignment"]["numreads"] = line[3]
            contigs[name]["alignment"]["covbases"] = line[4]
            contigs[name]["alignment"]["coverage"] = line[5]
            contigs[name]["alignment"]["meandepth"] = line[6]
            contigs[name]["alignment"]["meanbaseq"] = line[7]
            contigs[name]["alignment"]["meanmapq"] = line[8]
    return contigs


def parse_plasclass(
    contigs: defaultdict, file_path: Path, cutoff: float = 0.85
) -> defaultdict:
    with open(file_path, "r", encoding="utf-8") as content:
        for line in content:
            line = line.strip().split("\t")
            contig_name = line[0]
            score = float(line[1])
            if score >= cutoff:
                contigs[contig_name]["plasmid_score"] = score
    return contigs


def parse_deepvirfinder(
    contigs: defaultdict, file_path: Path, cutoff: float = 0.95
) -> defaultdict:
    with open(file_path, "r", encoding="utf-8") as content:
        content.readline()  # skip header
        for line in content:
            line = line.strip().split("\t")
            contig_name = line[0]
            score = float(line[3])
            if score >= cutoff:
                contigs[contig_name]["phage_score"] = score
    return contigs


def parse_abricate(
    contigs: defaultdict, file_path: Path, min_cov: float = 0.8, min_ident: float = 0.8
) -> defaultdict:
    with open(file_path, "r", encoding="utf-8") as content:
        content.readline()  # skip header
        for line in content:
            line = line.strip().split(",")
            name = line[1]
            gene = line[5]
            coverage = float(line[9])
            identity = float(line[10])
            database = line[11]

            if database == "resfinder":
                last_char = gene.rfind("_")
                gene = gene[:last_char]

            if coverage >= min_cov and identity >= min_ident:
                contigs[name]["abricate_hits"][database][gene].append(
                    {"start": line[2], "end": line[3], "strand": line[4]}
                )
    return contigs


def parse_ise(contigs: defaultdict, file_path: Path) -> defaultdict:
    with open(file_path, "r", encoding="utf-8") as content:
        content.readline()  # skip header
        for line in content:
            line = line.strip().split("\t")
            name = line[0]
            ise_name = line[2]
            is_start = line[3]
            is_stop = line[4]
            # TODO double check this logic
            if (
                int(contigs[name]["alignment"]["length"]) - int(is_stop) > 200
                or int(is_start) > 200
            ):
                contigs[name]["isescan_hits"][ise_name].append(
                    {
                        "start": is_start,
                        "end": is_stop,
                        "strand": line[17],
                        "type": line[21],
                    }
                )
    return contigs


def main():
    args = parse_args()

    empty_contigs = defaultdict(make_contig)
    contigs_aln = populate_contigs(empty_contigs, args.coverage)
    contigs_plasmid = parse_plasclass(
        contigs_aln, args.plasclass, args.plasmid_cutoff)
    contigs_phage = parse_deepvirfinder(
        contigs_plasmid, args.deepvirfinder, args.phage_cutoff
    )
    contigs_abricate = parse_abricate(contigs_phage, args.abricate)
    contigs_ise = parse_ise(contigs_abricate, args.isescan)

    with open(args.output, "w") as f:
        json.dump(contigs_ise, f, indent=4)


if __name__ == "__main__":
    main()
