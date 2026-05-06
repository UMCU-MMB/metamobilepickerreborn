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
        "--amr_cutoff",
        help="Number of AMR hits required for a contig to pass",
        type=int,
        default=0,
        required=False,
    )
    parser.add_argument(
        "--filtered",
        help="name of filtered output file",
        type=str,
        required=True,
    )
    parser.add_argument(
        "--unfiltered",
        help="name of unfiltered output file",
        type=str,
        required=True,
    )
    parser.add_argument(
        "--contigs_out",
        help="name for output file containing passed contigs name",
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
        "isescan_hits": defaultdict(lambda: defaultdict(list)),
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


def parse_plasclass(contigs: defaultdict, file_path: Path) -> defaultdict:
    with open(file_path, "r", encoding="utf-8") as content:
        for line in content:
            line = line.strip().split("\t")
            contig_name = line[0]
            score = float(line[1])
            # filtering happens elsewhere
            contigs[contig_name]["plasmid_score"] = score
    return contigs


def parse_deepvirfinder(contigs: defaultdict, file_path: Path) -> defaultdict:
    with open(file_path, "r", encoding="utf-8") as content:
        content.readline()  # skip header
        for line in content:
            line = line.strip().split("\t")
            contig_name = line[0]
            score = float(line[3])
            # filtering happens elsewhere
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
            contig_name = line[0]
            ise_name = line[2]
            contigs[contig_name]["isescan_hits"][ise_name] = {
                "start": line[3],
                "end": line[4],
                "strand": line[17],
                "type": line[21],
            }
    return contigs


def filter_contigs(
    contigs: defaultdict,
    amr_cutoff: int = 0,
    plasmid_cutoff: float = 0.85,
    dpvf_cutoff: float = 0.95,
) -> defaultdict:
    failed_contigs = []
    for key, value in contigs.items():
        plasmid_score = contigs[key]["plasmid_score"]
        phage_score = contigs[key]["phage_score"]
        ise_count = len(contigs[key]["isescan_hits"])

        # Count AMR hits across all databases
        # DOES NOT COUNT DUPLICATES WITHIN A DATABASE!!
        databases = contigs[key]["abricate_hits"].keys()
        amr_count = 0
        for database in databases:
            for gene in contigs[key]["abricate_hits"][database]:
                amr_count += 1

        if amr_count < amr_cutoff:
            failed_contigs.append(key)
        elif (
            plasmid_score < plasmid_cutoff
            and phage_score < dpvf_cutoff
            and ise_count == 0
        ):
            failed_contigs.append(key)
        elif ise_count == 1:
            # if there is only 1 IS the contig should contain atleast 200bp
            # outside of the IS
            contig_size = int(contigs[key]["alignment"]["length"])

            ise = list(contigs[key]["isescan_hits"].keys())[0]
            is_start = int(contigs[key]["isescan_hits"][ise]["start"])
            is_end = int(contigs[key]["isescan_hits"][ise]["end"])
            right_flank_size = contig_size - is_end
            if right_flank_size < 200 and is_start < 200:
                failed_contigs.append(key)

    for contig_name in failed_contigs:
        del contigs[contig_name]
    return contigs


def main():
    args = parse_args()

    empty_contigs = defaultdict(make_contig)
    contigs_aln = populate_contigs(empty_contigs, args.coverage)
    contigs_plasmid = parse_plasclass(contigs_aln, args.plasclass)
    contigs_phage = parse_deepvirfinder(contigs_plasmid, args.deepvirfinder)
    contigs_abricate = parse_abricate(contigs_phage, args.abricate)
    contigs_ise = parse_ise(contigs_abricate, args.isescan)

    with open(args.unfiltered, "w") as f:
        json.dump(contigs_ise, f, indent=4)

    contigs_filtered = filter_contigs(
        contigs_ise, args.amr_cutoff, args.phage_cutoff, args.plasmid_cutoff
    )

    with open(args.filtered, "w") as f:
        json.dump(contigs_filtered, f, indent=4)

    with open(args.contigs_out, "w") as f:
        for contig_id in list(contigs_filtered.keys()):
            f.write(f"{contig_id}\n")


if __name__ == "__main__":
    main()
