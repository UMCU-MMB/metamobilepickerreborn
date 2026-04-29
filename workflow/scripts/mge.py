from pathlib import Path
from decimal import Decimal, ROUND_CEILING
from collections import defaultdict
import json
import yaml
from typing import List, Dict, Set, Tuple, FrozenSet, Iterable, Sequence, Mapping, Optional


def make_contig():
    """Create empty contig dictionary."""
    return {
        'name': None,
        'alignment': {
            'length': None,
            'numreads': None,
            'covbases': None,
            'coverage': None,
            'meandepth': None,
            'meanbaseq': None,
            'meanmapq': None,
        },
        'plasmid_score': None,
        'phage_score': None,
        'abricate_hits': defaultdict(list),
        'ise_hits': defaultdict(list),
    }


def populate_contigs(contigs: defaultdict, cov_file: Path) -> defaultdict:
    with open(cov_file, 'r', encoding='utf-8') as content:
        content.readline()  # skip header
        for line in content:
            line = line.strip().split('\t')
            name = line[0].strip('#')
            contigs[name]['name'] = name
            contigs[name]['alignment']['length'] = line[2]
            contigs[name]['alignment']['numreads'] = line[3]
            contigs[name]['alignment']['covbases'] = line[4]
            contigs[name]['alignment']['coverage'] = line[5]
            contigs[name]['alignment']['meandepth'] = line[6]
            contigs[name]['alignment']['meanbaseq'] = line[7]
            contigs[name]['alignment']['meanmapq'] = line[8]
    return contigs


def parse_plasclass(contigs: defaultdict, file_path: Path, cutoff: float = 0.85) -> defaultdict:
    with open(file_path, 'r', encoding='utf-8') as content:
        for line in content:
            line = line.strip().split('\t')
            contig_name = line[0]
            score = Decimal(line[1]).quantize(
                Decimal('0.00'), rounding=ROUND_CEILING)
            if score >= cutoff:
                contigs[contig_name]['plasmid_score'] = score
    return contigs


def parse_deepvirfinder(contigs: defaultdict, file_path: Path, cutoff: float = 0.95) -> defaultdict:
    with open(file_path, 'r', encoding='utf-8') as content:
        content.readline()  # skip header
        for line in content:
            line = line.strip().split('\t')
            contig_name = line[0]
            score = Decimal(line[3]).quantize(
                Decimal('0.00'), rounding=ROUND_CEILING)
            if score >= cutoff:
                contigs[contig_name]['phage_score'] = score
    return contigs


def parse_abricate(contigs: defaultdict, file_path: Path, min_cov: float = 0.8, min_ident: float = 0.8) -> defaultdict:
    with open(file_path, 'r', encoding='utf-8') as content:
        content.readline()  # skip header
        for line in content:
            line = line.strip().split(',')
            name = line[1]
            gene = line[5]
            coverage = float(line[9])
            identity = float(line[10])
            if coverage >= min_cov and identity >= min_ident:
                contigs[name]['abricate_hits'][gene].append(
                    {'start': line[2], 'end': line[3], 'strand': line[4]})
    return contigs


def parse_ise(contigs: defaultdict, file_path: Path) -> defaultdict:
    with open(file_path, 'r', encoding='utf-8') as content:
        content.readline()  # skip header
        for line in content:
            line = line.strip().split('\t')
            name = line[0]
            ise_name = line[2]
            is_start = line[3]
            is_stop = line[4]
            # TODO double check this logic
            if int(contigs[name]['alignment']['length']) - int(is_stop) > 200 or int(is_start) > 200:
                contigs[name]['ise_hits'][ise_name].append(
                    {'start': is_start, 'end': is_stop, 'strand': line[17], 'type': line[21]})
    return contigs


class DecimalToStringEncoder(json.JSONEncoder):
    def default(self, obj):
        if isinstance(obj, Decimal):
            return str(obj)
        return super().default(obj)


def convert_to_serializable(obj):
    """Recursively convert Python objects to YAML-safe types."""
    if isinstance(obj, defaultdict):
        return {k: convert_to_serializable(v) for k, v in obj.items()}
    elif isinstance(obj, dict):
        return {k: convert_to_serializable(v) for k, v in obj.items()}
    elif isinstance(obj, list):
        return [convert_to_serializable(i) for i in obj]
    elif isinstance(obj, Decimal):
        return str(obj)  # Preserve precision
    elif callable(obj):
        return f"<function: {obj.__name__}>"  # Or skip entirely
    else:
        return obj


def main():

    sample_cov = '/home/dogukan/work/metamobilepickerreborn/dev/test_reads_10k/04_mapreads/test_reads_10k_coverage.tsv'
    abricate_path = '/home/dogukan/work/metamobilepickerreborn/dev/test_reads_10k/05_abricate/test_reads_10k_resfinder.csv'
    deepvirfinder_path = '/home/dogukan/work/metamobilepickerreborn/dev/test_reads_10k/05_deepvirfinder/test_reads_10k_deepvirfinder.tsv'
    isescan_path = '/home/dogukan/work/metamobilepickerreborn/dev/test_reads_10k/05_isescan/test_reads_10k_isescan.tsv'
    plasclass_path = '/home/dogukan/work/metamobilepickerreborn/dev/test_reads_10k/05_plasclass/test_reads_10k_plasclass.tsv'

    empty_contigs = defaultdict(make_contig)
    contigs_aln = populate_contigs(empty_contigs, sample_cov)
    contigs_plasmid = parse_plasclass(contigs_aln, plasclass_path)
    contigs_phage = parse_deepvirfinder(
        contigs_plasmid, deepvirfinder_path)
    contigs_abricate = parse_abricate(contigs_phage, abricate_path)
    contigs_ise = parse_ise(contigs_abricate, isescan_path)

    # for key, value in contigs_ise.items():
    #     print(key, value, '\n')

    with open("output.json", "w") as f:
        json.dump(contigs_ise, f, cls=DecimalToStringEncoder)

    clean_contigs = convert_to_serializable(contigs_ise)
    with open("output.yaml", "w") as f:
        yaml.safe_dump(clean_contigs, f, sort_keys=False)


if __name__ == "__main__":
    main()
