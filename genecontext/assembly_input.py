"""Exact chromosome-name equivalence from an official NCBI assembly report."""
from pathlib import Path
import re


def assembly_report(row):
    if row.get('assembly_report'):
        path = Path(row['assembly_report'])
        if not path.is_file():
            raise ValueError('Assembly report is unavailable')
        return path
    candidates = set()
    for key in ['gff3', 'fasta', 'protein']:
        if row.get(key):
            candidates.update(Path(row[key]).parent.glob('*_assembly_report.txt'))
    accession = re.search(r'GC[AF]_\d+\.\d+', row.get('assembly_accession') or row['genome_id'])
    if accession:
        candidates = {p for p in candidates if accession[0] in p.name}
    if len(candidates) > 1:
        raise ValueError('Several possible assembly reports; specify the matching assembly_report column')
    return next(iter(candidates), None)


def canonical_contigs(report):
    """Prefer the report's RefSeq accession, then GenBank; never infer chr names."""
    if report is None:
        return {}, {}
    mapping, lengths = {}, {}
    with Path(report).open() as stream:
        for line in stream:
            if line.startswith('#') or not line.strip():
                continue
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 9:
                raise ValueError('Malformed NCBI assembly report')
            names = [fields[i] for i in [6, 4, 0] + ([9] if len(fields) > 9 else [])
                     if fields[i] not in {'na', '-', ''}]
            if not names or int(fields[8]) <= 0:
                raise ValueError('Invalid assembly sequence identity/length')
            target, length = names[0], int(fields[8])
            for name in dict.fromkeys(names):
                if name in mapping and (mapping[name] != target or lengths[target] != length):
                    raise ValueError('Ambiguous assembly sequence alias: ' + name)
                mapping[name] = target
            lengths[target] = length
    return mapping, lengths
