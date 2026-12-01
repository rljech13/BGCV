"""Resolve proteome aliases using full sequences and explicit annotation links.

Sequence identity can transfer an existing locus binding, but cannot establish
which of several loci encoding the same protein supplied an unbound accession.
No accession prefix or sequence-similarity heuristic is used here.
"""

from collections import defaultdict
from hashlib import sha256


def resolve_protein_loci(sequences, annotated_memberships):
    """Return memberships and an audit of previously unbound FASTA records.

    Inputs must already use the caller's validated sequence representation.
    Explicit annotation bindings are preserved. Multiple candidate loci remain
    a set, so callers must require a singleton before accepting a locus match.
    """
    memberships = {pid: set(genes) for pid, genes in annotated_memberships.items()}
    by_sequence = defaultdict(set)
    source_ids = defaultdict(list)
    for pid, sequence in sequences.items():
        if sequence and memberships.get(pid):
            by_sequence[sequence].update(memberships[pid])
            source_ids[sequence].append(pid)
    records = []
    for pid, sequence in sorted(sequences.items()):
        if memberships.get(pid):
            continue
        loci = by_sequence.get(sequence, set()) if sequence else set()
        if loci:
            memberships[pid] = set(loci)
        records.append(dict(
            protein_id=pid, sequence_sha256=sha256(sequence.encode()).hexdigest(),
            status=('exact_sequence_unique_locus' if len(loci) == 1 else
                    'exact_sequence_ambiguous_loci' if loci else 'unresolved'),
            candidate_genes=sorted(loci),
            annotation_linked_proteins=sorted(source_ids.get(sequence, []))))
    return memberships, records
