"""Adapt GTF gene and transcript identifiers to the existing GFF3 readers."""
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path
import re
from urllib.parse import quote

from .sequence import open_text


def resolve_annotation(row, directory):
    """Keep the historical gff3 path key used by sealed evidence."""
    paths = {str((directory / row[key]).resolve())
             for key in ("annotation", "gff3", "gtf") if row.get(key)}
    if len(paths) > 1:
        raise ValueError(f"Conflicting annotation paths for {row['genome_id']}")
    row["gff3"] = next(iter(paths), "")
    row.pop("annotation", None)
    row.pop("gtf", None)


def is_gtf(path):
    return Path(path).name.lower().endswith((".gtf", ".gtf.gz"))


def product_aliases(attrs, kind):
    identifier = attrs.get(f"{kind}_id")
    if not identifier:
        return set()
    version = attrs.get(f"{kind}_version")
    return {identifier, f"{identifier}.{version}"} if version else {identifier}


_ATTRIBUTE = re.compile(r'\s*([^\s;]+)\s+(?:"((?:[^"\\]|\\.)*)"|([^\s;"]+))\s*(?:;|$)')
_MODEL_FEATURES = {"exon", "CDS", "start_codon", "stop_codon", "UTR",
                   "five_prime_utr", "three_prime_utr"}


def _gtf_attributes(raw, location):
    attrs = {}
    while raw.strip() and not raw.lstrip().startswith("#"):
        match = _ATTRIBUTE.match(raw)
        if not match:
            raise ValueError(f"{location}: invalid GTF attributes")
        key, quoted, plain = match.groups()
        value = re.sub(r'\\(["\\])', r'\1', quoted) if quoted is not None else plain
        if key in {"gene_id", "transcript_id"} and key in attrs and attrs[key] != value:
            raise ValueError(f"{location}: conflicting {key} attributes")
        attrs.setdefault(key, value)
        raw = raw[match.end():]
    return attrs


def _line(fields, attrs):
    encoded = ";".join(f"{quote(key, safe='')}={quote(value, safe='')}"
                       for key, value in attrs.items())
    return "\t".join([*fields[:8], encoded]) + "\n"


@dataclass
class _Parent:
    fields: list
    attrs: dict
    gene: str
    lower: int
    upper: int
    declared: tuple | None = None

    def line(self, identifier):
        bounds = self.declared or (self.lower, self.upper)
        if not bounds[0] <= self.lower <= self.upper <= bounds[1]:
            raise ValueError(f"GTF features outside their declared parent: {identifier}")
        self.fields[3:5] = map(str, bounds)
        return _line(self.fields, self.attrs)


def _track(parents, identifier, gene, fields, kind, attrs, begin, end, location):
    explicit = fields[2] == kind
    declared = (begin, end) if explicit else None
    parent = parents.get(identifier)
    if parent is None:
        template = fields.copy()
        template[2], template[5], template[7] = kind, ".", "."
        parents[identifier] = _Parent(template, attrs, gene, begin, end, declared)
        return
    if (parent.fields[0], parent.fields[6], parent.gene) != (fields[0], fields[6], gene):
        raise ValueError(f"{location}: GTF {kind} {identifier} spans genes, contigs or strands")
    parent.lower = min(parent.lower, begin)
    parent.upper = max(parent.upper, end)
    if explicit:
        if parent.declared and parent.declared != declared:
            raise ValueError(f"{location}: conflicting GTF {kind} bounds for {identifier}")
        parent.declared = declared
        parent.attrs.update(attrs)
    else:
        for key, value in attrs.items():
            parent.attrs.setdefault(key, value)


def _gtf_lines(handle, path):
    genes, transcripts = {}, {}
    for number, line in enumerate(handle, 1):
        if line.startswith("#") or not line.strip():
            yield line
            continue
        location = f"{path}:{number}"
        fields = line.rstrip("\r\n").split("\t")
        if len(fields) != 9:
            raise ValueError(f"{location}: expected nine GTF columns")
        kind = fields[2]
        if kind not in _MODEL_FEATURES | {"gene", "transcript"}:
            continue
        begin, end = int(fields[3]), int(fields[4])
        if not 1 <= begin <= end:
            raise ValueError(f"{location}: invalid GTF interval")
        attrs = _gtf_attributes(fields[8], location)
        gid, tid = attrs.get("gene_id"), attrs.get("transcript_id")
        if not gid or (kind != "gene" and not tid) or any("," in key for key in (gid, tid) if key):
            raise ValueError(f"{location}: expected GTF gene_id and, where applicable, transcript_id")
        attrs.pop("ID", None)
        attrs.pop("Parent", None)
        gene_attrs = dict(attrs) if kind == "gene" else {}
        gene_attrs.update(ID=gid, gene_id=gid)
        if attrs.get("gene_name"):
            gene_attrs["Name"] = attrs["gene_name"]
        biotype = attrs.get("gene_biotype") or attrs.get("gene_type")
        if biotype:
            gene_attrs["gene_biotype"] = biotype
        _track(genes, gid, gid, fields, "gene", gene_attrs, begin, end, location)
        if kind == "gene":
            continue
        transcript_attrs = dict(attrs) if kind == "transcript" else {
            key: attrs[key] for key in ("transcript_version",) if key in attrs
        }
        transcript_attrs.update(ID=tid, Parent=gid, transcript_id=tid, gene_id=gid,
                                _annotation_format="gtf")
        _track(transcripts, tid, gid, fields, "transcript", transcript_attrs, begin, end, location)
        if kind in _MODEL_FEATURES:
            yield _line(fields, dict(attrs, Parent=tid))
    if genes.keys() & transcripts.keys():
        raise ValueError(f"{path}: GTF gene and transcript identifiers must be distinct")
    for identifier, parent in genes.items():
        yield parent.line(identifier)
    for identifier, parent in transcripts.items():
        yield parent.line(identifier)


@contextmanager
def open_annotation(path):
    """Supply GFF3 rows, preserving coordinates and the original source file."""
    with open_text(path) as handle:
        yield _gtf_lines(handle, path) if is_gtf(path) else handle
