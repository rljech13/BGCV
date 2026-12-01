"""Fixed-catalogue synteny normalization, experimental and conditional.

The catalogue is inferred independently of scoring thresholds and saved once.
This module does not infer families or assert their biological correctness.
Unknown evidence keeps its budget; it never shrinks the denominator.
"""
from dataclasses import dataclass,asdict
import hashlib
import json
import math


def digest(value):
    return hashlib.sha256(json.dumps(value,sort_keys=True,separators=(',',':'),ensure_ascii=False).encode()).hexdigest()


@dataclass(frozen=True)
class Unit:
    identifier:str
    members:tuple[str,...]


@dataclass(frozen=True)
class Catalogue:
    units:tuple[Unit,...]
    provenance_json:str

    @property
    def identity(self):return digest(asdict(self))

    @property
    def budget(self):return 25/len(self.units)

    def record(self):
        return dict(catalogue_sha256=self.identity,unit_count=len(self.units),unit_budget=self.budget,
                    units=[asdict(u)for u in self.units],provenance=json.loads(self.provenance_json))


def freeze(units,provenance,*,expected_genes=None):
    result=tuple(sorted((Unit(str(u['id']),tuple(sorted(u['genes'])))for u in units),key=lambda u:u.identifier))
    genes=[g for u in result for g in u.members]
    if not result or len({u.identifier for u in result})!=len(result) or any(not u.members for u in result):
        raise ValueError('Expected distinct nonempty reference units')
    if len(set(genes))!=len(genes):raise ValueError('A physical reference gene may occur in only one unit')
    if expected_genes is not None and set(genes)!=set(expected_genes):raise ValueError('Unmatched/unknown genes must remain in the catalogue')
    if not provenance:raise ValueError('Catalogue provenance must be explicit')
    return Catalogue(result,json.dumps(provenance,sort_keys=True,separators=(',',':'),ensure_ascii=False))


def bounds(value):
    if value is None:return 0.,1.
    pair=(value,value)if isinstance(value,(float,int))else tuple(value)
    if len(pair)!=2:raise ValueError('Expected scalar, lower/upper bounds, or unknown')
    lo,hi=map(float,pair)
    if not all(math.isfinite(v)for v in [lo,hi])or not 0<=lo<=hi<=1:raise ValueError('Evidence bounds must be within0..1')
    return lo,hi


def score_fixed(catalogue,positions,widths,*,own_window_complete=True):
    expected={u.identifier for u in catalogue.units}
    if set(positions)!=expected or set(widths)!=expected:
        raise ValueError('Supply every catalogue unit explicitly; use None for unknown,0 for no support')
    p={u:bounds(v)for u,v in positions.items()};b={u:bounds(v)for u,v in widths.items()}
    if not own_window_complete:
        return dict(catalogue_sha256=catalogue.identity,S=None,lower=0.,upper=25.,complete=False)
    lower=catalogue.budget*sum(p[u][0]*b[u][0]for u in expected)
    upper=catalogue.budget*sum(p[u][1]*b[u][1]for u in expected)
    complete=math.isclose(lower,upper,abs_tol=1e-12)
    return dict(catalogue_sha256=catalogue.identity,S=lower if complete else None,lower=lower,upper=upper,complete=complete)


def comparable(first,second):
    if first['catalogue_sha256']!=second['catalogue_sha256']:
        raise ValueError('A different catalogue changes the measure; recompute both comparisons under one catalogue')
    return True


def units_from_family_assignments(neighbors,memberships,*,species):
    """Contiguous runs of an externally established group; strand is positional.

    Orientation/order are scored later. Unassigned genes retain separate units
    and explicit unknown-family labels; they are not deleted from the budget.
    """
    groups=[]
    for sign in [-1,1]:
        ordered=sorted((g for g in neighbors.values()if g['rank']*sign>0),key=lambda g:abs(g['rank']))
        current=None;last_rank=None
        for gene in ordered:
            family=memberships.get((species,gene['gene']))
            key=('root_group',family)if family is not None else('unassigned_gene',gene['gene'])
            if current!=key or last_rank is None or abs(gene['rank'])!=last_rank+1:
                groups.append(dict(id='',genes=[],family=family,family_known=family is not None,flank=sign))
            groups[-1]['genes'].append(gene['gene']);current=key;last_rank=abs(gene['rank'])
    for g in groups:g['id']='|'.join(sorted(g['genes']))
    return groups
