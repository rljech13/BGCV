import unittest
from genecontext.experimental_synteny_blocks import reciprocal_edges,units_from_self,unit_correspondences,refine_target_units


def neighbor(g,rank,strand=1):
    return dict(gene=g,name=g,representative=g,rank=rank,relative_strand=strand)


def hit(g,cov=1):
    return dict(gene=g,identity=.7,coverage_query=cov,coverage_subject=cov,evalue=1e-30)


def self_hits(neighbors,pairs):
    rows={g:[hit(g)]for g in neighbors}
    for a,b in pairs:rows[a].append(hit(b));rows[b].append(hit(a))
    return rows


class BlocksTest(unittest.TestCase):
    def test_reverse_required(self):
        a={'a':neighbor('a',1)};b={'b':neighbor('b',1)}
        self.assertEqual(reciprocal_edges(a,b,{'a':[hit('b')]},{'b':[]}),[])

    def test_clique_and_contiguity_required(self):
        n={g:neighbor(g,r)for g,r in [('a',-1),('b',-2),('c',-3)]}
        units,audit=units_from_self(n,self_hits(n,[('a','b'),('b','c')]))
        self.assertEqual(len(units),3);self.assertFalse(audit[0]['checks']['reciprocal_clique'])
        units,_=units_from_self(n,self_hits(n,[('a','c')]))
        self.assertEqual(len(units),3)
        units,_=units_from_self(n,self_hits(n,[('a','b'),('a','c'),('b','c')]))
        self.assertEqual(len(units),1)

    def test_orientation_and_flank_required(self):
        for b in [neighbor('b',-2,-1),neighbor('b',1,1)]:
            n={'a':neighbor('a',-1),'b':b}
            units,_=units_from_self(n,self_hits(n,[('a','b')]))
            self.assertEqual(len(units),2)

    def test_rescue_needs_independent_strict_evidence(self):
        s=[dict(id='a',genes=['a'],rank=-1,relative_strand=1),dict(id='x',genes=['x'],rank=1,relative_strand=1)]
        t=[dict(id='b|c',genes=['b','c'],rank=-1,relative_strand=1),dict(id='y',genes=['y'],rank=1,relative_strand=1)]
        edges=[dict(source_gene='a',target_gene=b)for b in ['b','c']]
        self.assertEqual(unit_correspondences(s,t,[],edges,rescue=True)[0],[])
        m,_=unit_correspondences(s,t,[dict(source_gene='x',target_gene='y')],edges,rescue=True)
        self.assertEqual(len(m),2)
        self.assertEqual(sum(r['origin']=='reciprocal_local_homolog_block'for r in m),1)
        # Copy count changes do not produce additional unit matches.
        self.assertEqual(len([r for r in m if r['source_gene']=='a']),1)

    def test_partial_or_single_weak_match_not_rescued(self):
        s=[dict(id='a',genes=['a'],rank=-1,relative_strand=1),dict(id='x',genes=['x'],rank=1,relative_strand=1)]
        t=[dict(id='b|c',genes=['b','c'],rank=-1,relative_strand=1),dict(id='y',genes=['y'],rank=1,relative_strand=1)]
        strict=[dict(source_gene='x',target_gene='y')]
        edges=[dict(source_gene='a',target_gene='b')]
        m,_=unit_correspondences(s,t,strict,edges,rescue=True)
        self.assertEqual(len(m),1)

    def test_reference_signature_separates_adjacent_related_units(self):
        source=[dict(id='alpha',genes=['a','b']),dict(id='other',genes=['c'])]
        neighbors={g:neighbor(g,r)for g,r in [('x',-1),('y',-2),('z',-3)]}
        target=[dict(id='x|y|z',genes=['x','y','z'])]
        edges=[dict(source_gene=a,target_gene=b)for a,b in [('a','x'),('b','y'),('c','z')]]
        units,audit=refine_target_units(source,target,neighbors,[],edges)
        self.assertEqual([set(u['genes'])for u in units],[{'x','y'},{'z'}])
        self.assertEqual(len(audit),1)
        # A specific strict reference assignment wins over broader homology.
        edges.append(dict(source_gene='a',target_gene='z'))
        units,_=refine_target_units(source,target,neighbors,[dict(source_gene='c',target_gene='z')],edges)
        self.assertEqual([set(u['genes'])for u in units],[{'x','y'},{'z'}])

if __name__=='__main__':unittest.main()
