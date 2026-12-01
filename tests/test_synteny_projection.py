import unittest
from genecontext.synteny_projection import profile


def test_missing_s_is_not_a_measured_zero_or_rescaled():
    r=profile(dict(S=None,lower=3.,upper=8.,status='partial_comparison',assessed_comparison_mass=.8),
              dict(blast=10.,alignment=20.,structure=None))
    assert r['earned']==33 and r['upper']==63 and r['assessed_max']==70
    assert r['components']['synteny'] is None


def test_exact_zero_can_be_complete_with_missing_peer_evidence():
    r=profile(dict(S=0.,lower=0.,upper=0.,status='complete',assessed_comparison_mass=.4),
              dict(blast=10.,alignment=20.,structure=5.))
    assert r['lower']==r['upper']==35 and r['assessed_max']==100


def test_stale_score_refused():
    with unittest.TestCase().assertRaisesRegex(ValueError,'Stale'):
        profile(dict(status='stale_inputs'),dict(blast=10.,alignment=20.,structure=5.))

class ProjectionTests(unittest.TestCase):
    test_missing = staticmethod(test_missing_s_is_not_a_measured_zero_or_rescaled)
    test_zero = staticmethod(test_exact_zero_can_be_complete_with_missing_peer_evidence)
    test_stale = staticmethod(test_stale_score_refused)

    def test_all_unavailable_remains_na(self):
        r=profile(dict(S=None,lower=0.,upper=25.,status='unavailable_local_evidence'),
                  dict(blast=None,alignment=None,structure=None))
        self.assertIsNone(r['earned'])
        self.assertEqual((r['lower'],r['upper'],r['assessed_max']),(0.,100.,0))

    def test_invalid_availability_cannot_create_support(self):
        with self.assertRaisesRegex(ValueError,'exceeds'):
            profile(dict(S=None,lower=20.,upper=25.,status='partial_comparison',assessed_comparison_mass=.1),
                    dict(blast=None,alignment=None,structure=None))
