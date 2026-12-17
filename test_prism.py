"""Exercise the submitted ranking rules on synthetic inputs, without a Kaggle runtime."""

import ast
import sys
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

import numpy as np
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcExactMolWt

from verify_archive import cell_source, notebook


def definitions(index):
    # Load the checksum-verified cell up to, but excluding, its Kaggle entry point.
    module = ast.parse(cell_source(CELLS[index]))
    module.body.pop()
    scope = {"__name__": f"prism_cell_{index}"}
    exec(compile(module, f"cell_{index}", "exec"), scope)
    return SimpleNamespace(**scope)


CELLS = notebook()
w3 = definitions(39)
ions = definitions(43)
plus = definitions(44)
check_permutation, locks = plus.check_permutation, plus.locks
challenge, refine_one = plus.challenge, plus.refine_one
salt_proposal, metric_key = plus.salt_proposal, plus.metric_key
ISOTOPE_MASS, PROTON, WATER = plus.ISOTOPE_MASS, plus.PROTON, plus.WATER


class PrismRanking(unittest.TestCase):
    def test_w3_preserves_formula(self):
        # Isolate the decision at the boundary of the external GLACIER package.
        scorer = Mock()
        items = ["CCO", "COC", "CCN"]
        formulas = ["C2H6O", "C2H6O", "C2H7N"]
        with patch.dict(sys.modules, {"gl_fuse": SimpleNamespace(rerank_multi=scorer)}):
            for channels in range(4, 7):
                scores = [{}] * (6 - channels) + [{"CCO": 0.0, "COC": 1.0}] * channels
                scorer.return_value = [1, 0, 2]
                self.assertEqual(w3._cm_r1(items, formulas, scores), 1)
                weights = scorer.call_args.kwargs["lams"]
                self.assertEqual(len(weights), channels)
                self.assertAlmostEqual(sum(weights), 3.0)
                scorer.return_value = [2, 0, 1]
                self.assertEqual(w3._cm_r1(items, formulas, scores), 0)
                scorer.return_value = [1, 1, 2]
                with self.assertRaises(ValueError):
                    w3._cm_r1(items, formulas, scores)

    def test_ions_vote_and_margin_boundaries(self):
        seq = ["CCO", "COC", "CCN"]
        pair = dict(head="CCO", challenger="COC", votes=8, margin=-.25, library=.79,
                    models=12, both_scored=True)
        self.assertEqual(ions.promote_second(seq, pair, 8, -.25), ["COC", "CCO", "CCN"])
        for change in (dict(votes=7), dict(margin=-.26), dict(library=.80), dict(both_scored=False)):
            self.assertEqual(ions.promote_second(seq, {**pair, **change}, 8, -.25), seq)


class IsomerGuard(unittest.TestCase):
    def setUp(self):
        self.seq = ['COC', 'CCO', 'CCCC']
        self.ev = np.array([[0., .3, 6., 9.], [1., .5, 5., 8.]])
        self.pair = dict(head='COC', challenger='CCO', votes=11, library=.2, both_scored=True, models=12)

    def fires(self, locked=(False,False), **kwargs):
        return challenge(self.seq, {**self.pair, **kwargs}, self.ev, locked)

    def test_eligible_and_locked_pairs(self):
        self.assertTrue(self.fires())
        self.assertFalse(self.fires([True,False]))
        self.assertFalse(self.fires([False,True]))
        self.assertFalse(self.fires(library=.80))
        self.assertFalse(self.fires(models=11))
        self.assertFalse(self.fires(both_scored=False))
        self.assertFalse(self.fires(votes=3))
        self.assertFalse(self.fires(head='OCC'))
        self.assertFalse(self.fires(challenger='CC'))

    def test_insufficient_corroboration(self):
        self.ev[1, 1] = 0.
        self.assertFalse(self.fires(votes=8))
        self.assertTrue(self.fires(votes=9))
        self.ev[1, 0] = 0.
        self.assertFalse(self.fires(votes=12))

    def test_same_identity_and_different_formula(self):
        for other in ('CCO','CCC'):
            self.seq[0] = 'OCC'
            self.seq[1] = other
            self.assertFalse(self.fires(head='OCC',challenger=other))

    def test_missing_votes_and_protected_aliases(self):
        for coverage in ((set(),set()), ({metric_key('OCC')},set()), (set(),{metric_key('OCC')})):
            unchanged = refine_one(self.seq, [], {'smiles':['CCO']}, {}, [], coverage, {})
            self.assertEqual(unchanged[0], self.seq)
            after, reason = refine_one(self.seq, [], {'smiles':['CCO']}, {('COC','CCO'):self.pair},
                                       [], coverage, {})
            if any(coverage):
                self.assertTrue(locks(self.seq,coverage)[1])
                self.assertEqual(after,self.seq)
            else:
                self.assertEqual(after,['CCO','COC','CCCC'])
                self.assertEqual(reason,'isomer')

    def test_permutation(self):
        with self.assertRaises(ValueError):
            check_permutation(self.seq, self.seq[:-1], [False]*3)
        with self.assertRaises(ValueError):
            check_permutation(self.seq, self.seq[::-1], [True, False, False])


class SodiumGuard(unittest.TestCase):
    def setUp(self):
        self.salt = 'CC(=O)[O-].[Na+]'
        self.seq = ['COC','CCO','CCCC',self.salt]
        self.precursor = CalcExactMolWt(Chem.MolFromSmiles(self.salt)) + PROTON
        intact = self.precursor - (ISOTOPE_MASS['Na']-ISOTOPE_MASS['H'])
        self.scan = dict(adduct='[M+H]+',precursor_mz=self.precursor,
                         ms2_mzs=[intact,intact-WATER,15.],ms2_normalized_intensities=[.15,.2,1.])

    def propose(self, scans, locked=(False,)*4):
        return salt_proposal(self.seq, scans, locked)

    def test_distinct_peaks_or_repeat_scans(self):
        self.assertEqual(self.propose([self.scan]),(3,0))
        single = dict(self.scan,ms2_normalized_intensities=[0.,.2,1.])
        self.assertEqual(self.propose([single]),(3,1))
        self.assertEqual(self.propose([single,single]),(3,0))
        weak = dict(self.scan,ms2_normalized_intensities=[.05,.05,1.])
        self.assertEqual(self.propose([weak]),(3,1))

    def test_rejections(self):
        self.assertIsNone(self.propose([self.scan], [False]*3+[True]))
        self.assertIsNone(self.propose([self.scan,dict(self.scan,adduct='[M+Na]+')]))
        for change in (dict(adduct='[M+Na]+'),dict(precursor_mz=self.precursor+1.),
                       dict(ms2_normalized_intensities=[.5,0.,1.]),
                       dict(ms2_normalized_intensities=[.1,float('nan'),1.])):
            self.assertIsNone(self.propose([{**self.scan,**change}]))
        self.assertIsNone(salt_proposal(self.seq,[self.scan],[False]*4,shift=.1))

    def test_protected_slots_and_library(self):
        keys = ({metric_key('COC'),metric_key('CCCC')},set())
        output, why = refine_one(self.seq, [], [], {}, [self.scan], keys, {})
        self.assertEqual(output,['COC',self.salt,'CCCC','CCO'])
        self.assertEqual(why,'salt_below_first')
        output, why = refine_one(self.seq, [dict(library_max=.80)], [], {}, [self.scan], keys, {})
        self.assertEqual(output,self.seq)
        self.assertEqual(why,'library')


if __name__ == '__main__':
    unittest.main()
