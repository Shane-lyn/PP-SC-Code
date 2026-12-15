import itertools
import tempfile
import unittest
from pathlib import Path
import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from ppsc import Study
from ppsc.analysis import tail_arrays, expit, logit_clipped, prediction_grid, binary_metrics, auc
from ppsc.synthetic import make_example, make_study
from ppsc.input_io import save_inputs, load_inputs


class ProbabilityTests(unittest.TestCase):
    def test_poisson_binomial_matches_enumeration(self):
        p = np.array([.03,.2,.65,.9])
        tail = tail_arrays(p[None,:])[0]
        for prefix in range(len(p)+1):
            remaining = p[prefix:]
            for target in range(len(p)+2):
                exact = sum(np.prod(np.where(bits,remaining,1-remaining))
                            for bits in itertools.product((0,1),repeat=len(remaining))
                            if sum(bits) >= target)
                assert_allclose(tail[prefix,target],exact,atol=1e-14)

    def test_predictive_table_matches_direct_response_likelihood(self):
        st = make_study()
        sigma,step = .7,.1
        p = st.configs['asc'][2][2]
        d,prior = prediction_grid(sigma,step)
        q = expit(logit_clipped(p)[None,:]+d[:,None])
        tails = tail_arrays(q)
        tables = st.pp_tables('asc',2,sigma,step)
        for prefix in (1,3,7,len(p)):
            for bits in (np.zeros(prefix,int),np.ones(prefix,int),np.arange(prefix)%2):
                logw = prior + (bits*np.log(q[:,:prefix])+(1-bits)*np.log1p(-q[:,:prefix])).sum(1)
                weights = np.exp(logw-logw.max()); weights /= weights.sum()
                for threshold,table in tables.items():
                    gap = int(np.clip(threshold-bits.sum(),0,len(p)+1))
                    exact = weights @ tails[:,prefix,gap]
                    assert_allclose(table[prefix-1,bits.sum()],exact,atol=2e-14)

    def test_terminal_tails_and_degenerate_probabilities(self):
        table = tail_arrays(np.array([[0.,1.,0.,1.]]))[0]
        assert_array_equal(table[0,:4],[1.,1.,1.,0.])
        self.assertEqual(table[-1,0],1.)
        self.assertEqual(table[-1,1],0.)


class ReplayTests(unittest.TestCase):
    def test_one_sided_rules_and_countdown(self):
        st = make_study()
        for order in ('asc','desc'):
            for mode in ('countdown','sc','pp'):
                v,m = st.evaluate(mode,order,.01,.7)
                self.assertFalse((v & ~st.truth).any())
                if mode == 'countdown':
                    assert_array_equal(v,st.truth)
                for j,(idx,_,_,_,_) in enumerate(st.configs[order][2:]):
                    self.assertTrue(m[v[:,j]][:,idx].all())

    def test_overlap_is_counted_once(self):
        st = make_study()
        _,mask = st.evaluate('countdown','asc')
        self.assertEqual(mask.shape,(240,48))
        self.assertLessEqual(mask.sum(axis=1).max(),48)

    def test_missing_denominator_and_order_ties(self):
        values = np.array([[1.,np.nan,0.],[0.,1.,0.],[1.,0.,1.],[0.,1.,1.]])
        scales = [dict(indices=np.array([2,0,1]),responses=values[:,[2,0,1]],threshold=2.) for _ in range(3)]
        st = Study(scales,np.array([True,True,False,False]),3)
        idx,_,p,_,_ = st.configs['asc'][0]
        assert_array_equal(idx,[2,0,1])
        assert_allclose(p,[0.,.5,1.])
        idx,_,p,_,_ = st.configs['desc'][0]
        assert_array_equal(idx,[1,0,2])

    def test_unadministered_future_does_not_change_early_stop(self):
        inputs = make_example()
        for scale in inputs['scales']:
            scale['responses'][~inputs['calibration']] = 0.
        a = Study(**inputs)
        verdict_a,mask_a = a.evaluate('pp','asc',.05,.7)
        # Change only responses to items not required by any scale for the last person.
        hidden = ~mask_a[-1]
        for scale in inputs['scales']:
            scale['responses'][-1,hidden[scale['indices']]] = 1.
        b = Study(**inputs)
        verdict_b,mask_b = b.evaluate('pp','asc',.05,.7)
        self.assertTrue(hidden.any())
        assert_array_equal(verdict_a[-1],verdict_b[-1])
        assert_array_equal(mask_a[-1],mask_b[-1])

    def test_sigma_fit_is_reproducible_and_calibration_only(self):
        a = make_study()
        fitted = a.fit_sigma(np.flatnonzero(a.cal))
        inputs = make_example()
        for scale in inputs['scales']:
            scale['responses'][~inputs['calibration']] = 1.
        b = Study(**inputs)
        self.assertEqual(fitted,b.fit_sigma(np.flatnonzero(b.cal)))

    def test_archive_round_trip_without_pickle(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'toy.npz'
            save_inputs(path,make_example())
            st = load_inputs(path)
            assert_array_equal(st.truth,make_study().truth)

    def test_input_and_rule_validation(self):
        inputs = make_example(); inputs['calibration'] = np.ones(240,bool)
        with self.assertRaises(ValueError):
            Study(**inputs)
        with self.assertRaises(ValueError):
            make_study().evaluate('mistyped','asc')

    def test_known_auc_and_binary_metrics(self):
        self.assertEqual(auc(np.array([False,True]),np.array([0,1])),1.)
        self.assertEqual(auc(np.array([False,True]),np.array([1,1])),.5)
        q = binary_metrics(np.array([True,False,False,True]),np.array([True,True,False,False]))
        self.assertEqual((q['TP'],q['FN'],q['FP'],q['TN']),(1,1,1,1))


if __name__ == '__main__':
    unittest.main()
