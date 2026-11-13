"""Deterministic schedule and interpretation tests; no stochastic production."""
import math
import unittest

from localized_campaign_plan import CONDITIONS, plan, contrasts


class CampaignPreparationTests(unittest.TestCase):
    def rows(self, means=(.2, .21, .2, .23), error=.001):
        return {condition: dict(mean=mean, mcse_mean=error, diagnostic_pass=True)
                for condition, mean in zip(CONDITIONS, means)}

    def gates(self):
        return dict.fromkeys(CONDITIONS, True)

    def test_exact_fixed_counts_and_caps(self):
        result = plan()
        self.assertEqual(result['status'], 'proposed_not_executed')
        self.assertEqual((result['block_count'], result['chain_count']), (36, 32))
        self.assertEqual((result['total_proposals'], result['total_warmup_proposals'],
                          result['total_retained_proposals']), (14400000, 1600000, 12800000))
        self.assertEqual(result['maximum_sum_block_caps_seconds'], 21600)
        self.assertTrue(all(b['max_workers'] == 4 and b['hard_cap_seconds'] == 600 for b in result['blocks']))

    def test_all_histories_contiguous_and_seeds_distinct(self):
        groups = {}
        for block in plan()['blocks']:
            groups.setdefault((block['vertices'], block['condition']), []).append(block)
            self.assertEqual(block['start'] % 1000, 0)
            self.assertEqual(block['end'] % 1000, 0)
        seeds = []
        for (n, _), blocks in groups.items():
            self.assertEqual(len(blocks), 3 if n == 48 else 6)
            self.assertEqual(blocks[0]['start'], 0)
            self.assertEqual(blocks[-1]['end'], 450000)
            self.assertEqual(sum(b['warmup_per_chain'] for b in blocks), 50000)
            self.assertEqual(sum(b['retained_per_chain'] for b in blocks), 400000)
            for previous, current in zip(blocks, blocks[1:]):
                self.assertEqual(previous['end'], current['start'])
                self.assertEqual(previous['seeds'], current['seeds'])
            seeds.extend(blocks[0]['seeds'])
        self.assertEqual(len(set(seeds)), 32)

    def test_negative_interaction_does_not_label_expansion_as_compaction(self):
        result = contrasts(self.rows(), self.gates())
        self.assertAlmostEqual(result['interaction']['estimate_L'], -.02)
        self.assertAlmostEqual(result['delta_fixed']['estimate_L'], .01)
        self.assertAlmostEqual(result['delta_relaxed']['estimate_L'], .03)
        self.assertEqual(result['interaction']['resolved_sign'], 'negative')
        self.assertFalse(result['fixed_compaction_resolved'])

    def test_mcse_is_independent_error_propagation_and_resolution_is_half_width(self):
        rows = self.rows(error=.001)
        result = contrasts(rows, self.gates())
        self.assertAlmostEqual(result['interaction']['mcse_L'], .002)
        self.assertAlmostEqual(result['delta_fixed']['mcse_L'], math.sqrt(2)*.001)
        self.assertTrue(result['interaction']['resolution_met'])
        result = contrasts(self.rows(error=.002), self.gates())
        self.assertFalse(result['interaction']['resolution_met'])

    def test_failed_global_group_gate_blocks_local_interaction(self):
        gates = self.gates()
        gates['bare_relaxed'] = False
        result = contrasts(self.rows(), gates)
        self.assertTrue(result['delta_fixed']['diagnostic_pass'])
        for name in ['delta_relaxed', 'interaction']:
            self.assertFalse(result[name]['diagnostic_pass'])
            self.assertIsNone(result[name]['mcse_L'])
            self.assertIsNone(result[name]['pointwise_two_mcse_interval_L'])

    def test_missing_mean_stuck_or_zero_uncertainty_is_inconclusive(self):
        for value in [None, 0.]:
            rows = self.rows()
            rows['patch_fixed']['mcse_mean'] = value
            self.assertEqual(contrasts(rows, self.gates())['interaction']['resolved_sign'], 'inconclusive')
        rows = self.rows()
        rows['patch_fixed']['mean'] = None
        self.assertIsNone(contrasts(rows, self.gates())['interaction']['estimate_L'])
        rows = self.rows()
        rows['patch_fixed']['diagnostic_pass'] = False
        self.assertFalse(contrasts(rows, self.gates())['interaction']['diagnostic_pass'])

    def test_invalid_inputs_and_true_compaction(self):
        rows = self.rows()
        rows['patch_fixed']['mean'] = float('nan')
        with self.assertRaises(ValueError):
            contrasts(rows, self.gates())
        with self.assertRaises(ValueError):
            contrasts({}, self.gates())
        result = contrasts(self.rows((.2, .18, .2, .21)), self.gates())
        self.assertTrue(result['fixed_compaction_resolved'])


if __name__ == '__main__':
    unittest.main()
