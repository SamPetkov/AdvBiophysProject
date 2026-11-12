"""Historical source identity survives authenticated additions, never changes."""
from copy import deepcopy
import json
import unittest
from analyze_inheritance import check_source_evidence
from run_inheritance import source_tools
from verify_inheritance import compare_scientific_summary, REFERENCE


class HistoricalSourceChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        _,_,cls.current=source_tools()
        cls.recorded=json.loads((REFERENCE/'inheritance_results/lineage_01/receipt.json').read_text())['source']

    def test_authenticated_additions_preserve_all_historical_files(self):
        result=check_source_evidence(self.recorded,self.current)
        self.assertEqual(result['recorded_file_count'],10)
        self.assertIn('forces.py',result['authenticated_additional_paths'])

    def test_recorded_file_changes_or_removals_are_rejected(self):
        for remove in [False,True]:
            current=deepcopy(self.current)
            target=next(i for i,e in enumerate(current['files']) if e['path'].endswith('replicating_bacterial_bypassing.pyx'))
            if remove:current['files'].pop(target)
            else:current['files'][target]['sha256']='0'*64
            with self.assertRaisesRegex(ValueError,'Missing or changed recorded source file'):
                check_source_evidence(self.recorded,current)

    def test_wrapper_metadata_and_duplicate_inventory_remain_strict(self):
        current=deepcopy(self.current);current['wrapper_sha256']='0'*64
        with self.assertRaisesRegex(ValueError,'source metadata differs'):
            check_source_evidence(self.recorded,current)
        current=deepcopy(self.current);current['files'].append(current['files'][0])
        with self.assertRaisesRegex(ValueError,'Duplicate or invalid'):
            check_source_evidence(self.recorded,current)

    def test_missing_recorded_inventory_is_rejected(self):
        recorded=deepcopy(self.recorded);recorded['files']=[]
        with self.assertRaisesRegex(ValueError,'Empty or invalid'):
            check_source_evidence(recorded,self.current)

    def test_summary_versions_only_explicit_provenance(self):
        expected=json.loads((REFERENCE/'analysis/summary.json').read_text())
        actual=deepcopy(expected);actual['analysis_code_sha256']='new-code-identity'
        actual['source_inventory']=[check_source_evidence(self.recorded,self.current)]
        self.assertTrue(compare_scientific_summary(expected,actual)['scientific_fields_identical'])

    def test_scientific_summary_change_is_rejected(self):
        expected=json.loads((REFERENCE/'analysis/summary.json').read_text())
        actual=deepcopy(expected);actual['comparisons'][0]['mean_separation_kb']['difference']+=1
        with self.assertRaisesRegex(ValueError,'scientific summary fields'):
            compare_scientific_summary(expected,actual)


if __name__=='__main__':unittest.main()
