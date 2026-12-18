import json
import tempfile
import unittest
from pathlib import Path
from boundary_curator import cli as c
from boundary_curator.consolidate_079 import validate_review

class DecisionsTests(unittest.TestCase):
    def fixture(self,root):
        rows=[]
        for uid,ops,group in [('a',[{'type':'tRNA_model','gene':'Gly','location':'9336..9404'}],''),('b',[{'type':'tRNA_model','gene':'Gly','location':'9335..9405'}],''),('c',[{'type':'endpoint','gene':'ND1','end':'5','coordinate':2660}],''),('d',[{'type':'endpoint','gene':'ND1','end':'3','coordinate':3635}], '')]:
            rows.append(dict(unit_id=uid,operations=json.dumps(ops),exclusive_group=group,selectable='yes',decision='pending',comment=''))
        c.table(root/'review.tsv',rows)
        c.write_json(root/'consolidated_manifest.json',{'protected_sources':{},'review_sha256':c.filehash(root/'review.tsv'),'rna_models':{'Gly':['9336..9404','9335..9405']}})
        return rows
    def test_pending_and_independent_ends(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);rows=self.fixture(root);c.table(root/'decisions.tsv',rows)
            self.assertEqual(validate_review(root,root/'decisions.tsv'),0)
            rows[2]['decision']=rows[3]['decision']='accept';c.table(root/'decisions.tsv',rows)
            self.assertEqual(validate_review(root,root/'decisions.tsv'),2)
    def test_whole_models_conflict_and_hybrid_rejected(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);rows=self.fixture(root)
            rows[0]['decision']=rows[1]['decision']='accept';c.table(root/'decisions.tsv',rows)
            with self.assertRaisesRegex(ValueError,'incompatíveis'):validate_review(root,root/'decisions.tsv')
            rows[1]['decision']='pending';rows[0]['operations']=json.dumps([{'type':'tRNA_model','gene':'Gly','location':'9335..9404'}]);c.table(root/'decisions.tsv',rows)
            with self.assertRaisesRegex(ValueError,'alterada'):validate_review(root,root/'decisions.tsv')
    def test_sources_bound(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);rows=self.fixture(root);c.table(root/'decisions.tsv',rows);source=root/'input';source.write_text('old')
            m=c.read_json(root/'consolidated_manifest.json');m['protected_sources']={str(source):c.filehash(source)};c.write_json(root/'consolidated_manifest.json',m);source.write_text('new')
            with self.assertRaisesRegex(ValueError,'origem alterado'):validate_review(root,root/'decisions.tsv')

if __name__=='__main__':unittest.main()
