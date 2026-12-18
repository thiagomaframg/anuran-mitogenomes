import tempfile
import sqlite3
import unittest
from pathlib import Path
from unittest.mock import patch
from boundary_curator import discovery as d
from boundary_curator import cli as c

class FullDiscoveryTests(unittest.TestCase):
    def test_explicit_descendants_read_only(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);db=root/'tax.sqlite';con=sqlite3.connect(db)
            con.execute('CREATE TABLE TaxidInfo(taxid INTEGER PRIMARY KEY,parent INTEGER)')
            con.executemany('INSERT INTO TaxidInfo VALUES(?,?)',[(1,1),(8292,1),(12,8292),(13,12),(20,1)])
            con.commit();con.close();before=c.filehash(db)
            meta=d.expand_taxonomy(root,{'prefix':str(root/'core_nt')},8292,db)
            self.assertEqual(set(Path(meta['taxid_list']).read_text().split()),{'8292','12','13'})
            self.assertEqual(before,c.filehash(db))
    def test_default_dispatch_full_alias_no_timeout(self):
        with patch.object(d,'discover_full',return_value={'status':'complete'}) as full, patch.object(d,'discover_quick') as quick:
            d.discover(Path('/tmp'),{}, {},{},8)
            full.assert_called_once_with(Path('/tmp'),{},{},{},8,8292,None,0);quick.assert_not_called()
    def test_full_command_uses_alias_expanded_ids_and_cache(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);tax=root/'ids';tax.write_text('8292\n13\n')
            meta={'taxid_list':str(tax),'taxid_list_sha256':c.filehash(tax)}
            database={'status':'ready','prefix':'/db/core_nt','identity':'v1','info':'Volumes:\n /db/core_nt.00\n /db/core_nt.01'}
            calls=[]
            class Proc:
                def __init__(self,cmd,**kw):
                    calls.append(cmd);Path(cmd[cmd.index('-out')+1]).write_text('')
                def wait(self,timeout=None):
                    self.timeout=timeout;assert timeout is None;return 0
            from types import SimpleNamespace
            with patch.object(d,'expand_taxonomy',return_value=meta),patch.object(d.subprocess,'run',return_value=SimpleNamespace(stdout='-taxidlist')),patch.object(d.subprocess,'Popen',Proc):
                result=d.discover(root,{'f':{'sequence':'ATG'}},database,{'blastn':{'path':'blastn'}},8)
                self.assertEqual(result['searched_volume_count'],2)
                self.assertEqual(calls[0][calls[0].index('-db')+1],'/db/core_nt')
                self.assertEqual(calls[0][calls[0].index('-taxidlist')+1],str(tax))
                result=d.discover(root,{'f':{'sequence':'ATG'}},database,{'blastn':{'path':'blastn'}},8)
                self.assertTrue(result['reused']);self.assertEqual(len(calls),1)

    def test_start_window_reversed_circular(self):
        from Bio.SeqFeature import SeqFeature,CompoundLocation,SimpleLocation
        from Bio.Seq import Seq
        from Bio.SeqRecord import SeqRecord
        record=SeqRecord(Seq('ACGT'*500));record.annotations['topology']='circular'
        f=SeqFeature(CompoundLocation([SimpleLocation(0,100,strand=-1),SimpleLocation(1800,2000,strand=-1)]),type='CDS',qualifiers={'gene':['ND1']})
        seq,pos=c.window(record,f,150)
        result=d.start_gap_windows({'f':{'sequence':seq,'positions':pos}}, {'f':f},['ND1'],100)['f']
        self.assertEqual(result['boundary_index'],150)
        self.assertEqual(result['positions'][150],list(f.location)[0]);self.assertEqual(len(result['sequence']),250)
        with self.assertRaises(ValueError):d.start_gap_windows({'f':{'sequence':seq,'positions':pos}}, {'f':f},['COX1'])

if __name__=='__main__':unittest.main()
