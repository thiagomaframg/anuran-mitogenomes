import argparse
import contextlib
import copy
import csv
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from boundary_curator import cli as c


class CoordinatesAndTranslation(unittest.TestCase):
    def test_protein_flank_hits_do_not_support_other_gene(self):
        self.assertTrue(c.protein_title_matches_gene('NADH dehydrogenase subunit 4L [frog]','ND4L'))
        self.assertFalse(c.protein_title_matches_gene('NADH dehydrogenase subunit 4L [frog]','ND4'))
        self.assertTrue(c.protein_title_matches_gene('cytochrome c oxidase subunit III [frog]','COX3'))
        self.assertFalse(c.protein_title_matches_gene('cytochrome c oxidase subunit III [frog]','COX1'))
        self.assertFalse(c.protein_title_matches_gene('hypothetical protein [frog]','ATP6'))

    def test_roundtrip_origin_both_strands(self):
        record=SeqRecord(Seq('ATGAAACCCGGGTTTAAACC'),id='circle',annotations={'topology':'circular'})
        for text,expected in [('join(17..20,1..5)','AACC'+'ATGAA'),
                              ('complement(join(17..20,1..5))',str(Seq('AACC'+'ATGAA').reverse_complement()))]:
            loc=c.parse_location(text,20,True)
            self.assertEqual(c.location_text(loc),text)
            self.assertEqual(str(loc.extract(record.seq)),expected)
            f=SeqFeature(loc,type='tRNA')
            seq,positions=c.window(record,f,3)
            self.assertEqual(seq[3:-3],expected)
            self.assertEqual(c.location_text(c.from_positions(list(loc),loc.strand,20)),text)

    def test_invalid_coordinates(self):
        for text in ('0..3','8..21','8..3','join(15..20,1..5)', 'join(10..15,1..5)',
                     'join(1..5,17..20)','complement(1..5)'):
            with self.subTest(text=text),self.assertRaises(ValueError):
                c.parse_location(text,20,False,1)

    def test_incomplete_stop_with_internal_stop(self):
        for sequence,status,stops in [('ATGAAAT','incomplete_possible',0),('ATGAAATA','incomplete_possible',0),
                                      ('ATGAAATAA','complete',0),('ATGAAATCC','absent',0),
                                      ('ATGTAAT','absent',1),('ATGTGAAGA','complete',0)]:
            r=SeqRecord(Seq(sequence)); f=SeqFeature(SimpleLocation(0,len(sequence),strand=1),type='CDS',qualifiers={'transl_table':['2']})
            m=c.metrics(r,f)
            self.assertEqual(m['stop_status'],status); self.assertEqual(m['internal_stops'],stops)

    def test_reverse_cds(self):
        nt='ATTAAATGAAGA'
        r=SeqRecord(Seq(str(Seq(nt).reverse_complement())))
        f=SeqFeature(SimpleLocation(0,len(nt),strand=-1),type='CDS',qualifiers={'transl_table':['2']})
        m=c.metrics(r,f)
        self.assertTrue(m['valid_start']); self.assertEqual(m['translation'],'MKW')
        self.assertEqual(m['internal_stops'],0)

    def test_codon_start(self):
        r=SeqRecord(Seq('CATGAAATA'))
        f=SeqFeature(SimpleLocation(0,len(r),strand=1),type='CDS',qualifiers={'transl_table':['2'],'codon_start':['2']})
        m=c.metrics(r,f)
        self.assertEqual(m['stop_status'],'incomplete_possible'); self.assertEqual(m['translation'],'MK')

    def test_internal_stop_never_hidden_by_partial_tail(self):
        r=SeqRecord(Seq('ATGTAAACT'))
        f=SeqFeature(SimpleLocation(0,len(r),strand=1),type='CDS',qualifiers={'transl_table':['2']})
        self.assertEqual(c.metrics(r,f)['internal_stops'],1)


class ApprovalWorkflow(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory(); self.root=Path(self.tmp.name)
        self.gb=self.root/'original.gb'; self.fa=self.root/'original.fa'; self.run=self.root/'analysis'
        seq='ATGAAATAACCCCCCCCCCCCATGAAATAACCCCCCCCCCCC'
        self.record=SeqRecord(Seq(seq),id='synthetic',annotations={'molecule_type':'DNA','topology':'circular'})
        self.record.features=[SeqFeature(SimpleLocation(0,6,strand=1),type='CDS',qualifiers={'gene':['A'],'transl_table':['2'],'locus_tag':['oldA'],'note':['preserve']}),
                              SeqFeature(SimpleLocation(20,26,strand=1),type='CDS',qualifiers={'gene':['B'],'transl_table':['2'],'translation':['MK']}),
                              SeqFeature(SimpleLocation(32,38,strand=-1),type='tRNA',qualifiers={'gene':['trnX'],'note':['untouched']})]
        SeqIO.write(self.record,self.gb,'genbank'); SeqIO.write(self.record,self.fa,'fasta')
        self.run.mkdir()
        sources={'fasta':str(self.fa),'genbank':str(self.gb),'fasta_sha256':c.filehash(self.fa),'genbank_sha256':c.filehash(self.gb)}
        suggestions=[]; mapping={}
        for i,f in enumerate(self.record.features):
            fid=c.feature_id(i,f); mapping[fid]=i
            suggestions.append({'analysis_id':'test','suggestion_id':f'S{i}','feature_id':fid,'gene':c.name(f),'type':f.type,
                                'strand':'+' if f.location.strand==1 else '-', 'current_location':c.location_text(f.location),
                                'proposed_location':'','confidence':'insufficient','reason':'review','decision':'pending','alternative_location':'','justification':''})
        c.write_json(self.run/'suggestions.json',suggestions); c.write_json(self.run/'cases.json',[])
        c.write_json(self.run/'manifest.json',{'analysis_id':'test','sources':sources,'feature_ids':mapping,
                     'suggestions_sha256':c.filehash(self.run/'suggestions.json'),'cases_sha256':c.filehash(self.run/'cases.json')})
        self.rows=suggestions; self.approvals=self.root/'decisions.tsv'
        self.args=argparse.Namespace(analysis=str(self.run),approvals=str(self.approvals),out=str(self.root/'applied'))
        self.original=self.gb.read_bytes()

    def tearDown(self): self.tmp.cleanup()

    def save(self): c.table(self.approvals,self.rows)

    def accept(self,index=0,loc='1..9'):
        self.rows[index].update(decision='accept',alternative_location=loc,justification='manually supported boundary')
        self.save()

    def test_exclusively_accept_and_preserve_original(self):
        self.accept()
        self.rows[1].update(decision='reject',alternative_location='21..29')
        self.save()
        with contextlib.redirect_stdout(io.StringIO()): c.apply(self.args)
        r=SeqIO.read(Path(self.args.out)/'curated.gb','genbank')
        self.assertEqual(self.gb.read_bytes(),self.original)
        self.assertEqual(r.seq,self.record.seq)
        self.assertEqual(str(r.features[0].location),'[0:9](+)')
        self.assertEqual(r.features[0].qualifiers['translation'],['MK'])
        self.assertEqual(r.features[0].qualifiers['locus_tag'],['oldA'])
        for i in (1,2):
            self.assertEqual(r.features[i].location,self.record.features[i].location)
            self.assertEqual(r.features[i].qualifiers,self.record.features[i].qualifiers)
        self.assertEqual(len(c.read_json(Path(self.args.out)/'history.json')),1)

    def test_all_pending_no_output(self):
        self.save()
        self.assertEqual(len(c.load_approval(self.args)[2]),0)
        with self.assertRaises(ValueError): c.apply(self.args)
        self.assertFalse(Path(self.args.out).exists())

    def test_stale_input(self):
        self.accept(); self.gb.write_bytes(self.original+b'\n')
        with self.assertRaisesRegex(ValueError,'originais mudaram'): c.load_approval(self.args)

    def test_no_proposal_cannot_accept(self):
        self.rows[0]['decision']='accept'; self.save()
        with self.assertRaisesRegex(ValueError,'Aceite exige'): c.load_approval(self.args)

    def test_unknown_duplicate_and_changed_ids(self):
        for mutate in ('unknown','duplicate','immutable','decision'):
            rows=copy.deepcopy(self.rows)
            if mutate=='unknown': self.rows[0]['suggestion_id']='unknown'
            if mutate=='duplicate': self.rows[1]['suggestion_id']='S0'
            if mutate=='immutable': self.rows[0]['current_location']='1..9'
            if mutate=='decision': self.rows[0]['decision']='yes'
            self.save()
            with self.subTest(mutate=mutate),self.assertRaises(ValueError): c.load_approval(self.args)
            self.rows=rows

    def test_invalid_pending_alternative(self):
        self.rows[0]['alternative_location']='0..7'; self.save()
        with self.assertRaises(ValueError): c.load_approval(self.args)

    def test_wrong_strand(self):
        self.accept(loc='complement(1..9)')
        with self.assertRaisesRegex(ValueError,'Fita'): c.load_approval(self.args)

    def test_overlap_conflict(self):
        self.accept(index=2,loc='complement(24..38)')
        with self.assertRaisesRegex(ValueError,'Conflito'): c.load_approval(self.args)

    def test_no_terminal_stop_not_applied(self):
        self.accept(loc='1..6')
        with self.assertRaises(ValueError): c.load_approval(self.args)

    def test_apply_incomplete_stop(self):
        self.accept(loc='1..7')
        with contextlib.redirect_stdout(io.StringIO()): c.apply(self.args)
        r=SeqIO.read(Path(self.args.out)/'curated.gb','genbank')
        self.assertEqual(r.features[0].qualifiers['translation'],['MK'])
        self.assertEqual(len(r.features[0]),7)

    def test_existing_output_refused(self):
        self.accept(); Path(self.args.out).mkdir()
        with self.assertRaisesRegex(ValueError,'já existe'): c.apply(self.args)

    def test_tampered_analysis(self):
        self.save(); c.write_json(self.run/'cases.json',[1])
        with self.assertRaisesRegex(ValueError,'Artefatos'): c.load_approval(self.args)

    def test_apply_cds_across_origin_both_strands(self):
        for strand,seq,newloc in [(1,'AAATAA'+'C'*31+'ATG','join(38..40,1..6)'),
                                   (-1,'CAT'+'C'*31+'TTATTT','complement(join(35..40,1..3))')]:
            with self.subTest(strand=strand):
                current='join(38..40,1..3)' if strand==1 else 'complement(join(38..40,1..3))'
                self.record=SeqRecord(Seq(seq),id='circle',annotations={'molecule_type':'DNA','topology':'circular'})
                f=SeqFeature(c.parse_location(current,40,True),type='CDS',qualifiers={'gene':['A'],'transl_table':['2']})
                self.record.features=[f]
                SeqIO.write(self.record,self.gb,'genbank'); SeqIO.write(self.record,self.fa,'fasta')
                manifest=c.read_json(self.run/'manifest.json'); fid=c.feature_id(0,f)
                row=copy.deepcopy(self.rows[0]); row.update(feature_id=fid,current_location=current,strand='+' if strand==1 else '-',
                                                          decision='pending',alternative_location='',justification='')
                self.rows=[row]; c.write_json(self.run/'suggestions.json',self.rows)
                manifest['feature_ids']={fid:0}; manifest['suggestions_sha256']=c.filehash(self.run/'suggestions.json')
                manifest['sources'].update(fasta_sha256=c.filehash(self.fa),genbank_sha256=c.filehash(self.gb))
                c.write_json(self.run/'manifest.json',manifest)
                self.args.out=str(self.root/f'applied_{strand}')
                self.accept(loc=newloc)
                original=self.gb.read_bytes()
                with contextlib.redirect_stdout(io.StringIO()): c.apply(self.args)
                result=SeqIO.read(Path(self.args.out)/'curated.gb','genbank')
                self.assertEqual(str(result.features[0].extract(result.seq)),'ATGAAATAA')
                self.assertEqual(result.features[0].qualifiers['translation'],['MK'])
                self.assertEqual(self.gb.read_bytes(),original)


class CacheAndResume(unittest.TestCase):
    def test_artifact_integrity_and_parameter_invalidation(self):
        with tempfile.TemporaryDirectory() as tmp:
            out=Path(tmp); calls=[]
            def run(d):
                calls.append(1); (d/'result').write_text('complete'); return ['result']
            _,reused=c.cached(out,'step',{'query':'A','parameter':1},run)
            self.assertFalse(reused)
            self.assertTrue(c.cached(out,'step',{'query':'A','parameter':1},run)[1])
            (out/'cache/step/result').write_text('corrupt')
            self.assertFalse(c.cached(out,'step',{'query':'A','parameter':1},run)[1])
            self.assertFalse(c.cached(out,'step',{'query':'A','parameter':2},run)[1])
            self.assertEqual(len(calls),3)

    def test_protein_complement_preserves_completed_stages(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp); gb=root/'a.gb'; fa=root/'a.fa'; out=root/'run'
            r=SeqRecord(Seq('ATGAAATAA'+'C'*60),id='test',annotations={'molecule_type':'DNA','topology':'circular'})
            r.features=[SeqFeature(SimpleLocation(0,9,strand=1),type='CDS',qualifiers={'gene':['A'],'transl_table':['2']})]
            SeqIO.write(r,gb,'genbank'); SeqIO.write(r,fa,'fasta')
            args=argparse.Namespace(fasta=str(fa),genbank=str(gb),out=str(out),core_nt='nt',protein_db='prot',
                                    protein_pending=True,reference_genbank=[],flank=12,threads=1)
            calls=CounterForTest()
            def db(prefix,kind):
                calls['db_'+kind]+=1
                return {'status':'ready','prefix':prefix,'identity':kind}
            def blast(out,windows,database,tools,threads,protein=False):
                key='protein' if protein else 'core_nt'
                if database['status']!='ready': return {'status':'pending'}
                def runner(d):
                    calls[key]+=1; (d/'hits.tsv').write_text(''); return ['hits.tsv']
                directory,reused=c.cached(out,key,{'windows':windows,'database':database},runner)
                return {'status':'complete','directory':str(directory),'reused':reused}
            with patch.object(c,'database_info',side_effect=db),patch.object(c,'tool_info',return_value={'path':None,'version':'none'}),patch.object(c,'blast_stage',side_effect=blast),contextlib.redirect_stdout(io.StringIO()):
                c.analyze(args)
                before=c.read_json(out/'manifest.json'); ids=[s['suggestion_id'] for s in c.read_json(out/'suggestions.json')]
                self.assertEqual(calls['db_prot'],0)
                args.protein_pending=False
                c.analyze(args)
                after=c.read_json(out/'manifest.json')
            self.assertEqual(calls['core_nt'],1); self.assertEqual(calls['protein'],1)
            self.assertTrue(after['stages']['core_nt']['reused'])
            self.assertTrue(after['stages']['references']['reused'])
            self.assertNotEqual(before['analysis_id'],after['analysis_id'])
            self.assertEqual(ids,[s['suggestion_id'] for s in c.read_json(out/'suggestions.json')])
            rows=c.read_json(out/'suggestions.json'); rows[0]['decision']='reject'; c.table(out/'approvals.tsv',rows)
            with self.assertRaisesRegex(ValueError,'TSV já editado'): c.analyze(args)
            args.out=str(root/'supplement'); args.cache_from=str(out)
            with patch.object(c,'database_info',side_effect=db),patch.object(c,'tool_info',return_value={'path':None,'version':'none'}),patch.object(c,'blast_stage',side_effect=blast),contextlib.redirect_stdout(io.StringIO()):
                c.analyze(args)
            self.assertEqual(calls['core_nt'],1); self.assertEqual(calls['protein'],1)
            with (out/'approvals.tsv').open() as handle:
                self.assertEqual(list(csv.DictReader(handle,delimiter='\t'))[0]['decision'],'reject')


class CounterForTest(dict):
    def __missing__(self,key): return 0

class ReferenceEndpoints(unittest.TestCase):
    def test_fuzzy_five_does_not_erase_known_three(self):
        from Bio.SeqFeature import BeforePosition
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            query=SeqRecord(Seq('C'*20+'ATGAAATAA'+'C'*20),id='query',annotations={'molecule_type':'DNA','topology':'circular'})
            feature=SeqFeature(SimpleLocation(20,29,strand=1),type='CDS',qualifiers={'gene':['ND1'],'transl_table':['2']})
            query.features=[feature]
            ref=SeqRecord(Seq('ATGAAATAA'),id='REF.1',annotations={'molecule_type':'DNA','taxonomy':['Eukaryota','Amphibia'],'organism':'Test frog'})
            ref.features=[SeqFeature(SimpleLocation(BeforePosition(0),9,strand=1),type='CDS',qualifiers={'gene':['ND1'],'transl_table':['2']})]
            p=root/'ref.gb'; SeqIO.write(ref,p,'genbank')
            seq,positions=c.window(query,feature,12)
            stage=c.alignment_stage(root,query,{'feature':feature},{'feature':{'sequence':seq,'positions':positions,'type':'CDS','code':2}},[p])
            row=c.read_json(Path(stage['directory'])/'alignments.json')[0]
            self.assertFalse(row['reference_5_known']); self.assertTrue(row['reference_3_known'])
            self.assertIsNone(row['window_5_index']); self.assertEqual(row['window_3_index_exclusive'],21)
            self.assertEqual(len(c.selected_alignments([row])),1)


if __name__=='__main__': unittest.main()
