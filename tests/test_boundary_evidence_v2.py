import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
import subprocess
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature,SimpleLocation,BeforePosition
from boundary_curator import cli as c
from boundary_curator import evidence as e
from boundary_curator import discovery as d


def cds(sequence,start=0,end=None,strand=1):
    r=SeqRecord(Seq(sequence),id='synthetic',annotations={'topology':'circular'})
    f=SeqFeature(SimpleLocation(start,end or len(sequence),strand=strand),type='CDS',qualifiers={'gene':['ND3'],'transl_table':['2']})
    r.features=[f];return r,f


class CoverageAndQuality(unittest.TestCase):
    def test_full_amplicon_coverage_does_not_imply_gene_end_support(self):
        ok,why=e.coverage_gate(.42,1.0,648,1545,True,False)
        self.assertFalse(ok);self.assertIn('short_fragment',why)

    def test_erroneous_query_extension_can_be_trimmed(self):
        ok,why=e.coverage_gate(.40,.99,1000,1000,True,True)
        self.assertTrue(ok);self.assertIn('excess_query_extension',why)

    def test_fuzzy_start_keeps_usable_three_prime(self):
        r,f=cds('ATGAAAT');f.location=SimpleLocation(BeforePosition(0),7,strand=1)
        quality=e.reference_quality(r,f)
        self.assertFalse(quality['known_5']);self.assertTrue(quality['known_3'])

    def test_exact_position_without_stop_is_not_complete(self):
        r,f=cds('ATGAAACCC');q=e.reference_quality(r,f)
        self.assertTrue(q['known_5']);self.assertFalse(q['known_3'])

    def test_pseudogene_annotation_does_not_support_boundaries(self):
        r,f=cds('ATGAAATAA');f.qualifiers['pseudo']=['']
        q=e.reference_quality(r,f)
        self.assertFalse(q['known_5']);self.assertFalse(q['known_3'])

    def test_complete_stop_and_incomplete_T_TA(self):
        for sequence in ('ATGAAATAA','ATGAAAT','ATGAAATA'):
            r,f=cds(sequence);self.assertTrue(e.reference_quality(r,f)['known_3'])

    def test_product_names_are_mapped_without_gene_qualifier(self):
        self.assertEqual(c.normalize('NADH dehydrogenase subunit 1'),'ND1')
        self.assertEqual(c.normalize('cytochrome c oxidase subunit III'),'COX3')
        self.assertEqual(c.normalize('ATP synthase F0 subunit 6'),'ATP6')
        self.assertEqual(c.normalize('NADH dehydrogenase subunit I'),'ND1')
        self.assertEqual(c.normalize('NADH dehydrogenase subunit IV'),'ND4')

    def test_reference_without_code_is_kept_as_local_evidence(self):
        r,f=cds('ATGAAATAA');f.qualifiers.pop('transl_table')
        quality=e.reference_quality(r,f)
        self.assertFalse(quality['known_5']);self.assertFalse(quality['known_3'])
        self.assertIn('reference_genetic_code_not_recorded',quality['flags'])


class IndependenceAndStructure(unittest.TestCase):
    def observations(self,groups,delta=0):
        return [{'accession':f'ACC{i}','source_group':g,'delta':delta,'eligible':True} for i,g in enumerate(groups)]

    def test_many_same_study_records_are_one_vote(self):
        result=e.endpoint_consensus(self.observations(['same_paper']*100))
        self.assertEqual(result['status'],'insufficient');self.assertEqual(result['source_counts'],{'0':1})

    def test_two_sources_distinguish_keep_from_change(self):
        self.assertEqual(e.endpoint_consensus(self.observations(['A','B']))['status'],'support_keep')
        self.assertEqual(e.endpoint_consensus(self.observations(['A','B'],9))['status'],'support_change')

    def test_unknown_origin_does_not_create_independence(self):
        result=e.endpoint_consensus(self.observations(['A','unknown_annotation_origin']))
        self.assertEqual(result['status'],'insufficient');self.assertEqual(result['source_counts'],{'0':1})

    def test_conflict_within_same_source_is_not_majority_support(self):
        obs=self.observations(['A']*20)+self.observations(['A'],9)+self.observations(['B'],9)
        result=e.endpoint_consensus(obs)
        self.assertEqual(result['status'],'insufficient');self.assertIn('A',result['mixed_sources'])

    def test_tRNA_not_expanded_to_copy_homologs(self):
        endpoint=e.endpoint_consensus(self.observations(['A','B'],-4))
        observations=[{'delta':0,'identity_compatible':True,'predictor':p} for p in ('tRNAscan-SE','ARWEN')]
        result=e.add_structure(endpoint,observations,18000)
        self.assertEqual(result['status'],'insufficient')

    def test_tRNA_change_without_structure_is_not_proposed(self):
        endpoint=e.endpoint_consensus(self.observations(['A','B'],-4))
        self.assertEqual(e.add_structure(endpoint,[],18000)['status'],'insufficient')

    def test_partial_gene_is_not_lost_when_other_end_needs_full_references(self):
        rows=[]
        for i in range(9):
            rows.append({'accession':str(i),'boundary_eligible':True,
                'taxonomic':{'distance_level':0 if i<6 else 2,'genus':str(i)},
                'quality':{'known_5':i>=6,'known_3':True},'reference_coverage':1,
                'query_coverage':.9,'identity_pct':99-i,'reference_sequence_sha256':str(i),
                'taxon_id':str(i),'organism':str(i),'source_group':str(i)})
        selected=e.select_diverse(rows)
        self.assertTrue(any(r['accession']=='0' for r in selected))
        self.assertGreaterEqual(sum(r['quality']['known_5'] for r in selected),2)

    def test_structural_disagreement_remains_inconclusive(self):
        endpoint=e.endpoint_consensus(self.observations(['A','B']))
        result=e.add_structure(endpoint,[{'delta':0,'identity_compatible':True,'predictor':'tRNAscan-SE'},
            {'delta':-1,'identity_compatible':True,'predictor':'ARWEN'}],18000)
        self.assertEqual(result['status'],'insufficient')

    def test_two_structures_do_not_hide_conflicting_independent_homology(self):
        endpoint=e.endpoint_consensus(self.observations(['A','B'],-4)+self.observations(['C','D','E']))
        result=e.add_structure(endpoint,[{'delta':0,'identity_compatible':True,'predictor':p} for p in ('ARWEN','tRNAscan-SE')],18000)
        self.assertEqual(result['status'],'insufficient')

    def test_selection_diversifies_and_preserves_local_partial(self):
        rows=[]
        for i in range(20):
            rows.append({'accession':str(i),'boundary_eligible':True,'taxonomic':{'distance_level':2,'genus':'SameGenus'},
                'quality':{'known_5':True,'known_3':True},'reference_coverage':1,'query_coverage':.95,'identity_pct':99-i/10,
                'reference_sequence_sha256':str(i),'taxon_id':str(i),'organism':str(i),'source_group':'same_study'})
        rows.append(dict(rows[0],accession='partial',boundary_eligible=False,source_group='another_study',taxon_id='partial',
                         reference_sequence_sha256='partial',taxonomic={'distance_level':0,'genus':'ClosestGenus'}))
        selected=e.select_diverse(rows)
        self.assertEqual(sum(r['source_group']=='same_study' for r in selected),2)
        self.assertTrue(any(r['accession']=='partial' for r in selected))


class TerminalAndClassification(unittest.TestCase):
    def rows(self):
        return [{'boundary_eligible':True,'quality':{'known_3':True,'metrics':{'stop_status':'incomplete_possible'}},
                 'end_deltas':{},'reference_protein':'MWAE','source_group':g,'accession':g} for g in ['A','B']]

    def test_auxiliary_reference_is_only_used_for_its_selected_extremity(self):
        row={'boundary_eligible':True,'selection_role':'endpoint_5','quality':{'known_5':True,'known_3':True}}
        self.assertTrue(e.usable_for_end(row,'5'));self.assertFalse(e.usable_for_end(row,'3'))

    def test_ND3_like_plus_one_retains_WAE_not_first_available_T(self):
        r,f=cds('C'*20+'ATGTGAGCAGAG'+'T'+'C'*20,20,32)
        trna=SeqFeature(SimpleLocation(33,48,strand=1),type='tRNA',qualifiers={'gene':['tRNA-Arg']})
        seq,pos=c.window(r,f,12);w={'sequence':seq,'positions':pos}
        candidates=e.terminal_candidates(r,f,w,{'CDS':f,'tRNA':trna},self.rows())
        chosen,reason=e.choose_terminal(candidates,'absent')
        self.assertIsNotNone(chosen);self.assertEqual(chosen['delta_3_nt'],1)
        self.assertEqual(chosen['metrics']['translation'],'MWAE')
        self.assertTrue(any(a['delta_3_nt']==-8 for a in candidates))

    def test_reverse_terminal_model_uses_biological_direction(self):
        text='C'*20+'ATGTGAGCAGAG'+'T'+'C'*20
        r,f=cds(str(Seq(text).reverse_complement()),len(text)-32,len(text)-20,-1)
        seq,pos=c.window(r,f,12)
        candidates=e.terminal_candidates(r,f,{'sequence':seq,'positions':pos},{'CDS':f},self.rows())
        chosen,_=e.choose_terminal(candidates,'absent')
        self.assertEqual(chosen['delta_3_nt'],1);self.assertEqual(chosen['metrics']['translation'],'MWAE')
        self.assertIn('complement',chosen['location'])

    def test_tied_T_TA_does_not_force_a_coordinate(self):
        base={'source_scores':{'A':100,'B':100},'increased_overlap':False}
        chosen,reason=e.choose_terminal([dict(base,location='1..10'),dict(base,location='1..11')],'absent')
        self.assertIsNone(chosen);self.assertIn('empatam',reason)

    def test_classification_requires_positive_evidence(self):
        r=SeqRecord(Seq('A'*200),id='synthetic',annotations={'topology':'circular'})
        f=SeqFeature(SimpleLocation(30,100,strand=1),type='tRNA',qualifiers={'gene':['tRNA-Val']})
        seq,pos=c.window(r,f,20);windows={'F':{'sequence':seq,'positions':pos}}
        empty=e.evaluate_cases(r,{'F':f},windows,[],[],[])[0]
        self.assertEqual(empty['category'],'inconclusive')
        hits=[{'location':'31..100','aa':'Val','anticodon':'TAC','score':'80','predictor':p} for p in ('ARWEN','tRNAscan-SE')]
        positive=e.evaluate_cases(r,{'F':f},windows,[],hits,[])[0]
        self.assertEqual(positive['category'],'supported_current')

    def test_ATC_not_replaced_with_ATG_when_N_terminus_supports_ATC(self):
        r,f=cds('C'*20+'ATCGCTATGGCTGCTTAA'+'C'*20,20,38)
        seq,pos=c.window(r,f,12)
        rows=[{'boundary_eligible':True,'quality':{'known_5':True},'end_deltas':{},
               'reference_protein':'MAMAA','source_group':g,'accession':g} for g in ('A','B')]
        options=e.start_candidates(r,f,{'sequence':seq,'positions':pos},{'CDS':f},rows)
        selected,_=e.choose_terminal([dict(x,increased_overlap=False) for x in options],None)
        self.assertEqual(selected['delta_5_nt'],0);self.assertEqual(selected['start_codon'],'ATC')
        self.assertTrue(any(a['start_codon']=='ATG' for a in options))

    def test_nt_projection_alone_is_not_support_to_keep_CDS_start(self):
        coding='ATG'+'TTT'*20+'TAA';r,f=cds('C'*70+coding+'C'*70,70,70+len(coding))
        seq,pos=c.window(r,f,12);rows=[]
        for group in ('A','B'):
            rows.append({'feature_id':'F','accession':group,'organism':group,'source_group':group,'taxon_id':group,
                'taxonomic':{'distance_level':2,'genus':group},'quality':{'known_5':True,'known_3':True,
                'metrics':{'stop_status':'complete'}},'reference_protein':'M'+'L'*20,
                'boundary_eligible':True,'reference_coverage':1,'query_coverage':1,'identity_pct':66,
                'reference_sequence_sha256':group,'end_deltas':{'5':0}})
        case=e.evaluate_cases(r,{'F':f},{'F':{'sequence':seq,'positions':pos}},rows,[],[])[0]
        self.assertEqual(case['evidence_5']['status'],'insufficient')
        self.assertIn('proteico N-terminal',case['evidence_5']['reason'])


class DiscoveryAndCache(unittest.TestCase):
    def test_reference_cache_is_reused_without_a_new_download(self):
        from Bio import SeqIO
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);old=root/'old';new=root/'new'
            (old/'references_discovered').mkdir(parents=True);(old/'cache').mkdir();new.mkdir()
            r=SeqRecord(Seq('ATGAAA'),id='ACC.1',annotations={'molecule_type':'DNA'})
            source=old/'references_discovered/ACC.1.gb';SeqIO.write(r,source,'genbank');sha=c.filehash(source)
            c.write_json(new/'cache_origin.json',{'source':str(old/'cache')})
            row={k:'' for k in d.FIELDS};row.update(saccver='ACC.1',sstart='1',send='6',sseq='ATGAAA')
            c.table(new/'discovery_hits.tsv',[row],d.FIELDS)
            with patch.object(d.subprocess,'run',side_effect=AssertionError('must not download')):
                result=d.annotation_stage(new,['ACC.1'])
            self.assertEqual(result['retrieved'],1);self.assertEqual(c.filehash(source),sha)
            self.assertEqual(c.filehash(new/'references_discovered/ACC.1.gb'),sha)

    def test_retrieved_annotation_must_match_observed_HSP(self):
        from Bio import SeqIO
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);(root/'references_discovered').mkdir()
            r=SeqRecord(Seq('ATGAAA'),id='ACC.1',annotations={'molecule_type':'DNA'})
            SeqIO.write(r,root/'references_discovered/ACC.1.gb','genbank')
            row={k:'' for k in d.FIELDS};row.update(saccver='ACC.1',sstart='1',send='6',sseq='ACGAAA')
            c.table(root/'discovery_hits.tsv',[row],d.FIELDS)
            status=d.annotation_stage(root,['ACC.1'],fetch=False)
            self.assertEqual(status['retrieved'],0);self.assertEqual(status['paths'],[])

    def test_volume_sample_is_not_an_accession_panel(self):
        database={'info':'Database\nVolumes:\n'+'\n'.join(f'/db/core.{i:02d}' for i in range(75)),'prefix':'/db/core'}
        volumes=d.sample_volumes(database,8)
        self.assertEqual(len(set(volumes)),8);self.assertEqual(volumes[0],'/db/core.00');self.assertEqual(volumes[-1],'/db/core.74')

    def test_timeout_not_used_and_completed_volume_reused(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);calls=[]
            class Process:
                def __init__(self,cmd,**kw):
                    calls.append(cmd);self.cmd=cmd;self.stopped=False
                    out=Path(cmd[cmd.index('-out')+1]);out.write_text('')
                def wait(self,timeout=None):
                    if '/db/core.00' in self.cmd and not self.stopped: raise subprocess.TimeoutExpired(self.cmd,timeout)
                    return 0
                def terminate(self):self.stopped=True
                def kill(self):self.stopped=True
            database={'status':'ready','identity':'DB','info':'Volumes:\n/db/core.00\n/db/core.01','prefix':'/db/core'}
            with patch.object(d.subprocess,'Popen',Process):
                result=d.discover(root,{'F':{'sequence':'ATGAAAT'}},database,{'blastn':{'version':'test'}},2,2,1,1,mode='quick-sample')
                self.assertEqual(result['status'],'partial')
                self.assertEqual(sum(r['status']=='complete' for r in result['volumes']),1)
                self.assertFalse(any('-seqidlist' in cmd for cmd in calls))
                self.assertFalse(any('-taxids' in cmd for cmd in calls))
                previous=len(calls)
                repeat=d.discover(root,{'F':{'sequence':'ATGAAAT'}},database,{'blastn':{'version':'test'}},2,2,1,1,mode='quick-sample')
                self.assertEqual(len(calls),previous)
                self.assertTrue(next(r for r in repeat['volumes'] if r['status']=='complete')['reused'])


if __name__=='__main__':unittest.main()
