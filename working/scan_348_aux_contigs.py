#!/usr/bin/env python3
"""Screen each existing sample348 auxiliary contig separately; never concatenate."""
import csv
import os
import subprocess
from Bio import SeqIO

root = os.path.abspath('.')
outdir = os.path.join(root, 'working/348_artemis_diagnostic/aux_contigs')
os.makedirs(outdir, exist_ok=True)
blastdir = '/home/thiagomafra/bin/MitoFinder/blast/bin'
protein_ref = os.path.join(root, 'working/348_artemis_diagnostic/C082/sample348_C082_main_diagnostic/translated_genes_for_database.fasta')
rrn_refs = [os.path.join(root, 'working/348_artemis_diagnostic/C082/sample348_C082_main_diagnostic/ref_' + x + '_database.fasta') for x in ['rrnS', 'rrnL']]
rows = []
with open(os.path.join(root, 'reports/348_candidate_inventory.tsv')) as handle:
    for candidate in csv.DictReader(handle, delimiter='\t'):
        cid = candidate['candidate_id']
        if cid not in {'C078','C079','C080','C081','C082','C083'}:
            continue
        records = list(SeqIO.parse(candidate['absolute_path'], 'fasta'))
        main_len = max(len(r.seq) for r in records)
        for idx, rec in enumerate(records, 1):
            if len(rec.seq) == main_len:
                continue
            stem = '%s_contig%d' % (cid, idx)
            fasta = os.path.join(outdir, stem + '.fasta')
            with open(fasta, 'w') as out:
                out.write('>%s\n%s\n' % (stem, str(rec.seq)))
            px = os.path.join(outdir, stem + '.blastx.tsv')
            subprocess.run([os.path.join(blastdir, 'blastx'), '-query', fasta, '-subject', protein_ref,
                            '-evalue','1e-4','-max_target_seqs','100','-outfmt',
                            '6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qframe',
                            '-out',px],check=True)
            rn_hits=[]
            for name, ref in zip(['rrnS','rrnL'],rrn_refs):
                target=os.path.join(outdir, stem + '.' + name + '.tsv')
                subprocess.run([os.path.join(blastdir,'blastn'),'-query',fasta,'-subject',ref,'-task','blastn',
                                '-outfmt','6 qseqid sseqid pident length qstart qend sstart send evalue bitscore',
                                '-out',target],check=True)
                for line in open(target):
                    f=line.rstrip().split('\t')
                    if len(f)>9 and int(f[3])>=40 and float(f[2])>=70:
                        rn_hits.append(name)
            ts=os.path.join(outdir,stem+'.trnascan.tsv')
            subprocess.run(['tRNAscan-SE','-M','vert','-Q','-o',ts,fasta],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
            pcg_hits=[]
            for line in open(px):
                f=line.rstrip().split('\t')
                if len(f)>2 and float(f[2])>=30 and int(f[3])>=25:
                    pcg_hits.append(f[1].split('@')[-1])
            trna_hits=[]
            for line in open(ts):
                f=line.split()
                if len(f)>=9 and f[1].isdigit():
                    trna_hits.append(f[4]+'/'+f[5])
            rows.append([cid,stem,len(rec.seq),';'.join(sorted(set(pcg_hits))),';'.join(rn_hits),';'.join(trna_hits),fasta])

with open(os.path.join(outdir,'summary.tsv'),'w') as out:
    out.write('candidate\tcontig\tbp\tprotein_homology_hits\trRNA_homology_hits\ttRNAscan_hits\ttemporary_fasta\n')
    for row in rows:
        out.write('\t'.join(map(str,row))+'\n')
print('screened_auxiliary_contigs',len(rows))
