#!/usr/bin/env python3
"""Read-only gene screening of existing sample348 multi-record FASTAs."""
import csv
import os
import subprocess

root = os.path.abspath('.')
outdir = os.path.join(root, 'working/348_artemis_diagnostic/multicontig_gene_screen')
os.makedirs(outdir, exist_ok=True)
blastx = '/home/thiagomafra/bin/MitoFinder/blast/bin/blastx'
subject = os.path.join(root, 'working/348_artemis_diagnostic/C082/sample348_C082_main_diagnostic/translated_genes_for_database.fasta')
with open(os.path.join(root, 'reports/348_candidate_inventory.tsv')) as handle:
    for row in csv.DictReader(handle, delimiter='\t'):
        cid = row['candidate_id']
        if cid not in {'C078', 'C079', 'C080', 'C081', 'C082', 'C083'}:
            continue
        fasta = row['absolute_path']
        target = os.path.join(outdir, cid + '.blastx.tsv')
        subprocess.run([blastx, '-query', fasta, '-subject', subject,
                        '-evalue', '1e-4', '-max_target_seqs', '100',
                        '-outfmt', '6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qframe',
                        '-out', target], check=True)
        subprocess.run(['tRNAscan-SE', '-M', 'vert', '-Q', '-o',
                        os.path.join(outdir, cid + '.trnascan.tsv'), fasta],
                       check=True, stdout=subprocess.DEVNULL)
        print(cid, target)
