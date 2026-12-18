#!/usr/bin/env python3
"""Pair the selected sample348 main contig against each existing candidate FASTA."""
import csv, os, subprocess
root=os.path.abspath('.')
query=os.path.join(root,'working/348_artemis_diagnostic/C079/core.fasta')
blast='/home/thiagomafra/bin/MitoFinder/blast/bin/blastn'
outdir=os.path.join(root,'working/348_artemis_diagnostic/main_comparisons')
os.makedirs(outdir,exist_ok=True)
out=os.path.join(outdir,'C079_main_vs_candidates.tsv')
fields='qseqid sseqid pident length mismatch gapopen qstart qend sstart send sstrand evalue bitscore'
with open(out,'w') as handle:
    handle.write('candidate\tqseqid\tsseqid\tpident\taligned_bp\tmismatches\tgap_opens\tqstart\tqend\tsstart\tsend\torientation\tevalue\tbitscore\tclassification\n')
    for row in csv.DictReader(open(os.path.join(root,'reports/348_candidate_inventory.tsv')),delimiter='\t'):
        cid=row['candidate_id']
        raw=os.path.join(outdir,cid+'.raw.tsv')
        subprocess.run([blast,'-query',query,'-subject',row['absolute_path'],'-task','megablast','-max_target_seqs','100','-outfmt','6 '+fields,'-out',raw],check=True)
        hits=[]
        for line in open(raw):
            f=line.rstrip().split('\t')
            if len(f)==13:
                hits.append(f)
        if not hits:
            handle.write(cid+'\tNOT_ALIGNED\n')
            continue
        # Best hit is the longest query-spanning alignment, then highest identity/score.
        f=max(hits,key=lambda x:(int(x[3]),float(x[2]),float(x[12])))
        orient='REVERSE_COMPLEMENT' if f[10]=='minus' else 'FORWARD'
        relation='SAME_BACKBONE_HIGH_IDENTITY' if int(f[3])>=15000 and float(f[2])>=99.0 else 'PARTIAL_OR_EXTENSION_ONLY'
        handle.write('\t'.join([cid]+f[:10]+[orient]+f[11:]+[relation])+'\n')
print(out)
