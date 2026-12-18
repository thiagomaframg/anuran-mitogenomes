from pathlib import Path
import hashlib

root=Path('sample283_autologous_mt_recruitment')
for d in ['00_baits','01_recruitment','02_reads','03_assembly','04_annotation','05_validation','reports','logs']:
    (root/d).mkdir(parents=True,exist_ok=True)

def read_fasta(path):
    recs=[]; name=None; seq=[]
    for line in open(path):
        line=line.strip()
        if not line: continue
        if line.startswith('>'):
            if name is not None: recs.append((name,''.join(seq).upper()))
            name=line[1:].split()[0]; seq=[]
        else: seq.append(line)
    if name is not None: recs.append((name,''.join(seq).upper()))
    return recs

def rc(s): return s.translate(str.maketrans('ACGTN','TGCAN'))[::-1]

src_c='pilot/Phyllodytes maculosus/novoplasty_unfiltered_optimization/seed_B/k33Contigs_1_CO784_283_unfiltered_Seed_B_k33.fasta'
sources=[('C013_unique',src_c),('NODE_1','working/283_missing_gene_rescue/spades/contigs.fasta'),('NODE_2','working/283_missing_gene_rescue/spades/contigs.fasta'),('NODE_3','working/283_missing_gene_rescue/spades/contigs.fasta'),('NODE_7','working/283_missing_gene_rescue/spades/contigs.fasta'),('NODE_11','working/283_missing_gene_rescue/spades/contigs.fasta'),('NODE_14','working/283_missing_gene_rescue/spades/contigs.fasta'),('MEGAHIT_k61_79','working/283_missing_gene_rescue/megahit/final.contigs.fa'),('MEGAHIT_k61_76','working/283_missing_gene_rescue/megahit/final.contigs.fa'),('MEGAHIT_k61_50','working/283_missing_gene_rescue/megahit/final.contigs.fa'),('MEGAHIT_k61_62','working/283_missing_gene_rescue/megahit/final.contigs.fa')]
want={'NODE_1_length_5356_cov_42.371628','NODE_2_length_4914_cov_63.316114','NODE_3_length_1786_cov_47.040439','NODE_7_length_1055_cov_13.237000','NODE_11_length_806_cov_2.797603','NODE_14_length_711_cov_4.030048','NODE_14_length_711_cov_4.030488','k61_79','k61_76','k61_50','k61_62'}
seen={}; rows=[]; out=[]; diag=[]
for label,path in sources:
    targets = None
    if label.startswith('NODE_'): targets={label+'_length_5356_cov_42.371628',label+'_length_4914_cov_63.316114',label+'_length_1786_cov_47.040439',label+'_length_1055_cov_13.237000',label+'_length_806_cov_2.797603',label+'_length_711_cov_4.030488'}
    if label.startswith('MEGAHIT_'): targets={label.replace('MEGAHIT_','')}
    for n,s in read_fasta(path):
        if label=='C013_unique':
            s=s[:12310]+s[22000:]; n='C013_unique_no_long_repeat'
        elif label.startswith('NODE_'):
            wanted_header={'NODE_1':'NODE_1_length_5356_cov_42.371628','NODE_2':'NODE_2_length_4914_cov_63.316114','NODE_3':'NODE_3_length_1786_cov_47.040439','NODE_7':'NODE_7_length_1055_cov_13.237000','NODE_11':'NODE_11_length_806_cov_2.797603','NODE_14':'NODE_14_length_711_cov_4.030488'}[label]
            if n != wanted_header: continue
        elif label.startswith('MEGAHIT_') and n != label.replace('MEGAHIT_',''): continue
        key=min(s,rc(s)); sha=hashlib.sha256(s.encode()).hexdigest()
        if key in seen:
            rows.append((label,n,len(s),sha,'DUPLICATE_OF_'+seen[key])); continue
        seen[key]=label+'_'+n; out.append((label+'|'+n,s)); rows.append((label,n,len(s),sha,'PRIMARY_BAIT')); diag.append((label,n,len(s),sha,'PRIMARY_UNIQUE_MT_BAIT'))
with open(root/'00_baits/PRIMARY_UNIQUE_MT_BAITS.fasta','w') as f:
    for n,s in out: f.write('>'+n+'\n'+s+'\n')
with open(root/'00_baits/REPEAT_DIAGNOSTIC_BAITS.fasta','w') as f:
    c=read_fasta(src_c)[0][1]; f.write('>C013_unique_to_repeat_transition_11311_12510\n'+c[11310:12510]+'\n')
with open(root/'00_baits/bait_inventory.tsv','w') as f:
    f.write('label\theader\tbp\tsequence_sha256\tstatus\n')
    for r in rows: f.write('\t'.join(map(str,r))+'\n')
with open(root/'reports/283_autologous_bait_inventory.tsv','w') as f:
    f.write('bait_class\tlabel\theader\tbp\tsequence_sha256\trepeat_excluded\tnotes\n')
    for r in diag: f.write('PRIMARY_UNIQUE_MT_BAITS\t%s\t%s\t%s\t%s\tYES\tSequence-first bait; C013 long array excluded\n'%tuple(r[:4]))
    f.write('REPEAT_DIAGNOSTIC_BAITS\tC013_unique_to_repeat_transition_11311_12510\tC013-derived diagnostic transition\t1200\tNA\tPARTIAL\tdiagnostic only; not used as primary bait\n')
Path('reports/283_autologous_bait_inventory.tsv').write_text((root/'reports/283_autologous_bait_inventory.tsv').read_text())
