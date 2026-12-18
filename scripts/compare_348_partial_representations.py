"""Individual preserved-contig comparisons, filtered controls and long-repeat audit."""
import csv,json,re,itertools,hashlib
from pathlib import Path
from collections import Counter
from Bio import SeqIO
from Bio.Seq import Seq
import edlib
R=Path(__file__).resolve().parents[1];W=R/'working/348_structural_curation'
def read(p):
    with (R/p).open() as f:return list(csv.DictReader(f,delimiter='\t'))
def write(p,rr):
    with (R/p).open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rr[0]),delimiter='\t');w.writeheader();w.writerows(rr)
inventory=read('reports/348_candidate_inventory.tsv');seq={r['candidate_id']:[str(z.seq).upper() for z in SeqIO.parse(r['absolute_path'],'fasta')] for r in inventory}
def fit(a,b):
    best=None
    for orientation,ss in [('FORWARD',a),('REVERSE_COMPLEMENT',str(Seq(a).reverse_complement()))]:
        z=edlib.align(ss,b+b,mode='HW',task='path')
        if best is None or z['editDistance']<best['editDistance']:best=dict(z,orientation=orientation)
    parts=[(int(n),o) for n,o in re.findall(r'(\d+)([=XID])',best['cigar'])];mat=sum(n for n,o in parts if o=='=');mis=sum(n for n,o in parts if o=='X');ind=sum(n for n,o in parts if o in 'ID')
    return dict(orientation=best['orientation'],query_bp=len(a),target_bp=len(b),target_locations=json.dumps(best['locations']),identity=100*mat/(mat+mis),mismatches=mis,indel_bp=ind,largest_indel=max([n for n,o in parts if o in 'ID'] or [0]),edit_distance=best['editDistance'],cigar=best['cigar'])
pair=[]
for a,b in itertools.combinations([c for c in seq if len(seq[c])>1],2):
    for i,s in enumerate(seq[a]):
        alternatives=[dict(fit(s,t),target_contig=j+1) for j,t in enumerate(seq[b])]
        best=min(alternatives,key=lambda x:x['edit_distance'])
        pair.append(dict(candidate_A=a,contig_A=i+1,candidate_B=b,**best))
write('working/348_structural_curation/multicontig_pairwise.tsv',pair)
filtered=[]
for row in read('reports/co784_unfiltered_seed_manifest.tsv'):
    if row.get('sample')!='348':continue
    # Field names are recovered from manifest, not assumed to be sequence files.
    vals=list(row.values());path=next((x for x in vals if 'filtered_' in x and x.endswith('.fasta')),None)
    if not path:continue
    records=list(SeqIO.parse(R/path,'fasta'));main=max(records,key=len);source='FILTERED_GO' if 'getorganelle' in path else 'FILTERED_NOVO'
    for target in ['C037','C078','C080']:
        z=fit(str(main.seq).upper(),seq[target][0]);filtered.append(dict(filtered=source,absolute_path=str(R/path),record_id=main.id,number_of_original_contigs=len(records),SHA256=hashlib.sha256((R/path).read_bytes()).hexdigest(),unfiltered=target,**z,relation='TRUNCATED_COMPATIBLE_STRUCTURE' if z['largest_indel']<50 and z['identity']>=99 else 'COMPLEX_REPEAT_MEDIATED_RELATION'))
write('reports/348_filtered_vs_unfiltered.tsv',filtered)
# exact 31-mer depth/copy context along long candidate, including additional 6.1kb span.
t=seq['C037'][0];km=Counter(t[i:i+31] for i in range(len(t)-30));rr=[]
for start in range(0,len(t),100):
    values=[km[t[i:i+31]] for i in range(start,min(len(t)-30,start+100))]
    rr.append(dict(candidate='C037',start=start+1,end=min(len(t),start+100),mean_exact_31mer_copies=sum(values)/len(values) if values else 'NA',max_exact_31mer_copies=max(values) if values else 'NA',fraction_repeated=sum(v>1 for v in values)/len(values) if values else 'NA'))
write('working/348_structural_curation/long_repeat_windows.tsv',rr)
print('MULTICONTIG_MAIN_PAIRS',[(r['candidate_A'],r['candidate_B'],r['identity'],r['largest_indel']) for r in pair if r['contig_A']==1])
print('FILTERED',[(r['filtered'],r['unfiltered'],r['identity'],r['largest_indel'],r['relation']) for r in filtered])
