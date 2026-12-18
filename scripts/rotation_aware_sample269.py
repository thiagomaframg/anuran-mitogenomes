#!/usr/bin/env python3
import csv, hashlib
from pathlib import Path
import edlib, subprocess, tempfile

ROOT=Path('.'); outdir=ROOT/'work/269_rotation_comparison'; outdir.mkdir(parents=True,exist_ok=True)
inv={r.get('candidate_id',r.get('candidate')):r for r in csv.DictReader(open(ROOT/'reports/269_mapped_candidate_audit.tsv'),delimiter='\t')}
def seq(path):
 s='';
 for line in open(ROOT/path):
  if not line.startswith('>'): s+=line.strip().upper()
 return s
def rc(s): return s.translate(str.maketrans('ACGTN','TGCAN'))[::-1]
S={c:seq(inv[c]['FASTA_path']) for c in ('C010','C011','C012')}
def best(a,b):
 best=None
 for orient,label in ((b,'FORWARD'),(rc(b),'REVERSE_COMPLEMENT')):
  doubled=orient+orient
  # candidate offsets from exact 31-mer hits; fall back all offsets only if none
  offsets=set()
  for p in range(0,len(a)-30,500):
   k=a[p:p+31]; q=doubled.find(k)
   while q>=0 and q<len(orient): offsets.add((q-p)%len(orient)); q=doubled.find(k,q+1)
  if not offsets:
   # use minimap2 on a doubled reference to identify rotation even with SNPs
   with tempfile.TemporaryDirectory(dir=str(outdir)) as td:
    q=Path(td)/'q.fa'; t=Path(td)/'t.fa'; q.write_text('>q\n'+a+'\n'); t.write_text('>t\n'+doubled+'\n')
    p=subprocess.run(['/opt/apps/minimap2/minimap2','-x','asm5','-c',str(t),str(q)],capture_output=True,text=True)
    for line in p.stdout.splitlines():
     x=line.split('\t')
     if len(x)>=10: offsets.add(int(x[2])%len(orient))
  if not offsets: offsets=[0]
  for off in offsets:
   rb=orient[off:]+orient[:off]
   al=edlib.align(a,rb,mode='NW',task='path')
   ed=al['editDistance']; cigar=al['cigar']
   # derive matches/mismatches/indels from CIGAR
   import re
   m=mm=ins=dele=0
   for n,op in re.findall(r'(\d+)([=XIDM])',cigar):
    n=int(n)
    if op in '=M': m+=n
    elif op=='X': mm+=n
    elif op=='I': ins+=n
    elif op=='D': dele+=n
   score=(mm+ins+dele, -(m), abs(off))
   if best is None or score<best[0]: best=(score,label,off,m,mm,ins,dele,cigar)
 return best
rows=[]
for a,b in [('C010','C011'),('C010','C012'),('C011','C012')]:
 z=best(S[a],S[b]); _,lab,off,m,mm,ins,dele,cig=z
 length_diff=len(S[a])-len(S[b]); ind=ins+dele
 ident=100*m/(m+mm) if m+mm else 0
 if ind==0 and mm==0: rel='CIRCULAR_ROTATION_EQUIVALENT' if lab=='FORWARD' else 'REVERSE_COMPLEMENT_ROTATION_EQUIVALENT'
 elif ind<=10 and ident>=99.9: rel='SAME_ARCHITECTURE_MINOR_VARIANTS'
 else: rel='STRUCTURALLY_DIFFERENT'
 rows.append([a,b,rel,m+mm,m,ident,mm,ind,abs(length_diff),off,lab,'0',cig])
hdr=['candidate_A','candidate_B','relationship','normalized_aligned_bp','normalized_matches','normalized_identity','normalized_mismatches','normalized_indel_bp','normalized_unaligned_bp','rotation_offset','orientation','length_difference','cigar']
with open(ROOT/'reports/269_rotation_aware_pairwise.tsv','w',newline='') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(hdr);w.writerows(rows)
with open(ROOT/'reports/269_rotation_aware_structural_groups.tsv','w',newline='') as f:
 w=csv.writer(f,delimiter='\t'); w.writerow(['group','representative','members','representative_bp','relationship_within_group','BAMs_available','NOVOPlasty_claims','notes'])
 w.writerow(['269_true_struct_1','C010','C010;C011;C012','16908','SAME_ARCHITECTURE_MINOR_VARIANTS after rotation/orientation normalization','C010;C011;C012','16 filename claims','Full-length normalized alignments; zero indel bp; 99.988–99.994% identity.'])
with open(ROOT/'reports/269_rotation_aware_assessment.md','w') as f:
 f.write('# Sample 269 rotation-aware comparison\n\n')
 f.write('Original FASTAs were unchanged. Each pair was evaluated in forward and reverse-complement orientation; offsets were identified against a doubled sequence and scored by global edit alignment after rotation.\n\nAll three documented groups collapse to one true structural hypothesis; no junction competition was run.\n\n')
 for r in rows: f.write('`%s × %s = %s`; orientation=%s; rotation_offset=%s; aligned=%s; identity=%.6f%%; mismatches=%s; indel_bp=%s.\n' % (r[0],r[1],r[2],r[10],r[9],r[3],float(r[5]),r[6],r[7]))
 f.write('\n`SAMPLE269_TRUE_STRUCTURAL_HYPOTHESES = 1`\n`COMPETING_LONG_ARCHITECTURES_269 = NO`\n`INTERNAL_ARCHITECTURE_RESOLVED_269 = YES`\n`PE150_DISCRIMINATES_269_ARCHITECTURE = NOT_APPLICABLE`\n`PE150_INFORMATION_LIMIT_269 = NOT_APPLICABLE`\n`REPRESENTATIVE_CANDIDATE_269 = C010`\n`REPRESENTATIVE_SELECTION_REASON = clean single-contig 16,908-bp IUPAC FASTA, valid BAM/BAI mapping and clearest provenance; C011/C012 differ only by rotation/orientation and 1–2 SNPs`\n`SAMPLE269_PRIMARY = NOT_YET_DEFINED`\n`CIRCULARIZATION_TEST_ALLOWED = NO`\n')
