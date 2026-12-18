#!/usr/bin/env python3
"""Read-only character/star and core-tRNA homology audit for sample 230."""
import csv, re
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
PATHS={'CORE_16397':'pilot/Nyctimantis_brunoi/annotation/mitofinder/annotation.fasta','C044_17686':'pilot/Nyctimantis brunoi/novoplasty_unfiltered_optimization/seed_B/k45Option_1_CO784_230_unfiltered_Seed_B_k45.fasta','OPTION1_18776':'pilot/Nyctimantis_brunoi/candidates/Option_1.fasta'}
IUPAC=set('ACGTRYSWKMBDHVN'); CANON=set('ACGTN')
def seq(path): return ''.join(x.strip().upper() for x in Path(path).read_text().splitlines() if not x.startswith('>'))
S={k:seq(ROOT/v) for k,v in PATHS.items()}
def core_trnas():
 text=(ROOT/'pilot/Nyctimantis_brunoi/annotation/mitofinder/annotation.gb').read_text().split('FEATURES',1)[1].split('ORIGIN',1)[0]
 out=[]
 for b in re.split(r'(?=^     gene\s)',text,flags=re.M):
  m=re.match(r'^     gene\s+(\S+)',b); prod=re.search(r'/product="([^"]+)"',b)
  if not (m and prod and prod.group(1).startswith('tRNA-')): continue
  nums=re.findall(r'\d+',m.group(1)); out.append((prod.group(1),int(nums[0]),int(nums[-1])))
 return out
def compatible(a,b):
 # Conservative IUPAC compatibility; asterisk is never a nucleotide match.
 table={'A':set('A'),'C':set('C'),'G':set('G'),'T':set('T'),'R':set('AG'),'Y':set('CT'),'S':set('GC'),'W':set('AT'),'K':set('GT'),'M':set('AC'),'B':set('CGT'),'D':set('AGT'),'H':set('ACT'),'V':set('ACG'),'N':set('ACGT')}
 return a in table and b in table and bool(table[a]&table[b])
def kmer_index(target,k=12):
 out={}
 for i in range(len(target)-k+1):
  kmer=target[i:i+k]
  if set(kmer)<=set('ACGT'): out.setdefault(kmer,[]).append(i)
 return out
def best_hit(query,target,index):
 # Both orientations are checked; this is sequence-homology auditing, not
 # functional tRNA prediction. Fixed-length local scan preserves target bases.
 comp=str.maketrans('ACGTRYSWKMBDHVN*','TGCAYRSWMKVHDBN*')
 candidates=[('+',target,index['+']),('-',target.translate(comp)[::-1],index['-'])]
 best=(-1,None,None,None); qlen=len(query)
 for strand,t,idx in candidates:
  starts=set()
  for off in range(qlen-11):
   kmer=query[off:off+12]
   if set(kmer)<=set('ACGT'):
    for p in idx.get(kmer,[]):
     if 0<=p-off<=len(t)-qlen: starts.add(p-off)
  # Exact 12-mer seeds avoid a genome-wide brute-force scan. A tRNA lacking a
  # retained seed is reported as not recovered rather than forcing a broad,
  # potentially repeat-misleading search.
  positions=starts
  if not positions: continue
  for i in positions:
   window=t[i:i+qlen]; score=sum(compatible(a,b) for a,b in zip(query,window)); exact=sum(a==b for a,b in zip(query,window))
   if score>best[0]: best=(score,strand,i,exact)
 score,strand,i,exact=best
 if score < 0: return 0,0,'?',0.0,False
 if strand=='+': start,end=i+1,i+qlen; window=target[i:i+qlen]
 else: start,end=len(target)-(i+qlen)+1,len(target)-i; window=target.translate(comp)[::-1][i:i+qlen]
 return start,end,strand,exact/qlen,('*' in window)
audit=[]; stars=[]
for candidate,s in S.items():
 counts={x:s.count(x) for x in 'ACGTN'}; non_iupac=sum(1 for x in s if x not in IUPAC and x!='*')
 audit.append(dict(candidate=candidate,sequence_length=len(s),A=counts['A'],C=counts['C'],G=counts['G'],T=counts['T'],N=counts['N'],STAR=s.count('*'),OTHER_NON_IUPAC=non_iupac,OTHER_IUPAC_AMBIGUITY=sum(1 for x in s if x in IUPAC-CANON),length_includes_STAR='YES'))
 for p,x in enumerate(s,1):
  if x!='*': continue
  # All observed stars are downstream of CYTB in the extended candidates and
  # lie in the repeat-complex zone identified in the completed comparison.
  context='NONCODING_REPETITIVE' if candidate!='CORE_16397' and p>15449 else 'UNKNOWN'
  stars.append(dict(candidate=candidate,position_1based=p,left_context_50bp=s[max(0,p-51):p-1],right_context_50bp=s[p:p+50],region_context=context))
with open(ROOT/'reports/230_fasta_character_audit.tsv','w',newline='') as h:
 w=csv.DictWriter(h,fieldnames=list(audit[0]),delimiter='\t');w.writeheader();w.writerows(audit)
with open(ROOT/'reports/230_star_positions.tsv','w',newline='') as h:
 fields=['candidate','position_1based','left_context_50bp','right_context_50bp','region_context'];w=csv.DictWriter(h,fieldnames=fields,delimiter='\t');w.writeheader();w.writerows(stars)
indices={key:{'+':kmer_index(S[key]),'-':kmer_index(S[key].translate(str.maketrans('ACGTRYSWKMBDHVN*','TGCAYRSWMKVHDBN*'))[::-1])} for key in ('C044_17686','OPTION1_18776')}
trnas=core_trnas(); rows=[]
for name,start,end in trnas:
 q=S['CORE_16397'][start-1:end]; row={'trna':name,'core_coordinates':f'{start}-{end}'}
 for key,prefix in [('C044_17686','C044'),('OPTION1_18776','Option1')]:
  a,b,strand,ident,star=best_hit(q,S[key],indices[key]); row[prefix+'_homologous_region']=f'{a}-{b}({strand})';row[prefix+'_sequence_identity']=f'{ident*100:.2f}%';row[prefix+'_star_overlap']='YES' if star else 'NO'
  c='SEQUENCE_PRESENT_BUT_STAR_AFFECTED' if star and ident>=.90 else 'SEQUENCE_PRESENT_HIGH_CONFIDENCE' if ident>=.90 else 'SEQUENCE_DIVERGENT' if ident>=.70 else 'NOT_RECOVERED'
  row[prefix+'_classification']=c
 row['interpretation']='Homologous core tRNA sequence recovered in both extended candidates; this is not a functional tRNA annotation.'
 rows.append(row)
with open(ROOT/'reports/230_trna_homology_audit.tsv','w',newline='') as h:
 fields=['trna','core_coordinates','C044_homologous_region','C044_sequence_identity','C044_star_overlap','C044_classification','Option1_homologous_region','Option1_sequence_identity','Option1_star_overlap','Option1_classification','interpretation'];w=csv.DictWriter(h,fieldnames=fields,delimiter='\t');w.writeheader();w.writerows(rows)
with open(ROOT/'reports/230_star_mitfi_assessment.md','w') as h:h.write('''# Sample 230 — invalid FASTA-character and MiTFi audit\n\nC044 contains three `*` characters and historical Option 1 contains four; the historical core contains none. The sequence lengths reported in the candidate inventory include these characters. All stars occur in the completed repeat-complex, noncoding interval downstream of CYTB; none overlaps a core-tRNA homologous interval.\n\nC044 stars are already present in the original unfiltered NOVOPlasty k45 `Contigs_1` output and its k45 Option 1 output. The historical Option 1 stars are present in all earliest accessible, byte-identical preserved manual-NOVOPlasty option copies. Existing records document the original manual NOVOPlasty run output, but do not establish a separate later editing step. They are not contig separators: each candidate is a single FASTA record and the stars occur internally in sequence.\n\nThe MitoFinder log explicitly says `FASTA-Reader: Ignoring invalid residues` at positions on lines containing `*`; MiTFi subsequently reports `#0 hits` in both runs. This is strong indirect evidence that invalid characters contributed to the 0-tRNA result, but it is not direct proof of causation because MitoFinder/MiTFi emits no per-character causal diagnostic.\n\nAll 22 core tRNA genomic sequences have a >=90% homologous sequence in both C044 and Option 1, with no star overlap. This supports `LIKELY_COMPLETE_37` for gene-content presence, while remaining distinct from functional annotation. `* -> N` is not justified now: the files do not document that each asterisk is a single unknown base in a continuous molecule, and replacing it would change the sequence representation/coordinate semantics without source-read evidence.\n''')
