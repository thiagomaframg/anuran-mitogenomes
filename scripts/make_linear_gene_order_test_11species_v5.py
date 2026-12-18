#!/usr/bin/env python3
from pathlib import Path
import csv, hashlib
import sys
from Bio import SeqIO
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrow, Rectangle, Patch

ROOT=Path(__file__).resolve().parents[1]; OUT=ROOT/'artemis_ready'/'linear_gene_order_test_11species'
V6='--v6' in sys.argv
V7='--v7' in sys.argv
ROWS=[('79','Sphaenorhynchus palustris','079_Sphaenorhynchus_palustris','complete'),('269','Chiasmocleis gnoma','269_Chiasmocleis_gnoma','complete'),('322','Thoropa miliaris','322_Thoropa_miliaris','complete'),('341','Dasypops schirchi','341_Dasypops_schirchi','complete'),('342','Stereocyclops incrassatus','342_Stereocyclops_incrassatus','complete'),('355','Stereocyclops histrio','355_Stereocyclops_histrio','complete'),('164','Chiasmocleis schubarti','164_Chiasmocleis_schubarti','partial'),('211','Trachycephalus mesophaeus','211_Trachycephalus_mesophaeus','partial'),('230','Nyctimantis brunoi','230_Nyctimantis_brunoi','partial'),('284','Phyllodytes melanomystax','284_Phyllodytes_melanomystax','partial'),('348','Chiasmocleis veracruz','348_Chiasmocleis_veracruz','partial')]
PCGS={'ND1','ND2','COX1','COX2','ATP8','ATP6','COX3','ND3','ND4L','ND4','ND5','ND6','CYTB'}
COL={'CDS':'#4779A8','rRNA':'#E98A16','tRNA':'#4E9E52','amb':'#B9B9B9'}
def nm(f):
 for k in ('gene','product','label'):
  if f.qualifiers.get(k): return f.qualifiers[k][0]
 return '?'
def feats(rec):
 out=[]; seen=set(); typed=set()
 for f in rec.features:
  n=nm(f)
  if f.type=='CDS' and n in PCGS: typ='CDS'
  elif f.type=='rRNA': typ='rRNA'
  elif f.type=='tRNA': typ='tRNA'
  else: continue
  typed.add(n); k=(typ,n,str(f.location),f.location.strand)
  if k not in seen:
   seen.add(k); out.append((int(f.location.start)+1,int(f.location.end),n,typ,f.location.strand))
 for f in rec.features:
  if f.type!='gene': continue
  n=nm(f)
  if n in typed: continue
  typ='CDS' if n in PCGS else ('rRNA' if n.lower().startswith('rrn') else ('tRNA' if ('trna' in n.lower() or n.lower().startswith('trn')) else None))
  if typ:
   k=(typ,n,str(f.location),f.location.strand)
   if k not in seen:
    seen.add(k); out.append((int(f.location.start)+1,int(f.location.end),n,typ,f.location.strand))
 return sorted(out,key=lambda z:(z[0],z[1]))
def label(n):
 if V7: return {'rrnS':'12S','rrnL':'16S'}.get(n,n)
 return {'rrnS':'12S','rrnL':'16S','COX1':'COI','COX2':'COII','COX3':'COIII'}.get(n,n)
def trna(n):
 n=n.replace('tRNA-','').replace('tRNA','').replace('trn','')
 return 'trn'+{'Ser2':'S2','Ser':'S','Leu2':'L2','Leu':'L','Thr':'T','Pro':'P','Phe':'F','Val':'V','Ile':'I','Gln':'Q','Met':'M','Trp':'W','Ala':'A','Asn':'N','Cys':'C','Tyr':'Y','Asp':'D','Lys':'K','Gly':'G','Arg':'R','His':'H','Glu':'E'}.get(n,n)
data=[]
for sid,sp,stem,status in ROWS:
 rec=SeqIO.read(ROOT/'artemis_ready/all_species'/(stem+'.gb'),'genbank'); L=len(rec.seq); rev=sid=='348'; fs=[]
 for st,en,n,typ,strand in feats(rec):
  source_st,source_en,source_strand=st,en,strand
  if rev: st,en=L-en+1,L-st+1; strand=-strand if strand else strand
  fs.append(dict(start=st,end=en,gene=label(n),type=typ,strand=strand,source_start=source_st,source_end=source_en,source_strand=source_strand))
 fs.sort(key=lambda z:(z['start'],z['end'])); data.append(dict(sample=sid,species=sp,status=status,bp=L,features=fs,reverse=rev,path='artemis_ready/all_species/'+stem+'.gb',sha=hashlib.sha256(str(rec.seq).upper().encode()).hexdigest()))

MAX=max(d['bp'] for d in data); XMAX=MAX+3600
fig,axs=plt.subplots(len(data),1,figsize=(22,15),sharex=False); axs=[axs] if len(data)==1 else axs
table=[]; collision_count=0
for ax,d in zip(axs,data):
 L=d['bp']; ax.set_xlim(0,XMAX); ax.set_ylim(0,1); ax.axis('off'); ax.plot([0,L],[.5,.5],color='#666',lw=.8,zorder=0)
 maxend=max((f['end'] for f in d['features']),default=0)
 if d['status']=='partial' and maxend<L:
  w=L-maxend; ax.add_patch(Rectangle((maxend,.25),w,.5,facecolor=COL['amb'],edgecolor='#666',linestyle='--',hatch='///',lw=.7,zorder=1))
  region_label='repeat-associated segment with unresolved topology' if V7 else 'unresolved repeat-associated region'
  if V7 and w < 2200:
   tx=MAX+105; ax.plot([maxend+w/2,tx-35],[.75,.82],color='#777',lw=.45,zorder=2); ax.text(tx,.84,region_label,ha='left',va='bottom',fontsize=5.2,color='#555',clip_on=False)
  else:
   ax.text(maxend+w/2,.81,region_label,ha='center',fontsize=5.8 if V7 else 6,color='#555')
 lanes={'+':[(.82,[]),(.94,[]),(.70,[]),(.995,[])],'-':[(.18,[]),(.06,[]),(.30,[]),(.005,[])]} if V7 else {'+':[(.82,[]),(.94,[]),(.70,[])],'-':[(.18,[]),(.06,[]),(.30,[])]}
 trna_i={'+':0,'-':0}; trna_lanes={'+':[(.58,[]),(.64,[]),(.54,[]),(.70,[])],'-':[(.42,[]),(.36,[]),(.46,[]),(.30,[])]}
 for f in d['features']:
  x=f['start']; w=max(f['end']-f['start']+1,.9); sign='+' if f['strand']==1 else '-'; y=.68 if sign=='+' else .32
  if f['type']=='tRNA':
   ax.add_patch(FancyArrow(x,y,w if sign=='+' else -w,0,width=.12,head_width=.20,head_length=min(110,max(22,w*.28)),length_includes_head=True,facecolor=COL['tRNA'],edgecolor='white',lw=.25,zorder=3) if sign=='+' else FancyArrow(x+w,y,-w,0,width=.12,head_width=.20,head_length=min(110,max(22,w*.28)),length_includes_head=True,facecolor=COL['tRNA'],edgecolor='white',lw=.25,zorder=3))
   ttext=trna(f['gene']); tw=max(170,len(ttext)*42); tl=x+w/2-tw/2; tr=x+w/2+tw/2; tplaced=False
   for yy,tused in trna_lanes[sign]:
    if all(tr<a or tl>b for a,b in tused): tused.append((tl,tr)); ax.text(x+w/2,yy,ttext,ha='center',va='bottom' if yy>.5 else 'top',fontsize=4.5,rotation=90,color='#245A2A'); tplaced=True; break
   if not tplaced:
    yy=.72 if sign=='+' else .28; ax.text(x+w/2,yy,ttext,ha='center',va='bottom' if sign=='+' else 'top',fontsize=4.2,rotation=90,color='#245A2A')
  else:
   start=x if sign=='+' else x+w; dx=w if sign=='+' else -w; ax.add_patch(FancyArrow(start,y,dx,0,width=.20,head_width=.30,head_length=min(115,max(32,w*.20)),length_includes_head=True,facecolor=COL[f['type']],edgecolor='white',lw=.35,zorder=3))
   text=f['gene']; width=max(520 if V7 else 240,len(text)*(125 if V7 else 70)); left=x+w/2-width/2; right=x+w/2+width/2; placed=False
   for yy,used in lanes[sign]:
    if all(right<a or left>b for a,b in used): used.append((left,right)); ax.text(x+w/2,yy,text,ha='center',va='bottom' if yy>.5 else 'top',fontsize=6.0 if text in ('12S','16S') else 5.8,color='#17365D' if f['type']=='CDS' else '#8A4B00'); placed=True; break
   if not placed: collision_count+=1; ax.text(x+w/2,.96 if sign=='+' else .06,text,ha='center',fontsize=5.2,color='#555')
  table.append(dict(sample=d['sample'],gene=f['gene'],start=f['start'],end=f['end'],strand=sign,display_track='upper' if sign=='+' else 'lower',display_direction='right' if sign=='+' else 'left',source_start=f['source_start'],source_end=f['source_end'],source_strand=f['source_strand']))
 label_species=d['species'].replace(' ','\\ '); marker=(r'\quad\mathrm{[RC]}' if (V7 and d['sample']=='348') else ('*' if (V6 and d['sample']=='348') else ''))
 ax.text(-.045,.5,rf"$\bf{{{d['sample']}{marker}}}\quad\it{{{label_species}}}$",ha='right',va='center',fontsize=9,transform=ax.transAxes,clip_on=False)
 ax.text(MAX+950,.62,f"{L:,} bp",ha='left',va='center',fontsize=8); ax.text(MAX+950,.38,'complete' if d['status']=='complete' else 'partial / topology unresolved',ha='left',va='center',fontsize=7,color='#555')
 ax.text(0,.02,'1',fontsize=5,color='#666'); ax.text(L,.02,f'{L:,}',ha='right',fontsize=5,color='#666')
fig.subplots_adjust(left=.34,right=.84,top=.87 if V7 else .90,bottom=.06,hspace=.78 if V7 else .68)
fig.suptitle('Comparative mitochondrial gene organization across 11 primary assembly representations' if V7 else 'Preliminary linear comparison of mitochondrial gene organization (11 single-molecule representations)',fontsize=14,fontweight='bold')
if V7:
 legend=[Patch(facecolor=COL['CDS'],label='blue: protein-coding gene'),Patch(facecolor=COL['rRNA'],label='orange: 12S/16S rRNA'),Patch(facecolor=COL['tRNA'],label='green: tRNA'),Patch(facecolor=COL['amb'],hatch='///',edgecolor='#666',label='hatched gray: repeat-associated segment with unresolved topology'),Patch(facecolor='white',label='upper track: + strand; lower track: - strand'),Patch(facecolor='white',label='arrow: transcriptional orientation'),Patch(facecolor='white',label='RC: representation reverse-complemented for homologous comparative display')]
else:
 legend=[Patch(facecolor=COL['CDS'],label='blue: protein-coding genes (COI/COII/COIII)'),Patch(facecolor=COL['rRNA'],label='orange: 12S/16S rRNA'),Patch(facecolor=COL['tRNA'],label='green: tRNA (upper/lower strand tracks)'),Patch(facecolor=COL['amb'],hatch='///',edgecolor='#666',label='hatched gray: unresolved / repeat-associated region'),Patch(facecolor='white',label='upper = +; lower = -; arrow = transcriptional orientation'),Patch(facecolor='white',label='* reverse-complemented for homologous comparative display')]
fig.legend(handles=legend,loc='upper center',bbox_to_anchor=(.56,.928 if V7 else .945),ncol=3,frameon=False,fontsize=7.3 if V7 else 8)
if V7:
 scale_ax=fig.add_axes([.34,.895,.50,.025]); scale_ax.set_xlim(0,XMAX); scale_ax.set_ylim(0,1); scale_ax.set_yticks([]); scale_ax.set_xticks([0,5000,10000,15000,20000]); scale_ax.set_xticklabels(['0','5','10','15','20'],fontsize=7); scale_ax.set_xlabel('shared horizontal scale (kb)',fontsize=7,labelpad=1); scale_ax.spines['top'].set_visible(False); scale_ax.spines['left'].set_visible(False); scale_ax.spines['right'].set_visible(False); scale_ax.tick_params(axis='x',length=3,pad=1)
suffix='_v7' if V7 else ('_v6' if V6 else '_v5')
svg=OUT/f'linear_gene_order_test_11species{suffix}.svg'; png=OUT/f'linear_gene_order_test_11species{suffix}.png'; fig.savefig(svg); fig.savefig(png,dpi=220); plt.close(fig)
with (ROOT/f'linear_gene_order_test_11species{suffix}_features.tsv').open('w',newline='') as f:
 fields=['sample','gene','start','end','strand','display_track','display_direction','source_start','source_end','source_strand']; w=csv.DictWriter(f,fieldnames=fields,delimiter='\t'); w.writeheader(); w.writerows(table)
with (ROOT/f'linear_gene_order_test_11species{suffix}_notes.md').open('w') as f:
 f.write(('# Linear gene-order comparison v7\n\n' if V7 else '# Linear gene-order comparison v6\n\n' if V6 else '# Linear gene-order comparison v5\n\n')+'This is a visualization-only revision. No FASTA, GenBank, annotation, assembly, or biological analysis was modified or rerun.\n\n')
 f.write('## Strand representation\n\nFeatures with display strand `+` are drawn above the central backbone with right-pointing arrows; features with display strand `-` are drawn below it with left-pointing arrows. tRNAs follow the same two-track convention. The table records display coordinates/strand and the source coordinates/strand.\n\n')
 f.write('## Global orientation\n\nSample 348 (C079) retains the documented display-only reverse-complement orientation used in prior figures to make gene order comparable. Its source strand is preserved in the `source_strand` column; the displayed strand is the mathematically transformed strand in the reversed visual coordinate frame. No source annotation was changed. All other representations retain their prior display orientation.\n\n')
 f.write(('## Label and layout handling\n\nPCG/rRNA labels use automatic horizontal collision avoidance with multiple vertical lanes; v7 expands the available lanes conservatively and keeps the tRNA convention `trnF`–`trnP`. Display labels use `COX1`, `COX2`, `COX3`, `12S`, and `16S`; source feature coordinates and strands are unchanged. The shared 0–20 kb axis is common to all rows, and the length/status column remains separated by a fixed right margin.\n\n' if V7 else '## Label and layout handling\n\nPCG/rRNA labels are placed by a conservative horizontal-collision test using separate upper/lower vertical lanes. Display labels use conventional names `COI`, `COII`, `COIII`, `12S`, and `16S`; source feature coordinates and strands are unchanged. tRNA labels use the standardized `trnF`–`trnP` convention and are placed on the corresponding strand track. The length/status column is separated from the molecule by a fixed right margin.\n\n'))
 f.write(f'Collision fallback placements after lane allocation: {collision_count}.\n\n')
 f.write(('Gray hatched regions remain centered on the molecular backbone and are labeled `repeat-associated segment with unresolved topology`; short regions use an external callout. They have no gene strand. Sample 283 remains excluded.\n' if V7 else 'Gray hatched regions remain centered on the molecular backbone and retain the label `unresolved repeat-associated region`; they have no gene strand. Sample 283 remains excluded.\n'))
 if V7: f.write('Sample 348 is marked `348 [RC]`: representation reverse-complemented for homologous comparative display. This refers only to global visual orientation; biological feature strands are preserved in source annotations and are not biologically reassigned. The anomalous green bars previously noted for samples 79 and 322 were intentionally not addressed in this visualization-only revision.\n')
 elif V6: f.write('Sample 348 is marked with an asterisk in the figure: `* reverse-complemented for homologous comparative display`. This refers only to global visual orientation; biological feature strands are preserved in `source_strand` and represented in the transformed display coordinate frame.\n')
print(svg); print(png); print(ROOT/f'linear_gene_order_test_11species{suffix}_features.tsv'); print(ROOT/f'linear_gene_order_test_11species{suffix}_notes.md')
