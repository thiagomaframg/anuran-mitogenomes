#!/usr/bin/env python3
"""Revised visual-only version of the 11-species linear gene-order test figure."""
from pathlib import Path
import hashlib
from Bio import SeqIO
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrow, Rectangle, Patch
import sys

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'artemis_ready'/'linear_gene_order_test_11species'
V3='--v3' in sys.argv
V4='--v4' in sys.argv
ROWS=[
('79','Sphaenorhynchus palustris','artemis_ready/all_species/079_Sphaenorhynchus_palustris.gb','complete','final curated C003'),
('269','Chiasmocleis gnoma','artemis_ready/all_species/269_Chiasmocleis_gnoma.gb','complete','final curated C010'),
('322','Thoropa miliaris','artemis_ready/all_species/322_Thoropa_miliaris.gb','complete','final curated C028'),
('341','Dasypops schirchi','artemis_ready/all_species/341_Dasypops_schirchi.gb','complete','final curated C033'),
('342','Stereocyclops incrassatus','artemis_ready/all_species/342_Stereocyclops_incrassatus.gb','complete','final curated C035'),
('355','Stereocyclops histrio','artemis_ready/all_species/355_Stereocyclops_histrio.gb','complete','final curated C041'),
('164','Chiasmocleis schubarti','artemis_ready/all_species/164_Chiasmocleis_schubarti.gb','partial','single-contig C009 Artemis representation'),
('211','Trachycephalus mesophaeus','artemis_ready/all_species/211_Trachycephalus_mesophaeus.gb','partial','historical H001 core'),
('230','Nyctimantis brunoi','artemis_ready/all_species/230_Nyctimantis_brunoi.gb','partial','historical 16,397-bp core'),
('284','Phyllodytes melanomystax','artemis_ready/all_species/284_Phyllodytes_melanomystax.gb','partial','single-contig C021 Artemis representation'),
('348','Chiasmocleis veracruz','artemis_ready/all_species/348_Chiasmocleis_veracruz.gb','partial','single-contig C079 Artemis representation'),]
PCGS={'ND1','ND2','COX1','COX2','ATP8','ATP6','COX3','ND3','ND4L','ND4','ND5','ND6','CYTB'}
COL={'CDS':'#4779A8','rRNA':'#E98A16','tRNA':'#4E9E52','amb':'#B9B9B9'}
def name(f):
 for k in ('gene','product','label'):
  if f.qualifiers.get(k): return f.qualifiers[k][0]
 return '?'
def feats(rec):
 out=[]; seen=set(); typed=set()
 for f in rec.features:
  n=name(f)
  if f.type=='CDS' and n in PCGS: typ='CDS'
  elif f.type=='rRNA': typ='rRNA'
  elif f.type=='tRNA': typ='tRNA'
  else: continue
  typed.add(n); key=(typ,n,str(f.location),f.location.strand)
  if key in seen: continue
  seen.add(key); out.append((int(f.location.start)+1,int(f.location.end),n,typ,f.location.strand))
 for f in rec.features:
  if f.type!='gene': continue
  n=name(f)
  if n in typed: continue
  typ='CDS' if n in PCGS else ('rRNA' if n.lower().startswith('rrn') else ('tRNA' if ('trna' in n.lower() or n.lower().startswith('trn')) else None))
  if not typ: continue
  key=(typ,n,str(f.location),f.location.strand)
  if key not in seen:
   seen.add(key); out.append((int(f.location.start)+1,int(f.location.end),n,typ,f.location.strand))
 return sorted(out,key=lambda z:(z[0],z[1]))
def short_trna(n):
 n=n.replace('tRNA-','').replace('tRNA','').replace('trn','')
 return 'trn'+{'Ser2':'S2','Ser':'S','Leu2':'L2','Leu':'L','Thr':'T','Pro':'P','Phe':'F','Val':'V','Ile':'I','Gln':'Q','Met':'M','Trp':'W','Ala':'A','Asn':'N','Cys':'C','Tyr':'Y','Asp':'D','Lys':'K','Gly':'G','Arg':'R','His':'H','Glu':'E'}.get(n,n)
def display_name(n):
 return {'rrnS':'12S','rrnL':'16S'}.get(n,n)
data=[]
for sid,sp,rel,status,reprn in ROWS:
 rec=SeqIO.read(ROOT/rel,'genbank'); L=len(rec.seq); reverse=(sid=='348')
 fs=[]
 for st,en,n,typ,strand in feats(rec):
  if reverse:
   st,en=L-en+1,L-st+1; strand=-strand if strand else strand
  fs.append((st,en,n,typ,strand))
 fs.sort(key=lambda z:(z[0],z[1]))
 data.append(dict(id=sid,species=sp,path=rel,status=status,representation=reprn,bp=L,sha=hashlib.sha256(str(rec.seq).upper().encode()).hexdigest(),features=fs,reverse=reverse))

MAX_BP=max(d['bp'] for d in data) if (V3 or V4) else 1000
XMAX=MAX_BP+3200 if V4 else MAX_BP
fig,axs=plt.subplots(len(data),1,figsize=(21,13.5),sharex=False)
if len(data)==1: axs=[axs]
for ax,d in zip(axs,data):
 L=d['bp']; scale=1 if (V3 or V4) else 1000/L; y=.5; ax.set_xlim(0,XMAX); ax.set_ylim(0,1); ax.axis('off'); ax.plot([0,L*scale],[y,y],color='#666',lw=.8,zorder=0)
 max_end=max((x[1] for x in d['features']),default=0)
 if d['status']=='partial' and max_end<L:
  x=max_end*scale; w=(L-max_end)*scale
  ax.add_patch(Rectangle((x,.25),w,.50,facecolor=COL['amb'],edgecolor='#666',linestyle='--',hatch='///',lw=.7,zorder=1))
  ax.text(x+w/2,.80,'unresolved repeat-associated region',ha='center',va='bottom',fontsize=6,color='#555')
 ti=0
 label_lanes=[[],[],[],[]] if V4 else None
 lane_y=[.84,.96,.14,.26]
 def label_position(center,label):
  if not V4: return (.79,28,7)
  # Conservative text footprint in bp units; deliberately overestimates
  # dense labels such as ATP8/ATP6/COX3 to prevent visible collisions.
  width=max(240,len(label)*70); left=center-width/2; right=center+width/2
  for i,lane in enumerate(label_lanes):
   if all(right<a or left>b for a,b in lane):
    lane.append((left,right)); return (lane_y[i],0,6.2 if label in ('12S','16S') else 5.8)
  label_lanes[0].append((left,right)); return (lane_y[0],0,5.3)
 for st,en,n,typ,strand in d['features']:
  x=st*scale; w=max((en-st+1)*scale,.9)
  if typ=='CDS':
   dx=w if strand==1 else -w; start=x if strand==1 else x+w
   ax.add_patch(FancyArrow(start,.5,dx,0,width=.23,head_width=.35,head_length=min(2.3,max(.8,w*.18)),length_includes_head=True,facecolor=COL[typ],edgecolor='white',lw=.35,zorder=3))
   lab=display_name(n); ly,rot,fs=label_position(x+w/2,lab)
   ax.text(x+w/2,ly,lab,ha='center',va='bottom' if ly>.5 else 'top',fontsize=fs,rotation=rot,color='#17365D')
  elif typ=='rRNA':
   ax.add_patch(Rectangle((x,.38),w,.24,facecolor=COL[typ],edgecolor='white',lw=.4,zorder=3)); lab=display_name(n); ly,rot,fs=label_position(x+w/2,lab); ax.text(x+w/2,ly,lab,ha='center',va='bottom' if ly>.5 else 'top',fontsize=fs,rotation=rot,color='#8A4B00')
  else:
   ax.add_patch(Rectangle((x,.39),w,.22,facecolor=COL[typ],edgecolor='white',lw=.3,zorder=3))
   if w>2.2:
    yy=.18 if ti%2==0 else .82; va='top' if ti%2==0 else 'bottom'; tl=short_trna(n)
    ax.text(x+w/2,yy,tl,ha='center',va=va,fontsize=4.2,rotation=90,color='#245A2A')
   ti+=1
 # Put the complete label outside the plotting coordinate system so it cannot
 # collide with the first gene block; keep sample number and italic species
 # as separate text objects for reliable spacing in SVG/PDF renderers.
 label_species=d['species'].replace(' ','\\ ')
 ax.text(-.045,.5,rf"$\bf{{{d['id']}}}\quad\it{{{label_species}}}$",ha='right',va='center',fontsize=9,transform=ax.transAxes,clip_on=False)
 col_x=MAX_BP+900 if V4 else MAX_BP+280
 ax.text(col_x,.62,f"{L:,} bp",ha='left',va='center',fontsize=8)
 ax.text(col_x,.38,'complete' if d['status']=='complete' else 'partial / topology unresolved',ha='left',va='center',fontsize=7,color='#555')
 ax.text(0,.03,'1',fontsize=5,color='#666'); ax.text(L,.03,f'{L:,}',ha='right',fontsize=5,color='#666')
fig.subplots_adjust(left=.36,right=.80,top=.90,bottom=.07,hspace=.58)
fig.suptitle('Preliminary linear comparison of mitochondrial gene organization (11 single-molecule representations)',fontsize=14,fontweight='bold')
legend=[Patch(facecolor=COL['CDS'],label='PCG / CDS (arrow = strand)'),Patch(facecolor=COL['rRNA'],label='rRNA'),Patch(facecolor=COL['tRNA'],label='tRNA labels: trnF–trnP'),Patch(facecolor=COL['amb'],hatch='///',edgecolor='#666',label='unresolved / repeat-associated segment'),Patch(facecolor='white',label='shared horizontal scale (bp)')]
fig.legend(handles=legend,loc='upper center',bbox_to_anchor=(.55,.944),ncol=4,frameon=False,fontsize=8)
suffix='_v4' if V4 else ('_v3' if V3 else '_v2')
svg=OUT/f'linear_gene_order_test_11species{suffix}.svg'; png=OUT/f'linear_gene_order_test_11species{suffix}.png'
fig.savefig(svg,format='svg'); fig.savefig(png,dpi=220); plt.close(fig)
note=OUT/f'linear_gene_order_test_11species{suffix}_notes.md'
with note.open('w') as f:
 f.write(('# Revised linear gene-order test figure v4\n\n' if V4 else ('# Revised linear gene-order test figure v3\n\n' if V3 else '# Revised linear gene-order test figure\n\n')))
 f.write('This revision changes only visualization. No assembly, annotation, sequence, coordinate, or biological analysis was performed. Sample 283 remains excluded.\n\n')
 f.write(('## Visual adjustments\n\n- A single horizontal coordinate scale is shared by every row (0–22,011 bp); row lengths are drawn in true bp proportion and are not normalized.\n- PCG/rRNA labels are assigned automatically to non-overlapping vertical lanes; font size is reduced only when all lanes are occupied.\n- The length/status column was moved farther right, leaving a fixed margin after the molecular representation.\n- Ribosomal labels are displayed as `12S` and `16S` instead of `rrnS` and `rrnL`.\n- tRNA blocks use the standardized `trnF`–`trnP` convention.\n- Unresolved terminal/repeat-associated segments retain gray hatching with a dashed border.\n\n' if V4 else ('## Visual adjustments\n\n- A single horizontal coordinate scale is shared by every row (0–22,011 bp); row lengths are drawn in true bp proportion and are not normalized.\n- PCG labels were enlarged and kept as moderately angled labels; rRNA labels were enlarged.\n- tRNA blocks were made taller and use the standardized `trnF`–`trnP` abbreviation convention, alternating above/below the line to reduce overlap.\n- The legend now states the shared bp scale and the standardized tRNA labels.\n- The right column contains only representation length and `complete` or `partial / topology unresolved`.\n- Unresolved terminal/repeat-associated segments retain gray hatching with a dashed border and a standardized short label. Species names are italicized.\n\n' if V3 else '## Visual adjustments\n\n- The title was replaced as requested.\n- PCG labels were enlarged and kept as moderately angled labels; rRNA labels were enlarged.\n- tRNA blocks were made taller and labeled with compact consistent abbreviations, alternating above/below the line to reduce overlap.\n- The right column now contains only representation length and `complete` or `partial / topology unresolved`.\n- Unresolved terminal/repeat-associated segments retain gray hatching with a dashed border and a standardized short label. Species names are italicized.\n\n')))
 f.write('## Orientation\n\n')
 f.write('Sample 348 (C079) was visually mirrored because its source annotation is predominantly on the opposite strand and its native display began with CYTB, unlike the comparable mitogenome order. This is a display-only reorientation: the source sequence, coordinates, strands, and annotation were not changed. The other samples retain their source display orientation.\n\n')
 f.write('## Sources\n\n')
 for d in data: f.write(f"- **{d['id']} — {d['species']}**: `{d['path']}`; {d['status']}; {d['representation']}; {d['bp']} bp; sequence SHA256 `{d['sha']}`.\n")
 f.write('\n## Remaining limitations\n\n- Partial representations remain partial/topology-unresolved; gray regions are documentary visual markers, not inferred joins.\n- Sample 79 residual noncoding repeat ambiguity remains documented separately and is not resolved by this figure.\n- The figure is a preliminary comparison, not a final article panel or proof of molecular circularity.\n')
print(svg); print(png); print(note)
