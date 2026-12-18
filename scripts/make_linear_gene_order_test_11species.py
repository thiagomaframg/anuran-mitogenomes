#!/usr/bin/env python3
"""Preliminary linear gene-order comparison for the 11 single-molecule representations."""
from pathlib import Path
import hashlib
from Bio import SeqIO
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrow, Rectangle, Patch

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'artemis_ready'/'linear_gene_order_test_11species'
OUT.mkdir(parents=True,exist_ok=True)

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
('348','Chiasmocleis veracruz','artemis_ready/all_species/348_Chiasmocleis_veracruz.gb','partial','single-contig C079 Artemis representation'),
]
AMB={
 '164':'unresolved repeat-associated extension after the annotated gene-bearing segment',
 '211':'terminal topology/extension unresolved; historical core retained',
 '230':'terminal topology unresolved; core retained without extension',
 '284':'repeat-associated noncoding extension; copy number/topology unresolved',
 '348':'terminal/auxiliary repeat-associated transitions unresolved for C079',
}
COL={'CDS':'#4C78A8','rRNA':'#F58518','tRNA':'#54A24B','amb':'#BDBDBD'}
PCGS={'ND1','ND2','COX1','COX2','ATP8','ATP6','COX3','ND3','ND4L','ND4','ND5','ND6','CYTB'}
def name(f):
 q=f.qualifiers
 for k in ('gene','product','label'):
  if q.get(k): return q[k][0]
 return '?'
def features(rec):
 out=[]; seen=set(); typed_names=set()
 # Prefer typed CDS/rRNA/tRNA and avoid duplicate gene wrapper features.
 for f in rec.features:
  n=name(f)
  if f.type=='CDS' and n in PCGS: typ='CDS'
  elif f.type=='rRNA': typ='rRNA'
  elif f.type=='tRNA': typ='tRNA'
  else: continue
  typed_names.add(n)
  key=(typ,n,str(f.location),f.location.strand)
  if key in seen: continue
  seen.add(key)
  st=int(f.location.start)+1; en=int(f.location.end)
  out.append((st,en,n,typ,f.location.strand))
 # Some historical GenBanks contain only gene features. Use those as a
 # source-faithful fallback, never alongside a typed feature of the same gene.
 for f in rec.features:
  if f.type!='gene': continue
  n=name(f)
  if n in typed_names: continue
  if n in PCGS: typ='CDS'
  elif n.lower().startswith('rrn'): typ='rRNA'
  elif 'trna' in n.lower() or n.lower().startswith('trn'): typ='tRNA'
  else: continue
  key=(typ,n,str(f.location),f.location.strand)
  if key in seen: continue
  seen.add(key); st=int(f.location.start)+1; en=int(f.location.end)
  out.append((st,en,n,typ,f.location.strand))
 return sorted(out,key=lambda x:(x[0],x[1]))
def sha_seq(rec): return hashlib.sha256(str(rec.seq).upper().encode()).hexdigest()

data=[]
for sid,sp,rel,status,reprn in ROWS:
 p=ROOT/rel; rec=SeqIO.read(p,'genbank'); fs=features(rec)
 data.append(dict(id=sid,species=sp,path=rel,status=status,representation=reprn,bp=len(rec.seq),sha=sha_seq(rec),features=fs))

fig,axs=plt.subplots(len(data),1,figsize=(18,13),sharex=False)
if len(data)==1: axs=[axs]
for ax,d in zip(axs,data):
 L=d['bp']; y=0.5; scale=1000/L
 ax.set_xlim(0,1000); ax.set_ylim(0,1); ax.axis('off')
 ax.plot([0,1000],[y,y],color='#555555',lw=.8,zorder=0)
 # For partial representations, show the unannotated terminal segment as explicitly unresolved.
 max_end=max((x[1] for x in d['features']),default=0)
 if d['status']=='partial' and max_end < L:
  x=max_end*scale; w=(L-max_end)*scale
  ax.add_patch(Rectangle((x,.27),w,.46,facecolor=COL['amb'],edgecolor='#777',hatch='///',lw=.5,zorder=1))
  ax.text(x+w/2,.79,'unresolved / repeat-associated',ha='center',va='bottom',fontsize=6,color='#555')
 for st,en,n,typ,strand in d['features']:
  x=st*scale; w=max((en-st+1)*scale,.8); h=.22
  if typ=='CDS':
   # Arrow direction communicates strand; labels retain gene identity.
   dx=w if strand==1 else -w
   ax.add_patch(FancyArrow(x if strand==1 else x+w,.5,dx,0,width=h,head_width=.34,head_length=min(2.5,max(.8,w*.18)),length_includes_head=True,facecolor=COL[typ],edgecolor='white',lw=.35,zorder=3))
   ax.text(x+w/2,.77,n,ha='center',va='bottom',fontsize=6,rotation=45,color='#17365D')
  elif typ=='rRNA':
   ax.add_patch(Rectangle((x,.39),w,.22,facecolor=COL[typ],edgecolor='white',lw=.35,zorder=3)); ax.text(x+w/2,.76,n,ha='center',va='bottom',fontsize=6,color='#8C4A00')
  else:
   ax.add_patch(Rectangle((x,.43),w,.14,facecolor=COL[typ],edgecolor='white',lw=.25,zorder=3))
   # label only the tRNA identity, in compact form
   lab=n.replace('tRNA-','').replace('tRNA','').replace('trn','')
   if w>3: ax.text(x+w/2,.19,lab,ha='center',va='top',fontsize=4.5,color='#245A2A')
 ax.text(-2,.5,f"{d['id']}  {d['species']}",ha='right',va='center',fontsize=9,fontweight='bold',transform=ax.transData)
 ax.text(1002,.62,f"{L:,} bp",ha='left',va='center',fontsize=7)
 ax.text(1002,.38,('complete' if d['status']=='complete' else 'partial / topology unresolved'),ha='left',va='center',fontsize=6.5,color='#555')
 ax.text(1002,.14,f"{d['representation']}",ha='left',va='center',fontsize=5.5,color='#666')
 ax.text(0,.03,'1',fontsize=5,color='#666'); ax.text(1000,.03,f'{L:,}',ha='right',fontsize=5,color='#666')
fig.subplots_adjust(left=.28,right=.79,top=.92,bottom=.08,hspace=.55)
fig.suptitle('Preliminary linear mitochondrial gene-order comparison (11 single-molecule representations)',fontsize=14,fontweight='bold')
legend=[Patch(facecolor=COL['CDS'],label='PCG / CDS (arrow = strand)'),Patch(facecolor=COL['rRNA'],label='rRNA'),Patch(facecolor=COL['tRNA'],label='tRNA'),Patch(facecolor=COL['amb'],hatch='///',label='unresolved / repeat-associated segment')]
fig.legend(handles=legend,loc='upper center',bbox_to_anchor=(.53,.965),ncol=4,frameon=False,fontsize=8)
svg=OUT/'linear_gene_order_test_11species.svg'; png=OUT/'linear_gene_order_test_11species.png'
fig.savefig(svg,format='svg'); fig.savefig(png,dpi=220); plt.close(fig)

note=OUT/'linear_gene_order_test_11species_notes.md'
with note.open('w') as f:
 f.write('# Linear gene-order test figure\n\n')
 f.write('This is a preliminary visual comparison only. No assembly, annotation, rotation, or sequence modification was performed. Sample 283 was excluded because no continuous complete representation is available.\n\n')
 f.write('## Sources and representation\n\n')
 for d in data:
  f.write(f"- **{d['id']} — {d['species']}**: `{d['path']}`; {d['status']}; {d['representation']}; {d['bp']} bp; sequence SHA256 `{d['sha']}`. Features were read from this GenBank.\n")
 f.write('\n## Drawing conventions\n\n')
 f.write('- CDS/PCGs are blue arrows; arrow direction is the recorded strand. rRNAs are orange blocks and tRNAs are green blocks.\n')
 f.write('- For partial representations, unannotated terminal sequence after the last documented feature is shown as a hatched gray unresolved/repeat-associated segment. This is a visual uncertainty marker, not a new biological inference.\n')
 f.write('- The documented residual noncoding repeat ambiguity of sample 79 is retained as a note and is not interpreted as a resolved gene-order difference.\n')
 f.write('- Coordinates are shown in the native orientation/representation of each selected record; no new rotation or circularization was performed for this figure.\n')
 f.write('- Feature naming follows the source GenBank files; heterogeneous tRNA naming (for example `tRNA-...` versus `trn...`) was retained as source-derived labels.\n')
 f.write('\n## Limitations\n\n')
 f.write('The figure is intended to test visual comparability. It should not be treated as a final publication panel, a proof of circular topology, or a resolution of repeat-mediated architecture.\n')
print(svg); print(png); print(note)
