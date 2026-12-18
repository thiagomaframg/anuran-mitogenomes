#!/usr/bin/env python3
"""Extract documented rrnS/12S loci and run the authorized local BLASTn."""
from pathlib import Path
import csv, hashlib, subprocess
from Bio import SeqIO

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "reports" / "rrnS_core_nt_blast_20261007"
OUT.mkdir(parents=True, exist_ok=True)
sources = {
 "79": ("Sphaenorhynchus palustris", ROOT/"artemis_ready/all_species/079_Sphaenorhynchus_palustris.gb", "complete representation"),
 "164": ("Chiasmocleis schubarti", ROOT/"artemis_ready/all_species/164_Chiasmocleis_schubarti.gb", "partial / topology unresolved"),
 "211": ("Trachycephalus mesophaeus", ROOT/"artemis_ready/all_species/211_Trachycephalus_mesophaeus.gb", "historical core; partial / topology unresolved"),
 "230": ("Nyctimantis brunoi", ROOT/"artemis_ready/all_species/230_Nyctimantis_brunoi.gb", "historical core; partial / topology unresolved"),
 "269": ("Chiasmocleis gnoma", ROOT/"artemis_ready/all_species/269_Chiasmocleis_gnoma.gb", "complete-length representation; topology unresolved"),
 "283": ("Phyllodytes maculosus", ROOT/"pilot/Phyllodytes maculosus/novoplasty_unfiltered_optimization/seed_B/k33Contigs_1_CO784_283_unfiltered_Seed_B_k33.fasta", "C013 locus; fragmented overall representation"),
 "284": ("Phyllodytes melanomystax", ROOT/"artemis_ready/all_species/284_Phyllodytes_melanomystax.gb", "partial / topology unresolved"),
 "322": ("Thoropa miliaris", ROOT/"artemis_ready/sample322_original_order/Thoropa_miliaris_sample322_original_order_for_Artemis.gb", "original-order curation copy; topology unresolved"),
 "341": ("Dasypops schirchi", ROOT/"artemis_ready/all_species/341_Dasypops_schirchi.gb", "complete representation"),
 "342": ("Stereocyclops incrassatus", ROOT/"artemis_ready/all_species/342_Stereocyclops_incrassatus.gb", "complete representation"),
 "348": ("Chiasmocleis veracruz", ROOT/"artemis_ready/all_species/348_Chiasmocleis_veracruz.gb", "C079 reverse-complemented; topology unresolved"),
 "355": ("Stereocyclops histrio", ROOT/"artemis_ready/all_species/355_Stereocyclops_histrio.gb", "complete representation"),
}
def is_rrns(f):
 text=" ".join(x for vals in f.qualifiers.values() for x in vals).lower()
 return any(k in text for k in ("rrns", "12s", "small subunit", "12s ribosomal"))
def label(f):
 vals=[]
 for k in ("gene","product","note"): vals.extend(f.qualifiers.get(k,[]))
 return ";".join(vals)
records=[]; prov=[]
for sample,(species,path,condition) in sources.items():
 if sample=="283":
  rec=SeqIO.read(path,"fasta"); start,end,strand=491,1420,"+"; seq=str(rec.seq)[start-1:end]
  desc="C013 diagnostic rrnS/12S locus from reports/co784_common_origin_feature_inventory.tsv; no final GenBank"
  assoc="diagnostic 12S homology; fragmented overall representation"; header=rec.id
 else:
  rec=SeqIO.read(path,"genbank")
  cand=[f for f in rec.features if is_rrns(f) and f.type in ("rRNA","gene")]
  groups={}
  for f in cand: groups.setdefault((str(f.location),int(f.location.strand or 0)),[]).append(f)
  if len(groups)!=1: raise RuntimeError(f"Ambiguous rrnS loci for {sample}: {list(groups)}")
  group=next(iter(groups.values())); chosen=sorted(group,key=lambda f:(0 if f.type=="rRNA" else 1,str(f.location)))[0]
  seq=str(chosen.extract(rec).seq); start=int(chosen.location.start)+1; end=int(chosen.location.end); strand="-" if chosen.location.strand==-1 else "+"
  desc=f"{chosen.type}:{str(chosen.location)}:{label(chosen)}"; assoc=" | ".join(f"{f.type}:{str(f.location)}:{label(f)}" for f in group); header=rec.id
 qid=f"sample{sample}_rrnS"; source=str(path.relative_to(ROOT)); records.append(f">{qid} {species} | source={source} | coords={start}..{end}({strand}) | condition={condition}\n{seq}\n")
 prov.append({"sample":sample,"species":species,"query_id":qid,"source_file":source,"source_header":header,"length_bp":len(seq),"coordinates_1based":f"{start}..{end}","strand":strand,"condition":condition,"feature_selection":desc,"associated_records":assoc,"sequence_sha256":hashlib.sha256(seq.upper().encode()).hexdigest()})
(OUT/"rrnS_queries.fasta").write_text("".join(records))
with (OUT/"rrnS_query_provenance.tsv").open("w",newline="") as h:
 w=csv.DictWriter(h,fieldnames=list(prov[0]),delimiter="\t"); w.writeheader(); w.writerows(prov)
raw=OUT/"rrnS_blast_raw.tsv"; cmd=["blastn","-task","blastn","-query",str(OUT/"rrnS_queries.fasta"),"-db","/data/databases/core_nt_set26/core_nt","-evalue","1e-6","-num_threads","64","-max_target_seqs","500","-outfmt","6 qseqid sseqid saccver staxids sscinames pident length qlen qstart qend sstart send evalue bitscore qcovs qcovhsp stitle","-out",str(raw)]
(OUT/"rrnS_blast_command.txt").write_text(" ".join(cmd)+"\n")
with (OUT/"rrnS_blast.log").open("w") as log:
 r=subprocess.run(cmd,cwd=ROOT,text=True,capture_output=True); log.write(r.stdout); log.write(r.stderr); r.check_returncode()
print(OUT)
