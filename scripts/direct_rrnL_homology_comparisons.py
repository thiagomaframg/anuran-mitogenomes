#!/usr/bin/env python3
"""Directed rrnL comparisons from existing BLAST hits; no BLAST rerun."""
from pathlib import Path
import csv, re, subprocess, hashlib, tempfile
from collections import defaultdict
from Bio import SeqIO, AlignIO

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "reports" / "rrnL_core_nt_blast_20261007"
DB = "/data/databases/core_nt_set26/core_nt"
qrecords = {r.id: str(r.seq).upper() for r in SeqIO.parse(OUT / "rrnL_queries.fasta", "fasta")}
expected = {"sample79_rrnL":"Sphaenorhynchus palustris","sample164_rrnL":"Chiasmocleis schubarti","sample211_rrnL":"Trachycephalus mesophaeus","sample230_rrnL":"Nyctimantis brunoi","sample269_rrnL":"Chiasmocleis gnoma","sample283_rrnL":"Phyllodytes maculosus","sample284_rrnL":"Phyllodytes melanomystax","sample322_rrnL":"Thoropa miliaris","sample341_rrnL":"Dasypops schirchi","sample342_rrnL":"Stereocyclops incrassatus","sample348_rrnL":"Chiasmocleis veracruz","sample355_rrnL":"Stereocyclops histrio"}

def parse_species(title):
    m = re.match(r"^([A-Z][A-Za-z-]+) ([a-z][A-Za-z-]+)(?:\s|$)", title or "")
    return f"{m.group(1)} {m.group(2)}" if m else "UNRESOLVED"

def collapse():
    fields = "qseqid sseqid saccver staxids sscinames pident length qlen qstart qend sstart send evalue bitscore qcovs qcovhsp stitle".split()
    rows=[]
    for line in (OUT/"rrnL_blast_raw.tsv").read_text().splitlines():
        v=line.split("\t")
        if len(v)!=len(fields): continue
        d=dict(zip(fields,v)); d["bitscore"]=float(d["bitscore"]); d["pident"]=float(d["pident"]); d["qcovs"]=float(d["qcovs"]); d["length"]=int(d["length"])
        rows.append(d)
    byq=defaultdict(list)
    for d in rows: byq[d["qseqid"]].append(d)
    out={}
    for q, rr in byq.items():
        bys={}
        for d in rr: bys.setdefault(d["saccver"],[]).append(d)
        best=[]
        for acc, hs in bys.items():
            b=sorted(hs,key=lambda x:(-x["bitscore"],-x["qcovs"],-x["pident"],-x["length"]))[0].copy()
            b["literal_species"]=parse_species(b["stitle"]); best.append(b)
        best.sort(key=lambda x:(-x["bitscore"],-x["qcovs"],-x["pident"],-x["length"]))
        for i,b in enumerate(best,1): b["global_rank"]=i
        out[q]=best
    return out

def extract(accessions, outfa):
    cmd=["blastdbcmd","-db",DB,"-entry",",".join(accessions),"-outfmt","%f"]
    r=subprocess.run(cmd,capture_output=True,text=True,check=True)
    outfa.write_text(r.stdout)
    return cmd

def align_pair(qid, accession, subject_fasta, outaln):
    with tempfile.TemporaryDirectory(prefix="rrnl_pair_") as td:
        inp=Path(td)/"pair.fa"
        q= qrecords[qid]
        subject_lines = subject_fasta.read_text().splitlines()
        inp.write_text(f">{qid}\n{q}\n" + "\n".join(subject_lines) + "\n")
        r=subprocess.run(["mafft","--auto","--quiet",str(inp)],capture_output=True,text=True,check=True)
        outaln.write_text(r.stdout)
    return r.stdout

def stats(aln_text, qid, window=None):
    from io import StringIO
    recs=list(AlignIO.read(StringIO(aln_text),"fasta"))
    q=next((r for r in recs if r.id==qid or r.id.startswith(qid+"|")), None)
    s=next((r for r in recs if r is not q), None)
    if q is None or s is None:
        raise RuntimeError(f"Unexpected MAFFT records for {qid}: {[r.id for r in recs]}")
    qpos=0; vals=[]
    for qb,sb in zip(str(q.seq).upper(),str(s.seq).upper()):
        if qb!='-': qpos+=1
        if qb=='-' or window and not(window[0]<=qpos<=window[1]): continue
        vals.append((qpos,qb,sb))
    comparable=[x for x in vals if x[1] in 'ACGT' and x[2] in 'ACGT']
    matches=sum(a==b for _,a,b in comparable); mismatches=len(comparable)-matches
    gaps=sum(1 for _,a,b in vals if a=='-' or b=='-')
    return {"query_start":min((x[0] for x in vals),default=""),"query_end":max((x[0] for x in vals),default=""),"columns":len(vals),"comparable_acgt":len(comparable),"matches":matches,"mismatches":mismatches,"gaps":gaps,"identity_percent":round(100*matches/len(comparable),4) if comparable else "","p_distance":round(mismatches/len(comparable),6) if comparable else ""}

allhits=collapse()
sets={
 "sample269_rrnL":["MG020782.1","MG020774.1","KM509112.1","MT992096.1","JN604510.1","GQ891752.1","KM509109.1","MG020781.1","JX564893.1","NC_039411.1"],
 "sample79_rrnL":[x["saccver"] for x in allhits["sample79_rrnL"][:5]],
 "sample164_rrnL":[x["saccver"] for x in allhits["sample164_rrnL"][:5]],
 "sample283_rrnL":["MN961802.1","MN961816.1","MN961821.1","AY843721.1","MN961824.1"],
 "sample348_rrnL":["KM509112.1","KC822476.1","JN604510.1","KM509109.1","MT992096.1"],
}
allacc=sorted(set(a for xs in sets.values() for a in xs))
refpath=OUT/"directed_reference_sequences.fasta"
cmd=extract(allacc,refpath)
refseq={r.id.split()[0]:str(r.seq).upper() for r in SeqIO.parse(refpath,"fasta")}
with (OUT/"directed_alignment_commands.txt").open("w") as h:
    h.write("Reference extraction command:\n"+" ".join(cmd)+"\nPairwise alignment: MAFFT --auto --quiet on each query/reference pair; no BLAST rerun.\n")

rows=[]
alndir=OUT/"directed_alignments"; alndir.mkdir(exist_ok=True)
for qid, accs in sets.items():
    for acc in accs:
        # construct subject-only fasta from extracted record
        sf=OUT/("tmp_"+acc.replace('.','_')+".fa")
        sf.write_text(f">{acc}\n{refseq[acc]}\n")
        txt=align_pair(qid,acc,sf,alndir/(qid+"__"+acc+".fa"))
        for label,win in [("full_alignment",None)]:
            st=stats(txt,qid,win); h=next(x for x in allhits[qid] if x["saccver"]==acc)
            rows.append({"query":qid,"query_species":expected[qid],"accession":acc,"literal_species":h["literal_species"],"region_label":label,**st,"blast_pident":h["pident"],"blast_qcovs":h["qcovs"],"blast_length":h["length"],"blast_global_rank":h["global_rank"]})
        sf.unlink()
fields=list(rows[0])
with (OUT/"directed_rrnL_comparisons.tsv").open("w",newline="") as h:
    w=csv.DictWriter(h,fieldnames=fields,delimiter="\t"); w.writeheader(); w.writerows(rows)

# Sample 269 segment distribution for the two key full-query references.
seg=[]
for acc in ("MG020782.1","MG020774.1"):
    sf=OUT/("tmp_seg_"+acc.replace('.','_')+".fa"); sf.write_text(f">{acc}\n{refseq[acc]}\n")
    txt=align_pair("sample269_rrnL",acc,sf,alndir/("sample269_rrnL__"+acc+"_segments.fa")); sf.unlink()
    for name,win in (("Q1_500",(1,500)),("Q501_1000",(501,1000)),("Q1001_end",(1001,len(qrecords["sample269_rrnL"])))):
        st=stats(txt,"sample269_rrnL",win); seg.append({"query":"sample269_rrnL","accession":acc,"region_label":name,**st})
with (OUT/"sample269_rrnL_segment_identity.tsv").open("w",newline="") as h:
    w=csv.DictWriter(h,fieldnames=list(seg[0]),delimiter="\t"); w.writeheader(); w.writerows(seg)

# Harmonized top-five species with current documented synonym grouping.
syn={"Phrynohyas venulosa":"Trachycephalus venulosus","Trachycephalus venulosus":"Trachycephalus venulosus","Aparasphenodon brunoi":"Nyctimantis brunoi"}
top=[]
for q, hits in allhits.items():
    seen=set(); rank=0
    for b in hits:
        harm=syn.get(b["literal_species"],b["literal_species"])
        if harm=="UNRESOLVED" or harm in seen: continue
        seen.add(harm); rank+=1
        if rank<=5:
            src = "shared local taxid 213803 for Phrynohyas/Trachycephalus venulosa records" if harm=="Trachycephalus venulosus" and b["literal_species"]!=harm else ("references/reference_manifest.tsv; references/ncbi_summaries.json" if b["saccver"]=="AY843567.1" else "NONE")
            o={k:b.get(k,"") for k in b}; o.update({"harmonized_species":harm,"harmonization_source":src,"rank_harmonized":rank}); top.append(o)
fields2=list(top[0])
with (OUT/"rrnL_blast_top5_species_harmonized_v2.tsv").open("w",newline="") as h:
    w=csv.DictWriter(h,fieldnames=fields2,delimiter="\t"); w.writeheader(); w.writerows(top)

(OUT/"directed_rrnL_interpretation.md").write_text("""# Directed rrnL comparisons\n\nNo complete BLAST search was repeated. Reference accessions were extracted from the existing local BLAST result set with `blastdbcmd`; each query/reference pair was aligned with MAFFT `--auto --quiet`. Identity uses only columns where both query and subject are A/C/G/T; p-distance is mismatches divided by those comparable columns. Gaps and ambiguous bases are not counted as matches or automatic differences.\n\n## Sample 211 nomenclature\n\nThe local database assigns taxid 213803 to both literal records `Trachycephalus venulosus` (FJ882779.1) and `Phrynohyas venulosa` (AY549362.1). They are therefore grouped for this report as the harmonized taxon `Trachycephalus venulosus`, while literal titles remain in the tables. This is a database-taxid equivalence, not a new taxonomic inference.\n\n## Sample 269\n\nMG020782.1 (Scaphiophryne boribory) and MG020774.1 (Chiasmocleis ventrimaculata) were compared directly with the full 1,497-bp query, together with other relevant Chiasmocleis and Scaphiophryne accessions. Full and segment-wise results are in `directed_rrnL_comparisons.tsv` and `sample269_rrnL_segment_identity.tsv`. Segment-wise identities should be interpreted with their comparable-site denominators; the comparison tests whether affinity changes consistently along the query, not whether the sequence is chimeric.\n\n## Priority samples\n\nPairwise comparable-region summaries for 79, 164, 269, 283 and 348 are in `directed_rrnL_comparisons.tsv`. Partial references have fewer comparable sites and are not directly ranked against full-length references by identity alone.\n""")
print("Directed comparisons written", len(rows), "pairwise rows")
