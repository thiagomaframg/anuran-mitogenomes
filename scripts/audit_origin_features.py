#!/usr/bin/env python3
"""Audit origin features without rotating or editing project records.

The previous project convention placed tRNA-Phe at position 2.  This audit
deliberately does not implement that rule: it reports the actual feature
locations and recommends a rotation only for a circular record when the cut
does not split another feature.  Partial/unresolved records are never rotated.
"""
from pathlib import Path
import csv, hashlib
import re
from Bio import SeqIO

ROOT = Path(__file__).resolve().parents[1]
SAMPLES = {
    79: ("Sphaenorhynchus palustris", "final_curated/submission/Sphaenorhynchus_palustris_sample79_mitogenome_final.gb", "CIRCULAR_SUPPORTED"),
    164: ("Chiasmocleis schubarti", "artemis_ready/sample164/Chiasmocleis_schubarti_sample164_for_Artemis.gb", "TOPOLOGY_UNRESOLVED"),
    211: ("Trachycephalus mesophaeus", "artemis_ready/sample211/Trachycephalus_mesophaeus_sample211_core_for_Artemis.gb", "TOPOLOGY_UNRESOLVED"),
    230: ("Nyctimantis brunoi", "artemis_ready/sample230/Nyctimantis_brunoi_sample230_core_for_Artemis.gb", "TOPOLOGY_UNRESOLVED"),
    269: ("Chiasmocleis gnoma", "final_curated/submission/Chiasmocleis_gnoma_sample269_mitogenome_final.gb", "TOPOLOGY_UNRESOLVED"),
    283: ("Phyllodytes maculosus", "pilot/Phyllodytes maculosus/novoplasty_unfiltered_optimization/seed_B/k33Contigs_1_CO784_283_unfiltered_Seed_B_k33.fasta", "FRAGMENTED_TOPOLOGY_UNRESOLVED"),
    284: ("Phyllodytes melanomystax", "artemis_ready/sample284/Phyllodytes_melanomystax_sample284_for_Artemis.gb", "TOPOLOGY_UNRESOLVED"),
    322: ("Thoropa miliaris", "final_curated/submission/Thoropa_miliaris_sample322_mitogenome_final.gb", "TOPOLOGY_UNRESOLVED"),
    341: ("Dasypops schirchi", "final_curated/submission/Dasypops_schirchi_sample341_mitogenome_final.gb", "CIRCULAR_SUPPORTED"),
    342: ("Stereocyclops incrassatus", "final_curated/submission/Stereocyclops_incrassatus_sample342_mitogenome_final.gb", "CIRCULAR_SUPPORTED"),
    348: ("Chiasmocleis veracruz", "artemis_ready/sample348/Chiasmocleis_veracruz_sample348_core_for_Artemis.gb", "TOPOLOGY_UNRESOLVED"),
    355: ("Stereocyclops histrio", "final_curated/submission/Stereocyclops_histrio_sample355_mitogenome_final.gb", "CIRCULAR_SUPPORTED"),
}

def sha(seq):
    return hashlib.sha256("".join(str(seq).split()).upper().encode()).hexdigest()

def fname(f):
    vals = f.qualifiers.get("gene", []) + f.qualifiers.get("product", []) + f.qualifiers.get("label", [])
    return vals[0] if vals else ""

def is_trnf(f):
    return "phe" in fname(f).lower() or fname(f).lower() in {"trnf", "trn-f"}

def trnf_features(fs):
    """Prefer biological tRNA records over duplicate gene wrapper records."""
    hits=[f for f in fs if is_trnf(f)]
    typed=[f for f in hits if f.type.lower()=="trna"]
    return typed or hits[:1]

def loc_text(f):
    return genbank_loc(f.location)

def genbank_loc(loc):
    ps=list(loc.parts)
    vals=[]
    for p in ps:
        a,b=int(p.start)+1,int(p.end)
        vals.append(f"{a}..{b}")
    core=vals[0] if len(vals)==1 else f"join({','.join(vals)})"
    strand=loc.strand
    return f"complement({core})" if strand==-1 else core

def raw_genbank_features(path):
    """Read raw FEATURES location/qualifier order for circular joins.

    Biopython normalizes CompoundLocation parts by coordinate; for a circular
    negative-strand join the raw GenBank order is authoritative for biological
    traversal, so retain it separately in the audit.
    """
    out=[]; in_features=False; current=None
    for line in Path(path).read_text(errors='replace').splitlines():
        if line.startswith('FEATURES'):
            in_features=True; continue
        if in_features and line.startswith('ORIGIN'):
            break
        if not in_features: continue
        m=re.match(r'^     (\S+)\s+(.+?)\s*$', line)
        if m:
            current={'type':m.group(1),'location':m.group(2),'qualifiers':{}}
            out.append(current); continue
        q=re.match(r'^                     /([^=]+)="?([^\"]*)"?$', line)
        if q and current is not None:
            current['qualifiers'].setdefault(q.group(1),[]).append(q.group(2))
    return out

def parts(f):
    return list(f.location.parts)

def contains_base1(f):
    return any(int(p.start) == 0 for p in parts(f))

def crosses_origin(f, n):
    ps = parts(f)
    return len(ps) > 1 and any(int(p.start) == 0 for p in ps) and any(int(p.end) == n for p in ps)

def read_fasta(path):
    rec = SeqIO.read(path, "fasta")
    return rec, None

def main():
    feature_out = ROOT / "reports/co784_origin_feature_audit.tsv"
    summary_out = ROOT / "reports/co784_origin_final_audit.tsv"
    feature_out.parent.mkdir(exist_ok=True)
    fh = feature_out.open("w", newline="")
    fw = csv.writer(fh, delimiter="\t")
    fw.writerow(["sample","species","source","bp","feature_index","type","name","strand","location","part_count","contains_base1","crosses_origin","extracted_length","feature_sequence_sha256"])
    rows=[]
    for sid,(species,rel,status) in SAMPLES.items():
        path=ROOT/rel
        if path.suffix.lower() in {".fa",".fasta",".fna"}:
            rec,_=read_fasta(path); seq=rec.seq; rows.append([sid,species,str(path),len(seq),"FASTA_ONLY",status,"NO_FEATURE_FILE","NOT_APPLICABLE","NO_ROTATION_APPLIED","NOT_APPLICABLE","NOT_APPLICABLE","NOT_APPLICABLE","NOT_APPLICABLE","NOT_APPLICABLE","NOT_APPLICABLE","NOT_APPLICABLE","NO_FEATURES_TO_ROTATE"])
            continue
        rec=SeqIO.read(path,"genbank"); seq=rec.seq; fs=[f for f in rec.features if f.type!="source"]
        raw=[x for x in raw_genbank_features(path) if x['type']!='source']
        tr=trnf_features(fs)
        rawtr=[x for x in raw if x['type'].lower()=='trna' and 'phe' in ' '.join(x['qualifiers'].get('gene',[])+x['qualifiers'].get('product',[])).lower()]
        if not rawtr:
            rawtr=[x for x in raw if 'phe' in ' '.join(x['qualifiers'].get('gene',[])+x['qualifiers'].get('product',[])).lower()]
        trloc="; ".join(x['location'] for x in rawtr) or "; ".join(loc_text(f) for f in tr) or "NOT_DETECTED"
        trstrand="; ".join(str(f.location.strand) for f in tr) or "NOT_DETECTED"
        trstart=min(int(p.start)+1 for f in tr for p in parts(f)) if tr else None
        trbase="YES" if any(contains_base1(f) for f in tr) else "NO"
        trcross="YES" if any(crosses_origin(f,len(seq)) for f in tr) else "NO"
        base=[]; cross=[]
        for i,f in enumerate(fs):
            nm=fname(f); st=str(f.location.strand); ps=parts(f)
            b="YES" if contains_base1(f) else "NO"; c="YES" if crosses_origin(f,len(seq)) else "NO"
            if b=="YES": base.append(f"{f.type}:{nm or '-'}")
            if c=="YES": cross.append(f"{f.type}:{nm or '-'}")
            try: extracted=f.extract(seq); elen=len(extracted); h=sha(extracted)
            except Exception: elen="ERROR"; h="ERROR"
            rawloc=raw[i]['location'] if i<len(raw) else loc_text(f)
            fw.writerow([sid,species,str(path),len(seq),i,f.type,nm,st,rawloc,len(ps),b,c,elen,h])
        if status=="CIRCULAR_SUPPORTED" and trstart==1:
            decision="PRESERVE_CURRENT_ORIGIN"
            reason="circular record; tRNA-Phe already begins at base 1"
        elif status=="CIRCULAR_SUPPORTED" and not base and trstart==2:
            decision="ROTATION_ONE_BASE_SUPPORTED"
            reason="circular record; one-base rotation would put tRNA-Phe at base 1 without splitting a feature"
        elif status=="CIRCULAR_SUPPORTED":
            decision="PRESERVE_CURRENT_ORIGIN_EXCEPTION"
            reason="circular record; an origin near tRNA-Phe intersects/overlaps another feature; preserve complete circular feature"
        else:
            decision="NO_ROTATION"
            reason="partial or topology-unresolved representation; circular permutation is not justified"
        rows.append([sid,species,str(path),len(seq),sha(seq),status,trloc,trstrand,";".join(base) or "NONE",";".join(cross) or "NONE",trbase,trcross,decision,reason,len(fs),"YES"])
    fh.close()
    with summary_out.open("w", newline="") as fh:
        w=csv.writer(fh,delimiter="\t")
        w.writerow(["sample","species","selected_record","bp","sequence_sha256","circularization_status","trnF_location","trnF_strand","features_containing_base1","features_crossing_origin","trnF_contains_base1","trnF_crosses_origin","origin_action","reason","non_source_feature_count","audit_complete"])
        w.writerows(rows)
    print(feature_out)
    print(summary_out)

if __name__ == "__main__": main()
