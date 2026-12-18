import csv
from Bio import SeqIO
cur = {r["sample"]: r["current_file"] for r in csv.DictReader(open("curated_versions/CURRENT_VERSIONS.tsv"), delimiter="\t")}
want = ["trnM","trnA","trnC","trnS2","trnK","trnG","trnS1"]
for n in ["269","164","348","341"]:
    rec = SeqIO.read(cur[n], "genbank")
    fs = sorted((f for f in rec.features if f.type in ("CDS","tRNA","rRNA")), key=lambda f:(int(f.location.start),int(f.location.end)))
    print("=====", n)
    for k,f in enumerate(fs):
        if f.type=="tRNA" and f.qualifiers["gene"][0] in want:
            out=[]
            for x in fs[max(0,k-1):k+2]:
                a,b=int(x.location.start)+1,int(x.location.end)
                s="+" if x.location.strand==1 else "-"
                extra=""
                if x.type=="CDS":
                    q=str(x.extract(rec.seq)); m=len(q)%3
                    extra=f" [ini={q[:3]} stop={q[-m:] if m else q[-3:]}]"
                out.append(f"{x.qualifiers['gene'][0]} {a}..{b}{s}{extra}")
            print("  "+" | ".join(out))
