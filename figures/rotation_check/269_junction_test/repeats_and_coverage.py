#!/usr/bin/env python3
"""Repetições, cobertura e soft-clips no registro atual da 269, tratado como círculo (só leitura).
Usa mitocurator_runs/manual_full/269/mapped.bam (MQ>=20, sem -F 2308). Rodar na raiz do mitogenome_pipeline."""
import re, subprocess, collections, statistics
SAM='/opt/apps/GeneMark-ETP/tools/samtools'; BAM='mitocurator_runs/manual_full/269/mapped.bam'
s=''.join(l.strip() for l in open('mitocurator_runs/manual_full/269/genome.fa') if not l.startswith('>')).upper(); n=len(s)
rc=lambda x:x[::-1].translate(str.maketrans('ACGTRY','TGCAYR'))
def maximal(k=30):
    idx=collections.defaultdict(list); c=s+s[:k-1]
    for i in range(n): idx[c[i:i+k]].append(i)
    out=[]
    for strand,q in (('direta',c),('invertida',rc(s)+rc(s)[:k-1])):
        diags=collections.defaultdict(list)
        for j in range(n):
            for i in idx.get(q[j:j+k],[]):
                if strand=='direta' and i>=j: continue
                diags[i-j].append(i)
        for d,pos in diags.items():
            pos.sort(); a=b=pos[0]
            for p in pos[1:]+[None]:
                if p is not None and p==b+1: b=p; continue
                j=a-d
                other=j+1 if strand=='direta' else (n-(j+b-a+k))%n+1
                out.append((b-a+k,strand,a+1,other))
                if p is not None: a=b=p
    return sorted(set(out),reverse=True)
r=maximal()
if len(r)==0: print('sem repetições exatas >=30 bp')
else:
    print(f'repetições exatas >=30 bp: {len(r)}; maiores (comprimento, orientação, pos1, pos2):')
    for x in r[:12]: print('  ',x)
# repetições em tandem: trechos com s[i]==s[i+periodo] por >=2 períodos e >=40 bp
found=[]
for per in range(1,801):
    run=0
    for i in range(n+per):
        if s[i%n]==s[(i+per)%n]: run+=1
        else:
            if run>=per and run+per>=40: found.append((run+per,per,(i-run)%n+1))
            run=0
found.sort(reverse=True)
print('tandem (comprimento total, período, início), não redundantes:')
shown=[]
for L,per,a in found:
    if any(abs(a-b)<max(L,M)*0.8 for M,_,b in shown): continue
    shown.append((L,per,a))
    if len(shown)<=8: print('  ',(L,per,a))
d=[int(l.split()[2]) for l in subprocess.run([SAM,'depth','-aa',BAM],capture_output=True,text=True).stdout.split('\n') if l]
assert len(d)==n
med=statistics.median(d); print(f'profundidade: mediana {med}, mínimo {min(d)} (posição {d.index(min(d))+1}), máximo {max(d)}; bordas excluídas (150 bp): mínimo {min(d[150:-150])}')
for a in range(15176,16690,200):
    w=d[a-1:min(a+199,16689)]; print(f'   não anotado {a}..{a+len(w)-1}: média {statistics.mean(w):.0f}, mínimo {min(w)}')
clips=collections.Counter(); total=collections.Counter()
for l in subprocess.run([SAM,'view',BAM],capture_output=True,text=True).stdout.splitlines():
    f=l.split('\t'); pos=int(f[3]); ops=re.findall(r'(\d+)([MIDNSHP=X])',f[5])
    end=pos+sum(int(x) for x,o in ops if o in 'MDN=X')-1
    if ops[0][1]=='S' and int(ops[0][0])>=15: clips[pos]+=1
    if ops[-1][1]=='S' and int(ops[-1][0])>=15: clips[end]+=1
print('posições com mais soft-clips >=15 nt (excluídas 5 bp das bordas):')
for p,c in [x for x in clips.most_common(20) if 5<x[0]<n-5][:6]: print(f'   {p}: {c} clips (profundidade {d[p-1]})')
