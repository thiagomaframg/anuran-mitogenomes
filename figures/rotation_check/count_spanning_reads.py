"""Conta reads (SAM no stdin) com alinhamento contínuo >=20/30 bp de cada lado dos pontos p|p+1 dados como argumentos."""
import sys,re
pts=[int(x) for x in sys.argv[1:]]
res={p:{20:[0,0,set()],30:[0,0,set()]} for p in pts}
clip={p:0 for p in pts}
for line in sys.stdin:
    f=line.rstrip('\n').split('\t'); flag=int(f[1]); pos=int(f[3]); mq=int(f[4]); cig=f[5]
    ref=pos; 
    for n,op in re.findall(r'(\d+)([MIDNSHP=X])',cig):
        n=int(n)
        if op in 'M=X':
            for p in pts:
                for k in (20,30):
                    if ref<=p-k+1 and ref+n-1>=p+k:
                        res[p][k][0]+=1; res[p][k][2].add(f[0])
            ref+=n
        elif op in 'DN': ref+=n
        elif op=='S':
            for p in pts:
                if abs(ref-(p+1))<=3: clip[p]+=1
for p in pts:
    print(f'{p}|{p+1}', ' '.join(f'anchor{k}: {v[0]} reads ({len(v[2])} fragmentos)' for k,v in res[p].items()), f'soft-clips junto ao ponto: {clip[p]}')
