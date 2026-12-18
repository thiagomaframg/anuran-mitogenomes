from pathlib import Path
src=Path('sample283_autologous_mt_recruitment/00_baits/PRIMARY_UNIQUE_MT_BAITS.fasta')
out=Path('sample283_autologous_mt_recruitment/00_baits/C013_unique_seed.fasta')
lines=src.read_text().splitlines(); name=None; seq=[]
for line in lines:
    if line.startswith('>'):
        if name=='C013_unique_no_long_repeat': break
        name=line[1:].split()[0]; seq=[]
    elif name: seq.append(line.strip())
out.write_text('>C013_unique_no_long_repeat\n'+''.join(seq)+'\n')
