from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.Seq import Seq
from Bio.Data.CodonTable import TranslationError
from pathlib import Path

base = Path(__file__).resolve().parent
target = SeqIO.read(str(base / 'C021_exact_copy.fasta'), 'fasta')
ref = SeqIO.read(str(base.parents[1] / 'references/co784_mitofinder/OR398489.1.gb'), 'genbank')
seq = str(target.seq).upper()
aligner = PairwiseAligner()
aligner.mode = 'local'
aligner.substitution_matrix = substitution_matrices.load('BLOSUM62')
aligner.open_gap_score = -10
aligner.extend_gap_score = -0.5
frames = []
for strand, dna in [('+', seq), ('-', str(Seq(seq).reverse_complement()))]:
    for frame in range(3):
        aa = str(Seq(dna[frame:]).translate(table=2, to_stop=False))
        frames.append((strand, frame, aa))
for f in ref.features:
    if f.type != 'CDS' or 'gene' not in f.qualifiers:
        continue
    gene = f.qualifiers['gene'][0]
    prot = f.qualifiers.get('translation')
    if prot:
        prot = prot[0].rstrip('*')
    else:
        dna = f.extract(ref.seq)
        prot = str(dna.translate(table=2, to_stop=True))
    hits=[]
    for strand, frame, aa in frames:
        al = aligner.align(prot, aa)[0]
        a0,a1 = al.aligned[1][0][0], al.aligned[1][-1][1]
        if strand == '+':
            s = frame + a0*3 + 1
            e = frame + a1*3
        else:
            s = len(seq) - (frame + a1*3) + 1
            e = len(seq) - (frame + a0*3)
        hits.append((al.score, strand, frame, s, e, a1-a0, al))
    score,strand,frame,s,e,aln_aa,al=sorted(hits,reverse=True,key=lambda x:x[0])[0]
    print(f'{gene}\tref_aa={len(prot)}\tstrand={strand}\tframe={frame}\tcoords={s}-{e}\taligned_aa={aln_aa}\tscore={score:.1f}')
