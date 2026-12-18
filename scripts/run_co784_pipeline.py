#!/usr/bin/env python3
import csv, datetime, pathlib, shlex, subprocess

ROOT = pathlib.Path(__file__).resolve().parents[1]
GO = '/home/thiagomafra/bin/anaconda3/envs/getOrganelle/bin/get_organelle_from_reads.py'
NOVO = '/opt/apps/NOVOPlasty/NOVOPlasty4.3.1.pl'
PY2 = '/home/thiagomafra/bin/anaconda3/envs/mitofinder_py2/bin/python'
MF = '/home/thiagomafra/bin/MitoFinder/mitofinder'
SEED = '/home/thiagomafra/.GetOrganelle/SeedDatabase/animal_mt.fasta'
rows = [r for r in csv.DictReader((ROOT/'metadata/sample_manifest.tsv').open(), delimiter='\t') if r['sequencing_project']=='CO784']

def run(cmd, cwd, log):
    with log.open('a') as f:
        f.write('\nDATE '+datetime.datetime.now().isoformat()+'\nCMD '+shlex.join(cmd)+'\n')
        p=subprocess.run(cmd,cwd=cwd,stdout=f,stderr=subprocess.STDOUT)
        f.write('EXIT '+str(p.returncode)+'\n')
    return p.returncode

def lengths(folder):
    out=[]
    for p in folder.rglob('*.fasta'):
        name=None; n=0
        try:
            for line in p.open(errors='ignore'):
                if line.startswith('>'):
                    if name is not None: out.append((p,name,n))
                    name=line[1:].strip(); n=0
                else: n += len(line.strip())
            if name is not None: out.append((p,name,n))
        except Exception: pass
    return out

def config(row,out):
    base=ROOT/'pilot/CO784'/row['species'].replace(' ','_'); r1=base/'reads'/pathlib.Path(row['R1']).name; r2=base/'reads'/pathlib.Path(row['R2']).name
    text='''Project:\n-----------------------\nProject name = CO784_%s_%s\nType = mito\nGenome Range = 12000-22000\nK-mer = 21\nMax memory =\nExtended log = 1\nSave assembled reads = no\nSeed Input = %s\nExtend seed directly = no\nReference sequence =\nVariance detection =\nChloroplast sequence =\nDataset 1:\n-----------------------\nRead Length = 150\nInsert size = 300\nPlatform = illumina\nSingle/Paired = PE\nCombined reads =\nForward reads = %s\nReverse reads = %s\nStore Hash =\nHeteroplasmy:\n-----------------------\nMAF =\nHP exclude list =\nPCR-free =\nOptional:\n-----------------------\nInsert size auto = yes\nUse Quality Scores = no\nOutput path = %s\n''' % (row['biological_code'],row['species'].replace(' ','_'),SEED,r1,r2,out)
    p=out/'config.txt'; p.write_text(text); return p

def main():
    report=ROOT/'reports/co784_assembly_results.tsv'
    if not report.exists(): report.write_text('code\tspecies\tmethod\tstatus\tlengths\tcomponents\tcircularization\tgenes\twarnings\toutput\n')
    for row in rows:
        code=row['biological_code']; species=row['species']; base=ROOT/'pilot/CO784'/species.replace(' ','_'); reads=base/'reads'; print('===',code,species,flush=True)
        go=base/'getorganelle'/'run32'; go.mkdir(parents=True,exist_ok=True)
        if code!='79' and not (go/'co784_get_org.log.txt').exists():
            rc=run([GO,'-1',str(reads/pathlib.Path(row['R1']).name),'-2',str(reads/pathlib.Path(row['R2']).name),'-F','animal_mt','-o',str(go),'-R','10','-k','21,45,65,85,105','--reduce-reads-for-coverage','500','-t','32','--prefix','co784_'],ROOT,base/'getorganelle'/'pipeline.log')
        else: rc=0
        gl=lengths(go); with_report(report,code,species,'GetOrganelle',rc,gl,go)
        no=base/'novoplasty'/'run1'; no.mkdir(parents=True,exist_ok=True); cfg=config(row,no); rc=run(['perl',NOVO,'-c',str(cfg)],no,no/'pipeline.log'); nl=lengths(no); with_report(report,code,species,'NOVOPlasty',rc,nl,no)
        candidates=[]
        for source,vals in [('getorganelle',gl),('novoplasty',nl)]:
            vals=sorted(vals,key=lambda x:x[2],reverse=True)
            if vals and vals[0][2]>=12000: candidates.append((source,vals[0]))
        if not candidates: with_report(report,code,species,'MitoFinder',99,[],pathlib.Path('NA'))
        for source,(fp,header,n) in candidates:
            mo=base/'mitofinder'/source; mo.mkdir(parents=True,exist_ok=True)
            rc=run([PY2,MF,'-a',str(fp),'-1',str(reads/pathlib.Path(row['R1']).name),'-2',str(reads/pathlib.Path(row['R2']).name),'-j',f'CO784_{code}_{source}','-p','32','--out-gb'],mo,mo/'pipeline.log'); with_report(report,code,species,'MitoFinder('+source+')',rc,lengths(mo),mo)
        print('finished',code,'GO', [x[2] for x in gl],'NOVO',[x[2] for x in nl],flush=True)

def with_report(path,code,species,method,rc,vals,out):
    status='not_applicable' if rc==99 else ('completed' if rc==0 else 'failed'); lens=','.join(str(x[2]) for x in vals); circ='unsupported/inspect graph'; warn='see log'; path.open('a').write(f'{code}\t{species}\t{method}\t{status}\t{lens}\t{len(vals)}\t{circ}\tsee annotation\t{warn}\t{out}\n')

if __name__=='__main__': main()
