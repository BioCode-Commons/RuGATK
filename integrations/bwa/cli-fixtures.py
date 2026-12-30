#!/usr/bin/env python3
"""Prepare valid, small BWA CLI fixtures in a new directory; no external data."""
import argparse
from pathlib import Path
import random
import subprocess

p=argparse.ArgumentParser(description=__doc__)
p.add_argument('output')
a=p.parse_args()
out=Path(a.output).resolve();out.mkdir(exist_ok=False)
rng=random.Random(4700104)
seqs={name:''.join(rng.choice('ACGT') for _ in range(6000)) for name in ('alpha','beta')}
fasta=out/'reference.fa'
with fasta.open('w') as h:
    for name,sequence in seqs.items():
        h.write('>'+name+'\n')
        for pos in range(0,len(sequence),80):h.write(sequence[pos:pos+80]+'\n')
subprocess.run(['samtools','faidx',str(fasta)],check=True)
with (out/'reference.dict').open('w') as h:subprocess.run(['samtools','dict',str(fasta)],stdout=h,check=True)
header='@HD\tVN:1.6\tSO:queryname\n'+''.join(f'@SQ\tSN:{name}\tLN:{len(seq)}\n' for name,seq in seqs.items())+'@RG\tID:bwa-clean\tSM:bwa-clean\tPL:ILLUMINA\tLB:tiny\n'
complement=str.maketrans('ACGT','TGCA')
with (out/'single.sam').open('w') as one, (out/'paired.sam').open('w') as pairs:
    one.write(header);pairs.write(header)
    for i in range(16):
        name=('alpha','beta')[i%2];start=100+i*151
        first=seqs[name][start:start+100]
        second=seqs[name][start+220:start+320].translate(complement)[::-1]
        if i%4==1:first=first[:30]+('A' if first[30]!='A' else 'C')+first[31:]
        if i%4==2:first=first[:40]+first[42:]
        if i%4==3:first=first[:40]+'AC'+first[40:]
        for qname,flag,seq,h in [(f'read{i:03}',4,first,one),(f'pair{i:03}',77,first,pairs),(f'pair{i:03}',141,second,pairs)]:
            h.write(f'{qname}\t{flag}\t*\t0\t0\t*\t*\t0\t0\t{seq}\t'+('I'*len(seq))+'\tRG:Z:bwa-clean\n')
    one.write('unmapped\t4\t*\t0\t0\t*\t*\t0\t0\t'+('N'*100)+'\t'+('I'*100)+'\tRG:Z:bwa-clean\n')
for name in ('single','paired'):
    subprocess.run(['samtools','view','--no-PG','-b','-o',str(out/(name+'.bam')),str(out/(name+'.sam'))],check=True)
print(out)
