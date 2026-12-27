#!/usr/bin/env python3
"""Check file integrity, the protocol partition and the two stored integration trees.

This command does not compute new interval integrals. See REPRODUCE.md for that.
"""
import argparse
from collections import Counter
import csv
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path
import re
import sys
sys.dont_write_bytecode = True

root = Path(__file__).resolve().parent
data = root / 'data'
results = root / 'results'


def require(ok, message):
    if not ok:
        raise ValueError(message)


def integrity():
    files = set()
    for line in (root / 'SHA256SUMS').read_text().splitlines():
        digest, name = line.split('  ', 1)
        require(name not in files and (root / name).resolve().is_relative_to(root),
                'Unexpected manifest entry ' + name)
        files.add(name)
        require(hashlib.sha256((root / name).read_bytes()).hexdigest() == digest,
                'Checksum mismatch for ' + name)
    require({'verify.py', 'data/table1.tex', 'data/intervals.csv',
             'checks/hall.py', 'results/integrals.csv'} <= files, 'Incomplete manifest')
    print(f'File checksums agree for all {len(files)} listed files.')


def supplement():
    records = root / 'results/middle'
    with (records / 'runs.csv').open(encoding='utf-8', newline='') as f:
        runs = list(csv.DictReader(f))
    require(runs and len({r['transcript'] for r in runs}) == len(runs), 'Replay log list')
    for r in runs:
        file = records / r['transcript']
        require(file.parent == records and file.name == r['check']+'.txt', 'Replay path')
        require(r['exit_code']=='0' and hashlib.sha256(file.read_bytes()).hexdigest()==r['sha256'],
                'Replay receipt ' + file.name)
    require(set(p.name for p in records.glob('*.txt')) == {r['transcript'] for r in runs},
            'Unexpected run transcript')
    print(f'{len(runs)} successful check records match the run index. See VERIFICATION.md for scope.')
    directory = root / 'certificates'
    with (directory / 'files.tsv').open(encoding='utf-8', newline='') as f:
        inventory = list(csv.DictReader(f,delimiter='\t'))
    require(len(inventory)==11433 and len({r['path'] for r in inventory})==len(inventory),
            'Certificate inventory')
    names={r['archive'] for r in inventory}
    require(len(names)==28 and {p.name for p in directory.glob('*.zip')} == names,
            'Certificate archive list')
    for row in inventory:
        require((row['sha256']==row['source_sha256']) == (row['edition']=='original'),
                'Source digest ' + row['path'])
        if row['path'].endswith(('.npy','.npz','.csv','.jsonl')):
            require(row['edition']=='original','Edited numerical array ' + row['path'])
    witnesses={r['path'][len('r807/datos/'):]:r['sha256'] for r in inventory
               if r['path'].startswith('r807/datos/') and r['path'].endswith('.npz')}
    seen=set()
    for part,size in [('panels-first',1914),('panels-last',1309)]:
        with (records / (part+'.csv')).open(encoding='utf-8',newline='') as f:
            checked=list(csv.DictReader(f))
        require(len(checked)==size,'Panel list size')
        for i,r in enumerate(checked):
            name=r['file']
            require(r['result']=='Verificado' and name not in seen and r['position']==str(i)
                    and witnesses.get(name)==r['sha256'],'Panel ledger '+name)
            seen.add(name)
        transcript=(records/(part+'.txt')).read_text(encoding='utf-8')
        require(re.findall(r'^Verificado (\S+\.npz)$',transcript,re.M)==[r['file'] for r in checked],
                'Reconciled transcript '+part)
    require(set(witnesses)==seen and len(seen)==3223,'Replayed panel files')
    print('Both witness ledgers agree with the source digests for 3,223 distinct files.')
    print(f'{len(names)} archives list {len(inventory):,} files. Run replay.py cover for member checks.')


def table(name):
    with (data / name).open(encoding='utf-8', newline='') as stream:
        return list(csv.DictReader(stream))


def interval(row):
    require(all(row[k] in ('0','1') for k in ('incl_min','incl_max')), 'Endpoint flags')
    return Q(row['p_min']), Q(row['p_max']), row['incl_min']=='1', row['incl_max']=='1'


def verify_intervals(source):
    rows = table('intervals.csv')
    require([int(r['row']) for r in rows] == list(range(1,15)), 'Protocol order')
    domains = [interval(r) for r in rows]
    require(domains[0][0] == Q(1,2) and domains[0][2], 'Left endpoint')
    require(domains[-1][1] == 1 and domains[-1][3], 'Right endpoint')
    for i, (a,b,il,ir) in enumerate(domains):
        require(a<b, 'Empty interval')
        if i:
            prev=domains[i-1]
            require(prev[1] == a and prev[3] != il, 'Gap or overlap at '+str(a))
    probes = {v for a,b,*_ in domains for v in (a, (a+b)/2, b)}
    require(len(probes)==29, 'Number of endpoints and midpoints')
    for p in probes:
        owners = [i for i,(a,b,il,ir) in enumerate(domains)
                  if (a<p or (il and a==p)) and (p<b or (ir and b==p))]
        require(len(owners)==1, 'Ownership at '+str(p))
    print('14 intervals cover [1/2,1] exactly. One row per endpoint and midpoint.')
    disks=table('disks.csv')
    require([interval(d) for d in disks] == domains[:8], 'Disk interval data')
    for path in [data/'table1.tex'] + ([source] if source else []):
        tex = path.read_text(encoding='utf-8')
        require(tex.count(r'\label{tab:cover}')==1, 'Missing or duplicate Table 1 label')
        tab = tex.split(r'\label{tab:cover}',1)[1].split(r'\end{tabular',1)[0]
        written = [(Q(a), Q(b), l == '[', r == ']') for l,a,b,r in
                   re.findall(r'^\$([\[(])([0-9.]+),([0-9.]+)([\])])\$', tab, re.M)]
        require(domains == written, 'Table 1 and CSV intervals differ')
        params = re.findall(r'^\$[\[(][0-9.]+,[0-9.]+[\])]\$\s*&\s*(\d+)\s*&\s*(\d+)\s*&\s*\$([0-9.]+)\$',tab,re.M)
        require([tuple(map(Q, record)) for record in params] ==
                [(Q(d['N1']),Q(d['N2']),Q(d['lambda'])) for d in disks],
                'Table 1 and disk parameters differ')
        print('Table 1 agrees on interval boundaries, centre counts and scales in', path.name)


def profiles():
    for key, width, n in [('0.523_0.5375',4,36), ('0.5375_0.555',3,29), ('0.555_0.580',3,1)]:
        coeff = (data/f'fourier_{key}.txt').read_text().splitlines()
        require(len(coeff)==81 and all(len(list(map(Q,line.split())))==width for line in coeff),
                'Fourier input dimensions for '+key)
        fields = ['left','right','width','weight_numerator']
        prof = [tuple(int(r[field]) for field in fields) for r in table(f'profile_{key}.csv')]
        require(len(prof)==n and all(0<=a<b<=1000 and w>=0 and m>0 for a,b,w,m in prof),
                'Profile rows for '+key)
        if n==36:
            require(prof[-2:]==[(810,900,170,355000),(750,810,75,355000)], 'Additional rows')
        if n==1:
            require(prof==[(948,1000,129,260000)], 'Single row')
    beta=list(map(Q,(data/'band_factors_0.523_0.5375.txt').read_text().split()))
    require(len(beta)==8 and all(x>0 for x in beta), 'Band factors')
    print('Input dimensions checked for 3 Fourier tables, 36 + 29 + 1 profiles and 8 band factors.')


class Directory:
    @staticmethod
    def read(rel):
        return (root/rel).read_bytes()


def trees(path):
    sys.path.insert(0,str(root/'checks'))
    from hall import raiz
    with path.open(encoding='ascii', newline='') as stream:
        rows=list(csv.DictReader(stream))
    seen={(r['tree'],r['id']): r for r in rows}
    require(len(rows)==len(seen)==12549, 'Duplicate or missing transcript entries')
    for name,part,lo,hi,size in [
            ('lower','extension_0619_0620','.619','.620',4530),
            ('gap','upper_bridge_062_06425','.620','.6425',8019)]:
        raiz(Directory(),part,name,Q(lo),Q(hi))
        tree=root/'proofs'/'protocols'/part/'evidence'/(name+'_tree.jsonl')
        resolutions=Counter()
        for line in tree.read_text(encoding='utf-8').splitlines():
            node=json.loads(line)
            if node['status']!='PASS':
                continue
            row=seen.pop((name,node['id']))
            out=node['stdout'].split()
            digest=hashlib.sha256(' '.join(out[:4]+out[5:]).encode('ascii')).hexdigest()
            require(len(out)==20 and out[5]=='4.2.2' and out[1]=='OK','Probe output')
            require(digest==row['sha256_stdout_without_time'], 'Transcript digest')
            require(row['lower_bound']==out[2] and int(row['N'])==node['N']
                    and Q(row['lower_bound'])>0, 'Leaf '+node['id'])
            resolutions[int(row['N'])]+=1
        require(sum(resolutions.values())==size, 'Number of accepted leaves')
        print(f'[{lo},{hi}]  {size:,} leaves. Counts by resolution {sorted(resolutions.items())}')
    require(not seen, 'Unmatched transcript rows')
    print('All 12,549 stored outputs match the transcript after excluding elapsed time.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled.')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--source', type=Path, help='Also compare Table 1 with a single-file TeX source')
    ap.add_argument('--csv', type=Path, default=results/'integrals.csv', help='Full transcript to check')
    args=ap.parse_args()
    integrity()
    supplement()
    verify_intervals(args.source)
    profiles()
    trees(args.csv)
    print('PASS for the listed structural checks. No integrals were recomputed.')
