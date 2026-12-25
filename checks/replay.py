#!/usr/bin/env python3
"""Replay every archived PASS input with the original probe in an isolated build.
Compare every value except run time. Emit a per-leaf transcript if requested."""
import argparse, concurrent.futures, hashlib, json, math, subprocess, tempfile
from pathlib import Path
from collections import Counter

root=Path(__file__).resolve().parents[1]
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def batch(task):
    exe,tag,rows=task
    pr=subprocess.run([exe],text=True,input=''.join(v['input'].strip()+'\n' for v in rows),
                      capture_output=True,check=True)
    records=[]
    for v,line in zip(rows,pr.stdout.splitlines(),strict=True):
        a,b=line.split(),v['stdout'].split()
        if len(a)!=20 or a[:2]!=[v['id'],'OK'] or a[3]!='0' or a[5]!='4.2.2':
            raise ValueError((tag,v['id'],line))
        if a[:4]+a[5:]!=b[:4]+b[5:]:
            raise ValueError(('mismatch',tag,v['id'],line,v['stdout']))
        if not (math.isfinite(float(a[2])) and float(a[2])>0):
            raise ValueError((tag,line))
        records.append((tag,v['id'],v['N'],a[2],hashlib.sha256(' '.join(a[:4]+a[5:]).encode()).hexdigest()))
    return records

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('-j',type=int,default=3)
    parser.add_argument('--csv',type=Path)
    parser.add_argument('--sample',action='store_true',help='Only 2 smallest margins per N')
    args=parser.parse_args()
    with tempfile.TemporaryDirectory() as td, concurrent.futures.ThreadPoolExecutor(args.j) as pool:
        tasks=[]
        for tag,name,size in [('lower','extension_0619_0620',4530),('gap','upper_bridge_062_06425',8019)]:
            p=root/'proofs/protocols'/name
            exe=Path(td)/tag
            subprocess.run(['g++','-O2','-std=c++17','-ffp-contract=off','code/hall_probe.cpp','-l:libmpfr.so.6','-o',exe],cwd=p,check=True)
            tree=p/'evidence'/(tag+'_tree.jsonl')
            if sha(tree)!=json.loads((p/'evidence'/(tag+'_independent_audit.json')).read_text())['hashes']['tree']:
                raise ValueError(tag+' tree hash')
            records=[r for l in tree.read_text().splitlines() if (r:=json.loads(l))['status']=='PASS']
            if len(records)!=size or len(set(v['id'] for v in records))!=size:
                raise ValueError(tag+' leaf count')
            print(tag,'exe',sha(exe),'tree',sha(tree),'PASS',size,flush=True)
            if args.sample:
                records=[r for n in sorted(set(v['N'] for v in records)) for r in sorted((v for v in records if v['N']==n),key=lambda v:v['lower_bound'])[:2]]
            for i in range(0,len(records),5):tasks.append((exe,tag,records[i:i+5]))
        tasks.sort(key=lambda t:-sum(v['seconds'] for v in t[2]))
        futures=[pool.submit(batch,t) for t in tasks]
        results=[]
        for f in concurrent.futures.as_completed(futures):
            results.extend(f.result())
            if (len(results)%500)<len(f.result()):print(len(results),'checked',flush=True)
        results.sort()
        table='tree,id,N,lower_bound,sha256_stdout_without_time\n'+''.join(','.join(map(str,row))+'\n' for row in results)
        for tag in ('lower','gap'):
            rows=[r for r in results if r[0]==tag]
            print(tag,len(rows),sorted(Counter(r[2] for r in rows).items()),'minimum',min(rows,key=lambda a:float(a[3])))
        print('SAMPLE' if args.sample else 'FULL',len(results),'matches excluding time, MPFR 4.2.2, CSV SHA-256',hashlib.sha256(table.encode()).hexdigest())
        if args.csv:args.csv.write_bytes(table.encode())
if __name__=='__main__':main()
