"""Independent exact-rational tree and printed-enclosure audit.

This does not re-derive the interval quadratures. It checks their recorded
Taylor assembly, every proof-tree transition, exact domain containment and
complete coverage. Run --partial while production is still in progress.
"""
from __future__ import annotations
import argparse, collections, hashlib, json, math
from fractions import Fraction as F
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]

def rational(x):
    if not math.isfinite(float(x)):
        raise ValueError('Nonfinite certificate number')
    return F(float(x))

def interval(v):
    a,b=map(rational,v)
    if a>b:raise ValueError('Reversed interval')
    return a,b

def plus(a,b):return (a[0]+b[0],a[1]+b[1])
def times(a,b):
    p=[x*y for x in a for y in b]
    return min(p),max(p)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--tag',default='gap');ap.add_argument('--partial',action='store_true');ap.add_argument('--target-qlo',required=True);ap.add_argument('--target-qhi',required=True);args=ap.parse_args()
    root_file=ROOT/f'evidence/{args.tag}_root.json';tree=ROOT/f'evidence/{args.tag}_tree.jsonl'
    root=json.loads(root_file.read_text())['root']
    # The scientific target is rational, not whatever decimal a driver prints.
    target_lo=F(args.target_qlo); target_hi=F(args.target_qhi)
    if not F(11,50)<=target_lo<target_hi<=F(6,25):raise ValueError('Outside newly reviewed source domain')
    if not rational(root[0])<=target_lo<target_hi<=rational(root[1]):raise ValueError('State interval not enclosed')
    if list(map(rational,root[2:]))!=[F(0),F(1),F(0),F(1)]:raise ValueError('Wrong angle/fraction root')
    pending={'r':(root,512)};leaves=[];counts=collections.Counter();min_margin=None;minimum_reassembled=None
    lines=tree.read_text().splitlines()
    for n,line in enumerate(lines,1):
        rec=json.loads(line);ident=rec['id'];status=rec['status'];counts[status]+=1
        if ident not in pending:raise ValueError(f'Duplicate or unparented node {ident}')
        box,N=pending.pop(ident)
        if list(map(rational,box))!=list(map(rational,rec['box'])) or N!=rec['N']:raise ValueError(f'Changed node {ident}')
        if not all(rational(box[i])<rational(box[i+1]) for i in (0,2,4)):raise ValueError('Empty box')
        if status=='SPLIT':
            axis=rec['axis']
            if axis not in (0,1,2):raise ValueError('Bad split axis')
            j=2*axis;mid=(box[j]+box[j+1])/2
            if not box[j]<mid<box[j+1]:raise ValueError('Degenerate split')
            left=box.copy();right=box.copy();left[j+1]=mid;right[j]=mid
            pending[ident+'0']=(left,N);pending[ident+'1']=(right,N)
        elif status=='REFINE':
            if rec['next_N']!=2*N:raise ValueError('Invalid resolution change')
            pending[ident]=(box,rec['next_N'])
        elif status=='PASS':
            z=rational(rec['z'])
            if not 0<z<1 or z.denominator>2**20:raise ValueError('Bad exact witness')
            if N<16 or N&(N-1):raise ValueError('Non-dyadic quadrature')
            inp=rec['input'].split()
            if inp[0]!=ident or int(inp[5])!=N or int(inp[6])!=1:raise ValueError('Probe binding')
            if list(map(rational,inp[1:5]))!=list(map(rational,box[:4])):raise ValueError('Probe rectangle mismatch')
            if list(map(rational,inp[7:]))!=[rational(box[4]),rational(box[5]),z]:raise ValueError('Probe witness mismatch')
            out=rec['stdout'].split()
            if len(out)!=20 or out[0]!=ident or out[1]!='OK' or int(out[3])!=0:raise ValueError('Probe output schema')
            if out[5]!='4.2.2':raise ValueError('Unrecorded MPFR version')
            # 17-digit output is a round-trip encoding of binary64 endpoints.
            c0,c1,q0,q1,u0,u1=[interval(out[i:i+2]) for i in range(8,20,2)]
            qm=rational((box[0]+box[1])/2);um=rational((box[2]+box[3])/2)
            dq=(rational(box[0])-qm,rational(box[1])-qm)
            du=(rational(box[2])-um,rational(box[3])-um)
            b0=plus(plus(c0,times(q0,dq)),times(u0,du))
            b1=plus(plus(c1,times(q1,dq)),times(u1,du))
            exactlow=min(b0[0],b1[0]);exacthigh=max(b0[1],b1[1])
            reported=interval(out[6:8])
            if rational(out[2])!=reported[0] or rational(rec['lower_bound'])!=reported[0]:raise ValueError('Lower bound binding')
            if reported[0]<0 or reported[0]>exactlow or reported[1]<exacthigh:raise ValueError(f'Unsafe Taylor assembly {ident}')
            min_margin=reported[0] if min_margin is None else min(min_margin,reported[0])
            minimum_reassembled=exactlow if minimum_reassembled is None else min(minimum_reassembled,exactlow)
            leaves.append(rec)
        else:raise ValueError(f'Unaccepted producer status {status}')
    def volume(b):return (rational(b[1])-rational(b[0]))*(rational(b[3])-rational(b[2]))*(rational(b[5])-rational(b[4]))
    v=sum((volume(x['box']) for x in leaves),F(0));remaining=sum((volume(b) for b,N in pending.values()),F(0))
    if v+remaining!=volume(root):raise ValueError('Exact root volume not conserved')
    if not args.partial and pending:raise ValueError(f'{len(pending)} unresolved nodes remain')
    result={'status':'PARTIAL_AUDIT_ONLY' if pending else 'COMPLETE_TREE_AND_RATIONAL_TAYLOR_AUDIT_PASS',
        'target_q':[str(target_lo),str(target_hi)],'target_p':[str((1+target_lo)/2),str((1+target_hi)/2)],
        'records':len(lines),'counts':dict(counts),'accepted_leaves':len(leaves),'unresolved_nodes':len(pending),
        'minimum_reported_lower_bound_exact':str(min_margin),'minimum_reported_lower_bound_float':float(min_margin or 0),
        'minimum_exact_reassembled_lower_bound':str(minimum_reassembled),
        'accepted_volume_exact':str(v),'root_volume_exact':str(volume(root)),
        'quadrature_counts':dict(collections.Counter(x['N'] for x in leaves)),
        'hashes':{'root':sha(root_file),'tree':sha(tree),'auditor':sha(Path(__file__)),
                  'probe_source':sha(ROOT/'code/hall_probe.cpp'),'probe_binary':sha(ROOT/'code/hall_probe')},
        'scope':'Exact tree coverage and rational assembly of printed interval data; not an independent derivation of the analytic quadrature bounds.'}
    suffix='partial_audit' if pending else 'independent_audit'
    (ROOT/f'evidence/{args.tag}_{suffix}.json').write_text(json.dumps(result,indent=2))
    if not pending:(ROOT/f'evidence/{args.tag}_leaves.json').write_text(json.dumps(leaves,indent=2))
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
