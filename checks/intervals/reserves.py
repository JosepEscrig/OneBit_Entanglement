"""Small rational cross-checks of selected allowances. See ARITHMETIC.md."""
from fractions import Fraction as Q
import hashlib
from pathlib import Path
import json
import csv
import numpy as np

if not __debug__:
    raise RuntimeError('Assertions must be enabled.')
root=Path('aud816')
# Link the integer range calculation to the exact kernel that it describes.
assert hashlib.sha256((root/'m/exacto.cpp').read_bytes()).hexdigest()=='bfabf6a4269549728d9347d911617f6b8094e38f6a1a5e896c44bf612ae60639'
U=10**10
MM=2**20
D=1500*224
N=29
H=12*MM**2
n=89999
b=100*U
e=5000
assert D==336000
# With two complementary histogram weights, their sum is MM, even at an endpoint.
h=n*MM*b
tbl=12*h
raw=MM*tbl
av=n*b
err=n*e+2
dot=(N-1)*(av*b + av*e + err*(b+e))
reserve=(av+err)*(24*(U//1000))
wide=max(h,tbl,raw+H,(av+err)*792+D*10**6,dot+reserve+2*D*U,65*U**2)
# Index bounds include the last row of the five 29-column point blocks.
assert 5*N*n < 2**31 and 4*482*N < 2**31
narrow=max(480*MM,2*b,H,65*U,2*D*U,D*10**6)
assert wide<2**127 and narrow<2**63
print('Bounds for the stated kernel inputs. Maximum bit lengths for signed 64/128-bit calculations',
      narrow.bit_length(),wide.bit_length())
# Only verify the arithmetic consequences of the analytic hypotheses.
tau=Q('.957')*Q('.01898')
rho=Q('.007')/(2*Q('.025'))
assert 4*Q('.012')*(1+Q('.012')) < 148*tau*tau
gauss=8*10**10*rho**24/(1-rho)
assert rho==Q('.14') and gauss<Q('4e-9')
print('Gauss remainder conditional on the disk estimate, exact value',gauss)
deduct=U*Q('.25')*Q('.00028')
assert deduct==700000
ext=json.loads((root/'ext/resultado.json').read_text())
assert len(ext)==41
assert min(min(a['saldos']) for a in ext)==501591
print('Integrated-side allowance, smallest post-deduction exterior surplus',deduct,501591)
parts={380:[],390:[]}
margins=[[],[]]
for file in sorted((root/'campos').glob('i*.npz')):
    with np.load(file,allow_pickle=False) as rec:
        a,b,l,h,nt,nf=map(int,rec['pars'])
        assert a<b and h==l+10 and (nt,nf) in ((4,4),(6,5))
        parts[l].append((a,b))
        # Compare squared end values directly, without calling sqrt.
        low=l*l*(10**8-b*b)
        high=h*h*(10**8-a*a)
        assert Q(low,10**16)>Q('.01898')**2 and high<Q('1.065')**2*low
        for k in (0,1):
            t=rec['test'][k]
            assert len(t)==5 and all(int(v)==v for v in t)
            total,active,x,y,z=map(int,t)
            assert 0<active<=total<=n and x>0 and y>0 and z==0
            margins[k].append((x,y))
for j,items in parts.items():
    pairs=sorted(items)
    assert len(pairs)==(33 if j==380 else 32)
    assert pairs[0][0]==0 and pairs[-1][1]==8661
    assert all(x[1]==y[0] for x,y in zip(pairs,pairs[1:]))
mins=[[min(x) for x in zip(*side)] for side in margins]
assert mins==[[19840,21219],[6342,64289]]
print('Interior surplus minima by side and test, in units of 1e-10', mins)
pole=json.loads((root/'polo/saldos.json').read_text())
assert len(pole)==3
pmin=[min(min(x[j][2:4]) for x in pole) for j in (0,1)]
assert pmin==[28853,23862]
print('Polar minima by side, in units of 1e-10',pmin)
with Path('r807/paneles793.csv').open() as f:
    rows=[row for row in csv.DictReader(f) if row['G']]
assert len(rows)==2290
decimal=[]
binary=[]
for row in rows:
    a,b=row['m'],row['g']
    exact=Q(a)-Q(b)
    converted=Q(float(a))-Q(float(b))
    assert min(exact,converted)>Q('.00004464')
    decimal.append(exact)
    binary.append(converted)
print('Minimum recorded mass overlap in decimal and after binary64 conversion',
      min(decimal),min(binary))
print('Selected range, reserve and conversion checks passed.')
