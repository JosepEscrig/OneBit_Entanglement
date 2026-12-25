"""Cross-check the selector, the lower geometric unions and the radial input."""
import csv
from fractions import Fraction as R
import hashlib
import json
from pathlib import Path
import sys
import zipfile

if not __debug__:
    raise RuntimeError("Enable Python assertions.")
root = Path.cwd()
r = root/'r807'
sys.path.insert(0,str(root/'aud816'))
from indice816 import ficha

def digest(f):
    with f.open('rb') as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()

with (Path(__file__).resolve().parents[2]/'data/intervals.csv').open() as f:
    rows = list(csv.DictReader(f))
labels = ['Discos y pentágono ' + s for s in ('763','764','766','767','768','774/776')]
labels += ['K8','K16','u_b462','u_a75','Ventana reparada','732 continua','Intercambio 742','Sectores']
assert len(rows) == len(set(labels)) == 14
points = {}
for row,label in zip(rows,labels):
    x,y = R(row['p_min']),R(row['p_max'])
    for p,owned in ((x,row['incl_min']),(y,row['incl_max']),((x+y)/2,'1')):
        if owned == '1':
            assert p not in points
            points[p] = label
assert len(points) == 29
for p,label in sorted(points.items()):
    assert ficha(p) == label, (p, label, ficha(p))
print('All 15 endpoints and 14 midpoints agree with the archived selector.')
assert (root/'Entangled_ronda_732/motor.cpp').read_bytes() == (root/'aud815/alto/base732.cpp').read_bytes()
print("Radial engine matches the independent archived copy.", digest(root/'aud815/alto/base732.cpp'))
def continuous(ranges, end, strict=False):
    a=0
    for x,y in sorted(ranges):
        assert 0<=x<y<=end and x<=a
        if strict:
            assert x==a
        a=max(a,y)
    assert a==end

s8 = json.loads((r/'r791/r790/estado790.json').read_text())
rects=s8['rectangulos']
assert len(rects)==s8['interiores']==234
assert all(4400<=q0<q1<=4500 for x,y,q0,q1 in rects)
for i in range(4400,4500):
    continuous(((x,y) for x,y,q0,q1 in rects if q0<=i<q1), 7500)
print('234 rectangles cover all 100 strips through Z = 0.75.')
with (r/'r791/paneles.csv').open() as f:
    rows = list(csv.DictReader(f))
assert len(rows) == 481
for row in rows:
    test = Path(row['testigo'])
    assert test.name == str(test)
    assert digest(r/'r791/datos'/test) == row['sha256']
print('All 481 original interior witnesses match their row hashes.')
s791 = json.loads((r/'r791/estado791.json').read_text())
s793 = json.loads((r/'estado793.json').read_text())
with (r/'paneles793.csv').open() as f:
    rows = list(csv.DictReader(f))
assert len(rows)==5748
data = {f.stem for f in (r/'datos').glob('*.npz')}
assert len(data)==sum(s793['testigos'].values())==3223
for f in sorted(data):
    with zipfile.ZipFile(r/'datos'/(f+'.npz')) as z:
        assert z.testzip() is None
used = set()
overlaps = []
new793 = []
strips = {i:[] for i in range(450,460)}
for row in rows:
    a,b,x,y=[int(row[k]) for k in ('q_min','q_max','Z_min','Z_max')]
    assert b==a+1 and a in strips
    strips[a].append((x,y))
    if row['G']:
        assert row['A_o_M'].startswith(('b_','m_'))
        overlaps.append(R(row['m'])-R(row['g']))
        if b>454:
            new793.append(overlaps[-1])
    else:
        assert not row['m'] and not row['g']
    for col in ('A_o_M','G'):
        t=row[col]
        if not t:
            continue
        if t=='a791':
            assert a==450 and [x,y] in s791['Z_en_diezmillonésimas']
        elif t=='m_polar':
            assert x>=9970000 and R(row['m'])==R('.0065')
        else:
            assert t in data
            used.add(t)
            q0,q1,z0,z1=map(int,t.split('_')[1:])
            assert q0<=a*1000<b*1000<=q1 and z0<=x<y<=z1
for panels in strips.values():
    continuous(panels, 10**7, strict=True)
assert min(overlaps)==R('.000044644899036724')
assert min(new793)>R('.00025356')
assert len(overlaps) == 2290
old={s.split('  ',1)[1][6:-4] for s in (r/'SHA256SUMS').read_text().splitlines() if s.split('  ',1)[1].startswith('datos/') and s.endswith('.npz')}
new={p[:-4] for p in (r/'nuevos793.txt').read_text().splitlines()}
assert len(old)==1914 and len(new)==1309 and not old & new and old | new == data
print('The two witness lists are disjoint and cover all 3,223 files.')
print('All 5,748 panels cover their ten strips. Distinct local references',len(used))
print('2,290 mass overlaps. Minimum computed from the recorded decimals', min(overlaps))
# Reconcile the openly readable tables with the copies used by the numerical engines.
public = Path(__file__).resolve().parents[2]/'data'
sys.path.insert(0,str(r))
import ley807
profiles=json.loads((r/'geometria803/perfiles.json').read_text())
assert 'perfil=[[948,1000,129,260000]]' in (root/'aud814/relevo/fuente.py').read_text()
for name,source,profile in [
    ('0.523_0.5375',r/'enlace807/u_b462.txt',ley807.perfil('u_b462')),
    ('0.5375_0.555',r/'camino804/u_a75.txt',profiles[1]),
    ('0.555_0.580',root/'aud814/relevo/ventana.txt',[[948,1000,129,260000]])]:
    assert digest(source)==digest(public/f'fourier_{name}.txt')
    with (public/f'profile_{name}.csv').open() as f:
        rows=csv.reader(f)
        assert next(rows)==['left','right','width','weight_numerator']
        assert [list(map(int,t)) for t in rows]==profile
assert digest(r/'enlace807/u_b462.beta')==digest(public/'band_factors_0.523_0.5375.txt')
print('The three Fourier tables, band factors and all 66 profile rows agree.')
