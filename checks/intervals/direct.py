"""Recompute a disjoint slice of the archived direct checks. All comparisons use the original engines."""
import os,sys,time,csv
from pathlib import Path
if not __debug__:raise SystemExit('Python assertions must be enabled.')
root=Path(sys.argv[1]).resolve()
kind=sys.argv[2]
part,parts=map(int,sys.argv[3:5])
assert 0<=part<parts
start=time.monotonic()
def enter(folder):
 place=root/folder
 os.chdir(place)
 sys.path.insert(0,str(place))
if kind=='462':
 enter('r807')
 sys.path.insert(0,str(root/'r807/alta807'))
 import estado as e
 tag='u_b462'
 rows=list(e.actas(tag))
 import puente as p
 p.activar(tag)
 def replay(r):
  w=p.hi.evaluar(r[:12])
  assert w[:15]==r,(w,r)
elif kind in ('500','570','800'):
 enter({'500':'aud812/ley','570':'aud813/ley','800':'aud813/alta'}[kind])
 import directas as di
 rows=[list(map(int,r)) for r in csv.reader(Path('directas.csv').open())]
 di.hibrido=di.inicioD()
 def replay(r):
  w=di.calcula(r[:11])
  assert list(w[:14])==r,(w,r)
elif kind=='1100':
 enter('aud815/ventana')
 import unir as u
 ps=u.partes()
 rows=[r for k in ps for r in u.control(k)]
 u.banco()
 def replay(r):
  w=u.co.calcula(r[:11])
  assert list(w[:14])==r,(w,r)
else:raise ValueError(kind)
n=len(rows)
assert n=={'462':18536,'500':21092,'570':27116,'800':12410,'1100':29837}[kind]
# Interleave the indices to balance the cost. Include every record once.
sub=rows[part::parts]
print('Batch',kind,part,parts,'records',len(sub),'of',n,flush=True)
for i,r in enumerate(sub,1):
 replay(r)
 if i in (1,10,50,len(sub)) or i%100==0:print(i,'of',len(sub),'in',round(time.monotonic()-start,2),'s',flush=True)
print('COMPLETE',kind,part,parts,len(sub))
