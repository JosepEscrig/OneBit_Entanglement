import os,sys,time
from pathlib import Path
w=Path('.').resolve()
def enter(q):
 d=w/q
 os.chdir(d)
 sys.path.insert(0,str(d))
t=time.monotonic()
test=sys.argv[1]
def out(i,n):
 if i==0 or i in [3,20,50] or i%100==99 or i+1==n:print(i+1,'of',n,'%.2f s'%(time.monotonic()-t), flush=True)
if test=='finish':
 enter('aud815/alto')
 from movil import compila,control
 compila()
 count=0
 for i in range(128):
  count+=control(i,True)
  if i%2==0:print('bands',i+1, count,round(time.monotonic()-t,1),flush=True)
 assert count==4943
elif test=='radial':
 enter('aud816/radial')
 from verificador import *
 guardia()
 rows=leer()
 compilar()
 for i,row in enumerate(rows):
  repetir(row)
  out(i,len(rows))
elif test in ('D','C'):
 enter('aud814/baja')
 from verificar import *
 rows=list(leer(test))
 if test=='D':hi=k.inicioD()
 else:G=k.inicioC("C460").G
 for i,(v,H,tipo,_,_) in enumerate(rows):
  if test=='D':
   w=k.directa(hi,[tag]+v[:11])
   assert w[1:15]==v,(v,w)
  else:
   w,ok,ext,*_=G.prueba(tag,*v[:2],*v[5:8],*v[11:14],H)
   assert ok==ext==1 and w==v[:-1],(w,v)
  out(i,len(rows))
else:raise ValueError(test)
print('COMPLETE',test,flush=True)
