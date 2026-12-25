from pathlib import Path
import sys
sys.path.insert(0,str(Path.cwd()/'Entangled_ronda_732'))
from verificar import *
if not __debug__: raise RuntimeError
partes=validar(json.loads((P/'certificado.json').read_text()))
tareas=partes[0]+partes[1]
assert [len(z) for z in partes[:2]]==[15796,4964]
with tempfile.TemporaryDirectory()as tmp:
 ruta=str(Path(tmp)/'prueba.so')
 subprocess.run(['g++','-O3','-std=c++17','-fPIC','-shared','-fsanitize=undefined','-fno-sanitize-recover=all',str(P/'motor.cpp'),'-o',ruta],check=True)
 inicio=perf_counter()
 for i,rec in enumerate(tareas,1):
  assert repetir((rec,ruta))==1
  if i%100==0 or i in (1,15796,20760):print(i,'of 20760',round(perf_counter()-inicio,1),flush=True)
print('COMPLETE 20760')
