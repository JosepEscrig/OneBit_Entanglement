#!/usr/bin/env python3
"""Replay the numerical certificates from p = 0.514 through the boundary at 0.619."""
from pathlib import Path, PurePosixPath
from tempfile import TemporaryDirectory
import argparse
import csv
import hashlib
import os
import shlex
import shutil
import subprocess
import sys
import time
import zipfile

HERE = Path(__file__).resolve().parent
DRIVERS = HERE/'checks/intervals'
ARCHIVES = HERE/'certificates'
PYTHON = Path(sys.executable).absolute()
JOBS = {
    'cover':'Table 1, rectangle and panel coverage, file and engine correspondence',
    'disks-index':'Inherited numerical records, signs, masks and joins',
    'central-index':'Direct, complementary and radial partitions, prices and radial controls',
    'controls':'Arithmetic cross-checks, profile tests and supporting estimates',
    'disks-1':'(0.514, 0.515]  Geometry and 15 equatorial allocations',
    'disks-2':'(0.515, 0.517]  Geometry and 23 equatorial allocations',
    'disks-3':'(0.517, 0.518]  Geometry and 25 equatorial allocations',
    'disks-4':'(0.518, 0.519)  Geometry and 50 equatorial allocations',
    'join':'[0.519, 0.520]  Prices, large cuts and complementary cuts',
    'fields':'[0.519, 0.520]  The 41 exterior allocations and 65 interior fields',
    'polar':'[0.519, 0.520]  Three polar fields',
    'bands-1':'Supporting geometry and payments for the disk extension',
    'bands-2':'[0.520, 0.522]  Local geometry, prices, masks, allocations and payments',
    'cap':'(0.522, 0.5225]  Polar and high-inclination domains',
    'rectangles':'(0.522, 0.5225]  Remaining rectangles and exterior',
    'panels-base':'(0.5225, 0.523)  Initial fields and complementary checks',
    'panels-first':'(0.5225, 0.523)  First 1,914 witness files',
    'panels-last':'(0.5225, 0.523)  Remaining 1,309 witness files',
    'central-1':'[0.523, 0.5231]  5,360 direct and 383 complementary records',
    'central-2':'[0.5231, 0.525]  18,536 direct and 502 complementary records',
    'central-3':'[0.525, 0.5285]  21,092 direct and 608 complementary records',
    'central-4':'[0.5285, 0.5375]  27,116 direct and 304 complementary records',
    'central-5':'[0.5375, 0.540]  5,028 direct and 571 complementary records',
    'central-6':'[0.540, 0.555]  12,410 direct and 912 complementary records',
    'central-7':'[0.555, 0.580]  29,837 direct and 304 complementary records',
    'radial-1':'[0.580, 0.590]  20,760 boxes for the fixed parameter',
    'radial-2':'[0.590, 0.607]  33,780 boxes for the continuous radial source',
    'radial-3':'[0.607, 0.619]  4,943 boxes for its upper part'
}
EXTRA = {'baseline':'[0.500, 0.514]  Full original local driver',
         'disk-control':'Additional cross-check for the intermediate disk construction'}
ORDER = list(JOBS)
JOBS.update(EXTRA)

def safe(s):
    v=PurePosixPath(s)
    if not s or str(v)!=s or v.is_absolute() or '..' in v.parts or '\\' in s or ':' in s:
        raise ValueError(f'Unexpected path {s!r}')
    return v

def restore(dest):
    """Expand regular files in an empty directory and check each member."""
    dest.mkdir()
    inventory={}
    with (ARCHIVES/'files.tsv').open(encoding='utf-8',newline='') as f:
        for rec in csv.DictReader(f,delimiter='\t'):
            path=safe(rec['path'])
            archive=safe(rec['archive'])
            if len(archive.parts)!=1 or archive.suffix!='.zip' or path in inventory:
                raise ValueError(path)
            inventory[path]=rec
    bundles={r['archive'] for r in inventory.values()}
    if not bundles or bundles!={q.name for q in ARCHIVES.glob('*.zip')}:
        raise ValueError('Certificate bundle set differs from files.tsv')
    count=len(inventory)
    for name in sorted(bundles):
        with zipfile.ZipFile(ARCHIVES/name) as z:
            for info in z.infolist():
                key=safe(info.filename)
                r=inventory.pop(key)
                if name!=r['archive'] or info.file_size!=int(r['bytes']):
                    raise ValueError(info.filename)
                data=z.read(info)
                if hashlib.sha256(data).hexdigest()!=r['sha256']:
                    raise ValueError('Member digest mismatch for '+info.filename)
                p=dest/key
                p.parent.mkdir(exist_ok=True,parents=True)
                with p.open('xb') as f:
                    f.write(data)
                if p.suffix=='.sh':
                    p.chmod(0o755)
    if inventory:
        raise ValueError('Missing files, starting with '+str(next(iter(inventory))))
    (dest/'r807/cache').mkdir(exist_ok=True)
    print(f'Checked all {count:,} certificate files in {len(bundles)} archives.',flush=True)

def runjob(name,base,work):
    # Fresh state for each job. Several legacy drivers compile into the source tree.
    w=work/'input'
    if name.startswith('panels-'):
        src=base/'r807'
        if name=='panels-base':
            shutil.copytree(src/'r791',w)
        else:
            lists=['SHA256SUMS']
            if name=='panels-last':
                lists+=['SHA256SUMS793']
            files=set(lists)
            for ledger in lists:
                files.update(line.split('  ',1)[1] for line in (src/ledger).read_text().splitlines())
            shutil.copytree(src/'r791',w/'r791')
            for n in sorted(files):
                f=safe(n)
                if f.parts[0]=='r791':
                    continue
                (w/f.parent).mkdir(parents=True,exist_ok=True)
                shutil.copyfile(src/f,w/f)
            assert len(list((w/'datos').glob('*.npz')))==(1914 if name=='panels-first' else 3223)
    elif name in ['baseline','disk-control','disks-1','disks-2','disks-3','disks-4','bands-1','bands-2','cap','rectangles']:
        w.mkdir()
    else:
        shutil.copytree(base,w)
    def run(*cmd,cwd=w):
        print('Running',shlex.join([str(v) for v in cmd]),'in',cwd.relative_to(work),flush=True)
        subprocess.run(cmd,cwd=cwd,check=True)
    def py(s,cwd=w):
        run(PYTHON,'-Bu',*shlex.split(s),cwd=cwd)
    def driver(s,*args):
        run(PYTHON,'-Bu',DRIVERS/(s+'.py'),*args)
    def disk(n):
        src=base/'r807/r791'
        if not (763<=n<=791):
            raise ValueError(n)
        for i in range(790,n-1,-1):
            src=src/f'r{i}'
        d=w/f'step{n}'
        shutil.copytree(src,d)
        opts='' if n<770 else ' --todo' if n>=778 else ' --completo'
        if 773<=n<=776:
            opts+=' --procesos 1'
        py('verificar.py'+opts,cwd=d)
        shutil.rmtree(d)
    if name=='cover':
        driver('cover')
        driver('reserves')
        py('aud816/indice816.py')
    elif name=='disks-index':
        for s in ('r807/verificar793.py','aud808/historia/ecuador.py',
                  'aud814/baja/empalmes.py','aud815/empalme/verificar.py','aud816/verificar774.py --union'):
            py(s)
    elif name=='central-index':
        for tag in ('D','C'):
            py('aud814/baja/verificar.py --serie '+tag+' --union')
        for s in ('alta807/estado.py u_b462 union','alta805/verificar.py u_a75 --union',
                  'motor805/verificar.py u_a75 --union'):
            py(s,w/'r807')
        for s in ('aud812/ley/actas812.py --union -j 1','aud812/fusion/complementarios.py --union',
                  'aud813/directos.py ley --union -j 1','aud813/ley/complementarios.py --union',
                  'aud813/directos.py alta --union -j 1','aud813/alta/complementarios.py --union',
                  'aud815/ventana/unir.py -j 1','aud814/relevo/complementarios.py --union',
                  'aud816/radial/verificador.py --union -j 1','aud815/alto/movil.py union',
                  'aud816/precios/verificador.py',
                  'Entangled_ronda_732/verificar.py --solo-cortes --sanitizar --procesos 1'):
            py(s)
    elif name=='controls':
        for s in ('r807/motor805/manifiesto.py','aud815/auditoria/independiente.py','aud814/baja/fisica.py',
                  'aud814/baja/filtros.py','aud814/baja/polo.py','aud814/baja/cruces.py',
                  'aud813/ley/giro.py','aud813/matriz/salida.py','aud813/matriz/contraste813.py',
                  'aud814/relevo/contraste.py','aud815/ventana/mallas.py','aud816/radial/columnas.py',
                  'aud816/radial/polos.py'):
            py(s)
        py('contraste807.py u_b462',w/'r807')
    elif name in ('baseline','disks-1','disk-control','disks-2','disks-3','disks-4'):
        disk(763+['baseline','disks-1','disk-control','disks-2','disks-3','disks-4'].index(name))
    elif name in ('join','fields','polar'):
        py({'join':'aud815/empalme/verificar.py --todo','fields':'aud816/verificar774.py --todo -j 1',
            'polar':'aud816/polo/verificador.py --todo'}[name])
    elif name in ('bands-1','bands-2','cap','rectangles'):
        for i in {'bands-1':range(770,774),'bands-2':range(774,778),'cap':range(778,781),
                  'rectangles':(789,790)}[name]:
            disk(i)
    elif name.startswith('panels-'):
        if name=='panels-last':
            run('bash','releer793.sh','nuevos793.txt','1')
        else:
            run('bash','releer.sh','1')
    elif name=='central-1':
        for v in ('D','C'):
            driver('fast',v)
    elif name=='central-5':
        for engine in ('alta805','motor805'):
            py(engine+'/verificar.py u_a75 --todo',w/'r807')
    elif name.startswith('central-'):
        tag={'central-2':'462','central-3':'500','central-4':'570',
             'central-6':'800','central-7':'1100'}[name]
        driver('direct','.',tag,'0','1')
        if tag=='462':
            for v in ('C1','C2'):
                py('alta807/estado.py u_b462 '+v+' --todo',w/'r807')
        else:
            parent={'500':'aud812/fusion','570':'aud813/ley','800':'aud813/alta','1100':'aud814/relevo'}[tag]
            py(parent+'/complementarios.py --todo')
    elif name=='radial-1':
        driver('lowrad')
    elif name in ('radial-2','radial-3'):
        driver('fast','radial' if name=='radial-2' else 'finish')
    else:
        raise RuntimeError(name)

def main():
    if not __debug__:
        raise RuntimeError('The numerical checks need Python assertions.')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('tasks',nargs='*',help='One or more task names, in order')
    modes=parser.add_mutually_exclusive_group()
    modes.add_argument('--list',action='store_true',help='Print the task list')
    modes.add_argument('--extract',type=Path,metavar='NEW_DIRECTORY',help='Unpack for inspection only')
    modes.add_argument('--full',action='store_true',help='Run the entire middle interval, including controls')
    opt=parser.parse_args()
    if (opt.tasks and (opt.full or opt.list or opt.extract)) or any(t not in JOBS for t in opt.tasks):
        parser.error('Use task names from --list or one option on its own.')
    if opt.list:
        for task,desc in JOBS.items():
            print(f'{task:18} {desc}', ' (additional)' if task in EXTRA else '')
        return
    import verify
    verify.integrity()
    if opt.extract:
        restore(opt.extract.resolve())
        return
    os.environ.pop('PYTHONPATH',None)
    os.environ.pop('PYTHONOPTIMIZE',None)
    os.environ['PYTHONDONTWRITEBYTECODE']='1'
    for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','OMP_THREAD_LIMIT',
              'PROCESOS_ALTA','PROCESOS','HILOS',*(f'HILOS{i}' for i in range(763,808))):
        os.environ[k]='1'
    os.environ['PATH']=str(PYTHON.parent)+os.pathsep+os.environ.get('PATH','')
    requested=ORDER if opt.full else opt.tasks or ['cover']
    with TemporaryDirectory(prefix='onebit-') as tmp:
        base=Path(tmp)/'certificates'
        restore(base)
        for task in requested:
            t=time.monotonic()
            print('Starting',task,flush=True)
            with TemporaryDirectory(dir=tmp) as work:
                runjob(task,base,Path(work))
            print(f'PASS {task} ({time.monotonic()-t:.1f} s)',flush=True)
    print('Completed tasks:',', '.join(requested))

if __name__=='__main__':
    main()
