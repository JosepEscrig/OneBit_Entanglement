"""Reconstruct both integration trees from stored binary64 endpoints."""
from fractions import Fraction as Q
import json
from hashlib import sha256
def fr(x):return Q(float(x))
def raiz(z,nombre,tag,l,h):
    base='proofs/protocols/'+nombre+'/'
    def datos(f):return z.read(base+f)
    def evidencia(f):return datos('evidence/'+tag+'_'+f)
    a=json.loads(evidencia('independent_audit.json'))
    for k,t in {'root':evidencia('root.json'),'tree':evidencia('tree.jsonl'),'auditor':datos('code/audit_certificate.py'),'probe_source':datos('code/hall_probe.cpp')}.items():
        assert sha256(t).hexdigest()==a['hashes'][k]
    r=list(map(fr,json.loads(evidencia('root.json'))['root']))
    assert r[0]<=2*l-1<2*h-1<=r[1] and r[2:]==[0,1,0,1]
    nodos={'r':(r,512)}
    cont=0;minimo=1;impreso=1;vol=0
    for fila in evidencia('tree.jsonl').splitlines():
        m=json.loads(fila)
        ident=m['id'];caja,n=nodos.pop(ident)
        assert list(map(fr,m['box']))==caja and n==m['N']
        for k in (0,2,4):assert caja[k]<caja[k+1]
        if m['status']=='REFINE':
            assert m['next_N']==2*n
            nodos[ident]=caja,n*2
        elif m['status']=='SPLIT':
            j=2*m['axis'];assert j in (0,2,4)
            for k in (0,1):
                hijo=caja[:];hijo[j+1-k]=fr((caja[j]+caja[j+1])/2)
                nodos[ident+str(k)]=hijo,n
        else:
            assert m['status']=='PASS'
            inp=m['input'].split();out=m['stdout'].split()
            assert inp[0]==ident==out[0] and out[1]=='OK' and int(out[3])==0
            assert list(map(fr,inp[1:5]+inp[7:]))==caja+[fr(m['z'])]
            assert list(map(int,inp[5:7]))==[n,1] and 0<fr(m['z'])<1 and fr(m['z']).denominator<=2**20
            val=list(map(fr,out[6:]))
            assert len(val)==14 and all(i<=j for i,j in zip(val[::2],val[1::2]))
            assert 0<val[0]==fr(out[2])==fr(m['lower_bound'])
            centros=[fr((caja[i]+caja[i+1])/2) for i in [0,2]]
            for extremo in (0,2):
                inf,sup=val[2+extremo:4+extremo]
                for i in range(2):
                    t=6+extremo+4*i
                    vect=[(e-centros[i])*d for e in caja[2*i:2*i+2] for d in val[t:t+2]]
                    inf+=min(vect);sup+=max(vect)
                assert val[0]<=inf<=sup<=val[1]
                minimo=min(minimo,inf)
            impreso=min(impreso,val[0])
            cont+=1;vol+=(caja[1]-caja[0])*(caja[3]-caja[2])*(caja[5]-caja[4])
    assert not nodos and cont==a['accepted_leaves'] and vol==r[1]-r[0]
    assert impreso==Q(a['minimum_reported_lower_bound_exact'])
    assert minimo==Q(a['minimum_exact_reassembled_lower_bound'])
    assert impreso-Q(3,2**43)>Q(1,2**42)
    print('p',l,h,'hojas',cont,'volumen',vol,'cota impresa',impreso,'reconstruida',minimo)
