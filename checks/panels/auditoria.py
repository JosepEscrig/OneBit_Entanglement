"""Control del selector de dos muestras independientes, intervalo superior."""
from anclas import *
from pathlib import Path
from barrer import bands
from mpmath import iv
iv.dps=53
j=iv.mpf
def vals(q):
 s=iv.sqrt(1-q*q);L=iv.log((1+q)/(1-q))/2
 C=1+q-(1-q*q)*L/q
 return s,L,C
def raiz(k,lo):
 a=j(lo);b=a+j('1e-22')
 def signo(w):return (1-vals(w)[2])-(1-w)/2*(k==0)
 assert signo(a)>0 and signo(b)<0
 return j([a.a,b.b])
q0=raiz(0,'0.5568222970072945556995')
qR=raiz(1,'0.6685235133827100852812')
def derivadas():
 for k in range(2850,6690):
    q=j([k,k+1])/10000
    s,L,C=vals(q)
    c1=1-1/q+(1+1/q**2)*L
    c2=1/q**2-2*L/q**3+(1+1/q**2)/(1-q*q)
    assert c1>1 and c1<2.5 and abs(c2)<4
    if q>q0:continue
    X=2*(q/(1-q)-L)
    x1=2/(1-q)**2-2/(1-q*q)
    x2=4/(1-q)**3-4*q/(1-q*q)**2
    R=iv.exp(X);M=R-1
    H=2*q/M
    h1=2/M-2*q*R*x1/M**2
    h2=-(4*R*x1+2*q*R*(x1**2+x2))/M**2+4*q*(R*x1)**2/M**3
    u=s/iv.sqrt(H*(H+2*q))
    u1=u*(-q/(1-q*q)-h1/2/H-(h1+2)/2/(H+2*q))
    assert 0<H<3 and -18<h1<0 and abs(h2)<130 and 0<u1<8,(k,h1,h2,u1)
 print('Cotas de las derivadas verificadas.')
def panel(i,repetir=True):
 a,b,n,A,V,W=bands[i]
 data,h=config(a,b,n,A,V,W)
 lineas=data.splitlines();header=list(map(int,lineas[0].split()))
 assert header[:4]==[A,V,W,n] and 0<header[4]<header[5]<D
 a0=j(a)/1000;a1=j(b)/1000 if b<669 else qR
 for k,l in enumerate(lineas[1:]):
    q=a0+(a1-a0)*k/n
    s,L,C=vals(q)
    if q<q0:
        H=2*q/(iv.exp(2*q*C/(s*s))-1)
        u=s/iv.sqrt(H*(H+2*q))
        angle=iv.atan2(u,iv.sqrt(1-u*u))
    else:
        assert q>q0
        H=2*(1-C);angle=iv.pi/2
    if not k:
        assert j(header[4])/D < 2*(C-q)/(2*C+H)
        assert j(header[5])/D > 1-2*q/(2*C+H)
    for x,y in zip(l.split(),[q,s,C,H,angle]):assert abs(j(x)-y)<j('1e-17'),(x,y)
 assert len(lineas)==n+2
 path=Path('producto_datos')/('p%d.out'%i)
 if repetir:
    result=subprocess.check_output(['./producto'],input=data,text=True)
    assert result==path.read_text()
 filas=[[int(k)for k in u.split()]for u in path.read_text().splitlines()]
 assert [x[0]for x in filas]==list(range(n+1))
 m=F(min(x[1]for x in filas),K*D)
 w=F(max(x[2]for x in filas),K)
 dq=F(b-a,1000*n)
 e=330*dq**2+2*dq*w+F(22,7)**2*(F(1,16*A*A)+F(1,4*V*V))+F(60,W*W)+F(1,10**8)
 assert m>e,(i,float(m),float(e))
 return i,int(m*10**9),int(e*10**9)+1,int((m-e)*10**9)
if __name__=='__main__':
 import multiprocessing as mpool
 assert __debug__
 derivadas()
 if '--lista' in sys.argv:
    for i in range(len(bands)):print(panel(i,False))
 else:
    with mpool.get_context('fork').Pool(3) as pool:
        for v in pool.imap(panel,range(len(bands))):print(v)
