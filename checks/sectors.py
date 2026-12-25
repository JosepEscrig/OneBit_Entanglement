"""Certificados en p=.810 del relevo de acimut. Ejecutar python -Bu aud813/bolas/sectores.py."""
from fractions import Fraction as R
from flint import ctx,arb
import numpy as np
ctx.prec=180
r=R(31,50)
K=1-r*r
def B(x):return arb(x.numerator)/int(x.denominator)
D=2**26
def entorno(x,positivo=True):
    if x.is_zero():return 0,0
    a=round(float(x)*D)
    l,u=a-1,a+1
    assert x*D>l and x*D<u
    if positivo:l=max(l,0)
    return l,u
xs=[R(i,20) for i in [0,1,3,6,8,11,15,18,20]]
abc=[[0,266,710,1290,1650,2210,2900,3400,3620],
     [0,0,0,0,0,10,580,3000,2744],
     [0,266,710,1290,400,240,90,30,400]]
def integral(t):return sum((a+b)*(u-l)/2 for a,b,l,u in zip(t,t[1:],xs,xs[1:]))
N=sum(map(integral,abc))/3
perfiles=[[v/N for v in fila] for fila in abc]
def perf(j,w):
    i=next(i for i,v in enumerate(xs[1:]) if w<=v)
    a,b=perfiles[j][i:i+2]
    return a+(b-a)*(w-xs[i])/(xs[i+1]-xs[i])
def tabla(n,j):
    assert n%20==0
    tabla=[]
    for i in range(n):
        l,u=R(i,n),R(i+1,n)
        a,b=perf(j,l),perf(j,u)
        z=(l+u)/2;z2=(l*l+l*u+u*u)/3
        v=(a+b)/2;v2=(a*a+a*b+b*b)/3
        g=(b-a)*n;d=a-g*l
        def arco(x):return (x*(1-x*x).sqrt()+x.asin())/2
        def momento(x):return -(1-x*x)**1.5/3 if x<1 else arb(0)
        f=(arco(B(u))-arco(B(l)))*n
        zf=(momento(B(u))-momento(B(l)))*n
        fila=[B(z),B(K+r*r*z2),f,B(v),B(v2),B(g*z2+d*z),B(g)*zf+B(d)*f,B(min(a,b))]
        tabla.append(list(map(entorno,fila)))
    return np.array(tabla,dtype=np.int64).transpose(1,2,0)
def cosenos(m,j):
    h=arb.pi()/(3*m)
    return [entorno((((i+1)*h).sin()-(i*h).sin())/h,False) for i in range(j*m,(j+1)*m)]
def mul(x,y):return (x*y)//D
def sup(x,y):return -((-x*y)//D)
def vec(x):return x[:,None]
def prod(x,y):return mul(vec(x),y)
def techo(x,y):return sup(vec(x),y)
def intercala(x,y,c):
    # x,y intervalos no negativos. x + c*y con c de signo arbitrario.
    a,b=c
    return x[0]+mul(a,y[int(a<0)]),x[1]+sup(b,y[int(b>=0)])
def candidato(P,Q,C,E,U):
    p,q,c,e=[v/D for v in (P,Q,C,E)]
    t=(c-e*np.sqrt(np.maximum(0.,p*q-c*c)/np.maximum(1.e-14,q-e*e)))/np.maximum(1.e-14,q)
    t=np.minimum(U,np.rint(D*np.maximum(0.,t)).astype(np.int64))
    assert t.max()<=2*D and t.min()>=0 and np.all(t<=U)
    return t
def coste(P,Q,C,Z,E,t):
    # Todos los argumentos son enteros sobre el mismo denominador D.
    R0=P+sup(sup(t,t),Q)-mul(2*t,C)
    assert 0<=R0.min() and R0.max()<=128*D
    R1=R0*D
    rt=np.rint(np.sqrt(R1)).astype(np.int64)+1
    assert rt.min()>=0 and rt.max()<=12*D and np.all(rt*rt>=R1)
    g=rt-Z+sup(t,E)
    assert g.min()>=0 and g.max()<=20*D
    return g
def globales(n,m):
    q,k=entorno(B(r)),entorno(B(K))
    l=0
    for j in range(3):
        z,p,f,v,v2,zv,fv,_=tabla(n,j)
        P=techo(p[1],v2[1]);Q=P.T
        Z=mul(q[0],prod(z[0],v[0]));E=sup(q[1],techo(z[1],v[1])).T
        X=prod(zv[0],zv[0]),techo(zv[1],zv[1])
        Y=mul(k[0],prod(fv[0],fv[0])),sup(k[1],techo(fv[1],fv[1]))
        for c in cosenos(m,j):
            a,b=intercala(X,Y,c)
            C=np.maximum(0,np.maximum(a,-b))
            l+=int(np.sum(coste(P,Q,C,Z,E,candidato(P,Q,C,E,D))))
    l=R(l,3*m*n*n*D)
    print('Global, n y m',n,m,'cota de Lambda',l,float(l))
    return l
def franja(W):
    a=[R(i,W) for i in range(W)]
    a+=[1-R(1,W*2**i) for i in range(1,17)]+[R(1)]
    f=lambda w:(1-B(w*w)).sqrt()
    p=np.array([entorno(B(u)) for u in a],dtype=np.int64).T
    t=np.array([entorno(f(u)) for u in a],dtype=np.int64).T
    s=[]
    for x,y in zip(a,a[1:]):
        if y<1:s.append(entorno(B((y-x)**2)/(8*f(y)**3))[1])
        else:s.append(entorno(f(x))[1])
    return a,p,t,np.array(s,dtype=np.int64)
def locales(n,m,W):
    assert W%20==0
    q,k=entorno(B(r)),entorno(B(K))
    a,p,t,s=franja(W)
    V=[[perf(j,u) for j in range(3)] for u in a]
    L=[]
    for j in range(3):
        z,R2,f,v,v2,zv,fv,bot=tabla(n,j)
        P=vec(R2[1]);Z=vec(mul(q[0],z[0]))
        u=np.array([entorno(B(y[j]))[1] for y in V],dtype=np.int64)
        cap=np.minimum(2*D,D*vec(bot[0])//np.maximum(1,np.maximum(u[:-1],u[1:])))
        E=sup(q[1],p[1]);Q=k[1]+sup(E,E)
        X=prod(z[0],p[0]),techo(z[1],p[1])
        Y=mul(k[0],prod(f[0],t[0])),sup(k[1],techo(f[1],t[1]))
        g0,g1=0,0
        for c in cosenos(m,j):
            low,high=intercala(X,Y,c)
            pos=(low[:,:-1]+low[:,1:])>=0
            c0=np.where(pos,low[:,:-1],-high[:,:-1])
            c1=np.where(pos,low[:,1:],-high[:,1:])
            t0=candidato(P,(Q[:-1]+Q[1:])//2,(c0+c1)//2,(E[:-1]+E[1:])//2,cap)
            g0+=np.sum(coste(P,Q[:-1],c0,Z,E[:-1],t0),axis=0)
            g1+=np.sum(coste(P,Q[1:],c1,Z,E[1:],t0),axis=0)
        L.append((np.maximum(g0,g1)+m*n-1)//(m*n)+2*s)
    minima=[]
    for iz in [0,1]:
        margenes=[]
        for i in range(len(a)-1):
            w=a[i+iz]
            if not w:continue
            u=V[i+iz];b=sum(u)/3
            techo_L=sum(R(int(L[j][i]),D)*u[j] for j in range(3))/3
            d=2*r*w+R('.19')*u[0]-R('.54993')*(u[0]-b)-techo_L
            margenes.append((d/b,w))
        margen,w=min(margenes)
        print('Local, n m W, extremo',n,m,W,iz,'cota de S/b',margen,float(margen),'en w',w)
        minima.append(margen)
    return min(minima)
def masa(q):return B((1-q)/2)+B((1-q*q)/(2*q))*B(q).atanh()
def verificar():
    a,l,d=R('.54993'),R('.44967'),R('.0024')
    assert N==R(59867,60)
    areas=list(map(integral,perfiles))
    assert areas==[R(i,59867) for i in [118587,36927,24087]]
    delta=2-areas[0]
    assert sum(areas)==3 and 0<delta<R('.0192')
    assert B(R('.54992'))<masa(r)<B(a)
    assert 1-a-l==R('.0004')
    print('Normalización',N,'áreas',*areas,'delta',delta)
    print('A(.62)',masa(r))
    assert globales(160,60)<l
    assert locales(200,40,240)>d
    print('Certificado en p=.810. A < .54993, Lambda < .44967, S/b > .0024.')
    q0=R('.76')
    assert B(R('.396'))<masa(q0)<B(R('.397'))
    assert masa(R('.67'))<B(R('.499'))
    for i,w in enumerate(xs[1:],1):
        m=[y[i] for y in perfiles]
        u,b=m[0],sum(m)/3
        assert 0<=min(m) and max(m)==u<4 and 0<b<4*w
        T=lambda q,A:(2*q*w+(1-q)*u/2-A*(u-b))/b
        assert T(r,a)>R('.358')
        assert T(q0,R('.397'))>R('.408')
    assert a/R('.358')<R('1.54') and a/(1-a)<R('1.23')
    assert R('.397')/R('.408')<R('.999')
    e,f=R('.0048'),R('.017')
    assert a/(1-a)*(1-a-l)/(a-l)>e
    assert 4*a*d/(a+d)**2>f
    assert R('.54')/(1-f)<1
    assert 1250*e==6 and 353*f>=6
    assert arb(3).exp()>16 and 2/(1-R(1,16**2))*R(4,3)<R('2.68')
    assert 1/R('1.999')<R('.501')
    assert 1-R('.396')+(a-R('.19'))*delta<R('.612')
    assert R('.19')*delta/(1-a-l+(a-R('.19'))*delta)<R('.5')
    assert R('.501')*(1+R('2.68')*1250)+R('.612')*R('1.5')*(1+R('2.68')*353)<2550
    assert R('.12')*delta/(1-2*R('.397')+(R('.397')-R('.12'))*delta)<R('.011')
    assert R('.397')*R('2.011')<R('.799')
    assert 1+R(2550)/R('.396')<6441
    print('Paseos, factores menores que 1.54, holguras .0048 y .017.')
    print('Coste público medio, menos de 2550 evaluaciones y 6441 propuestas de lente.')
    print('Desde q=.76, sin paseos. Para q<1 en este tramo, menos de .799 evaluaciones y 3.011 propuestas en media.')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Ejecutar con aserciones habilitadas')
    verificar()
