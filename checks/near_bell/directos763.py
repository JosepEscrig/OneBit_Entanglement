"""Cortes directos con zonas de alturas y tangentes enteras. Ronda 763."""
from base763 import *
def bandas():
    assert 2*(W*e+V*E)/(pi*K*rt(1-a('.9')**2)*rt(1-a('.72')**2))<1
    limites=[]
    def cap(x):return a(15)/8*x*(1-2*x**2/3+x**4/5)
    assert cap(a('.305'))<a('.538') and cap(a('.610'))<a('.924')
    datos=[]
    for i in range(N):
        l=a(i)/N;h=a(i+1)/N
        t=a([l.a,h.b])
        if i<1120:
            D=B=par=a(0)
        else:
            if i<14400:
                j=V*(central(t,a(1),a(0),m5)+2*central(t,c,s,m5)+8*capplus(t))+W*central(t,r,d,m)
                j=j.b/2
                p=(V*reten(h,m5,E)+W*reten(h,m,e)).b
            else:
                p=R;j=(W+5*V)/2
            pfull=(2/pi*(V*arc((m5*h+Q*(1+E)/K)/rt(1-h*h))+W*arc((m*h+Q*(1+e)/K)/rt(1-h*h)))).b if i<5000 else R
            cd=a(".0260") if i<1540 else a(".0137") if i<2900 else a(".0004") if i<3800 else a(".0002")
            cn=a(".0260") if i<1540 else a(".0137") if i<3800 else a(".0096") if i<4720 else a(".00025")
            base=K*l-j
            D=max(a(0),(base-p-cd)/(1-R))
            B=max(a(0),(base-Q*(a(".987") if i<4600 else 1)-cn)/(1-R))
            par=(2*base-pfull-cd-cn)/(1-R)
            if i>=3800:
                assert D>0 and B>0
                limites.append((D,B))
        def precio(z):
            k=int(float(z.a)*T)-2
            assert -T<=k<3*T and (a(k)/T<z)
            return k
        bajo,alto=sorted((precio(D)+10000000,precio(B)-10000000))
        datos.append((bajo,max(alto,precio(par)-bajo)))
    return np.array(datos,dtype=np.int64),limites
def cruce(limites,cap):
    # Se escoge la frontera con flotantes y se prueba de nuevo con intervalos.
    t=(np.arange(3800,N)+.5)/N
    capa=np.array([float(row[0].a) for row in limites])
    u=np.zeros_like(t)
    v=np.ones_like(t)
    for _ in range(28):
        y=(u+v)/2
        z=y*(1-10/7*((3*t*t-1)/2)*((y*y-1)/2)+3/7*((35*t**4-30*t*t+3)/8)*((7*y**4-10*y*y+3)/8))
        k=np.minimum(z,float(cap[0]))<capa-.000045
        u=np.where(k,y,u)
        v=np.where(k,v,y)
    g=np.minimum.accumulate((u*N).astype(int)[::-1])[::-1]
    assert g.min()>=3800,g.min()
    m=[a(1),a(1)]
    for k in [0,1]:
        # En la segunda copia se cubren todas las bandas cuya frontera no llega a i+1.
        alturas=g if k==0 else np.searchsorted(g,np.arange(3801,N+1),side='left')+3800
        for i,U0 in enumerate(alturas,3800):
            v=limites[i-3800][k]
            if v>a(cap[k]):continue
            U=a(int(U0))/N
            t=a([(a(i)/N).a,(a(i+1)/N).b])
            coste=U*(1-a(10)/7*((3*t**2-1)/2)*((U**2-1)/2)+a(3)/7*((35*t**4-30*t*t+3)/8)*((7*U**4-10*U*U+3)/8))
            gap=v-coste
            assert gap>0,(i,k,U0,float(v.mid),float(coste.mid))
            m[k]=min(gap,m[k])
    print('Frontera por bandas. Altura de inicio, holguras sin saturar',g.min(),[float(x.a) for x in m])
def orden(z):
    i=np.arange(1,N+1,dtype=np.int64)
    p=3*i*i-N*N
    assert 2*N*N*1000==800*T
    filas=[];aj=[]
    for j in range(60,351,5):
        w=z+((-p*j)//800)
        assert w.min()>=0 and w.max()<2*T
        filas.append(np.r_[np.int64(0),np.cumsum(np.sort(w))])
        aj.append((3*j*j*T*N+5*10**6-1)//(5*10**6))
    return np.array(filas),np.array(aj,dtype=np.int64)
def todas(z):
    datos,aj=orden(z[:,0]);otros,_=orden(z[:,1])
    margen=F(1,10000)
    mmin=F(1)
    def caja(l,r,b,h):
        nonlocal mmin
        if b>r:return 0
        h=min(h,r)
        L=F(l,N);R0=F(r,N);B=F(b,N);H=F(h,N)
        val=F(int((datos[:,l+b]+otros[:,max(0,l-h)]-aj).max()),T*N)
        g=grado2(H)
        val-=R0**2+F(1,100)**2/F(9,14)+(R0-B/2-L**2)/21+F(10,7)*g
        if val>margen*R0**2:
            mmin=min(mmin,val/R0**2)
            return 1
        assert max(r-l,h-b)>1,(l,r,b,h,float(val/R0**2))
        if r-l>=h-b:
            k=(l+r)//2
            return caja(l,k,b,h)+caja(k,r,b,h)
        k=(b+h)//2
        return caja(l,r,b,k)+caja(l,r,k,h)
    n=caja(6100,N//2,0,N//2)
    print('Cajas directas en masa y diferencia simétrica, margen',n,float(mmin))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Activar aserciones')
    z,limites=bandas()
    cruce(limites,[".924",".538"])
    cruce(limites,[".538",".924"])
    todas(z)
