"""Cortes complementarios. Ronda 763."""
from base763 import *
def suelo():
    assert W+V/5-a('.000265')/a('.639')>Q
    assert W-a('.000265')/a('.639')>a('.026')
    assert w+v*beta<s*u-c*beta
    assert m*a('.30')>rt(1-a('.30')**2)
    assert m*a(".22")>rt(a(".5")) and m5*a(".22")>1
    assert beta<a(".22") and w*u-v*beta>a(".30") and s*u-c*beta>a(".30")
    assert V+W/2-a(".000265")/a(".639")>Q
    assert c*u-s*beta>a('.142')
    assert w-1/(m5*v-w)>0
    assert u*v-rt(1-u*u)*w>0
    def ar(x):
        return a('.5')-arc(x)/pi
    datos=[]
    for i in range(N):
        l=a(i)/N;h=a(i+1)/N
        if i<4600:z=a('.59')
        else:
            den=rt(1-l*l)
            if i>=6000:
                def cinco(vi,si):
                    return 2*ar(max(((u-si*h)/(vi*den)).a,((vi*l-beta)/(si*den)).a))
                assert cinco(v,w)+cinco(c,s)<a('.8'),(i,cinco(v,w),cinco(c,s))
            neg=a(0)
            if h>=v*u-w*beta:
                neg=ar(max(((u-v*h)/(w*den)).a,((w*l-beta)/(v*den)).a))
            centr=ar((w-1/(m5*v-w))*l/(v*den))
            pos=1-2*ar((l-a('.115'))/(m5*den))
            if i>=19060:
                pos=max(pos,5*(1-2*ar(beta/den)))
            j=pos-2*centr-10*neg
            err=a('.012') if i<6000 else a('.00075') if i<9000 else a('.00015')
            z=(1-h-R-err+V*j/2)/(1-R)
        t=a([l.a,h.b])
        def cola(m):
            return 1-m*(1-a(10)/7*((3*t**2-1)/2)*((m**2-1)/2)+a(3)/7*((35*t**4-30*t*t+3)/8)*((7*m**4-10*m*m+3)/8))
        if i<13600:
            assert z>a('1.875')*a('.14') and z>cola(a('.68')),(i,z,cola(a('.68')))
        else:
            assert z>cola(l),(i,z,cola(l))
        k=int(float(z.a)*T)-2
        assert 0<k<T and a(k)/T<z
        datos.append((k,k+(26000000 if i>=6000 else 0)))
    print('Alturas y mínimo del minorante común',N,min(datos)[0]/T,flush=True)
    return np.array(datos,dtype=np.int64)
def orden(z):
    i=np.arange(N,dtype=np.int64)
    p=3*i*i-N*N
    filas=[]
    # Cancelación del factor T antes del producto.
    assert 2*N*N*1000==800*T and 340*2*N*N<2**63 and 2*T*N<2**63
    for j in range(0,341,5):
        w=z+(p*j)//800
        assert 0<w.min() and w.max()<2*T
        c=np.r_[np.int64(0),np.cumsum(np.sort(w))]
        filas.append(c-((3*j*j*T*N+5*10**6-1)//(5*10**6)))
    # Sumar las dos integrales sólo debe descontar una vez el cuadrado de la tangente.
    ajuste=np.array([(3*j*j*T*N+5*10**6-1)//(5*10**6)for j in range(0,341,5)],dtype=np.int64)
    return np.array(filas),ajuste
def todas(z):
    datos,aj=orden(z[:,0]);otros,_=orden(z[:,1])
    margen=F(1,10000)
    mmin=F(1)
    def caja(l,r,b,h):
        nonlocal mmin
        if b>r:return 0
        h=min(h,r)
        L=F(l,N);R0=F(r,N);B=F(b,N);H=F(h,N)
        val=F(int((datos[:,l+b]+otros[:,max(0,l-h)]+aj).max()),T*N)
        g=grado2(H)
        val-=R0**2+(R0-B/2-L**2)/21+F(10,7)*g
        if val>margen*R0**2:
            mmin=min(mmin,val/R0**2)
            return 1
        assert max(r-l,h-b)>1,(l,r,b,h,float(val/R0**2))
        if r-l>=h-b:
            k=(l+r)//2
            return caja(l,k,b,h)+caja(k,r,b,h)
        k=(b+h)//2
        return caja(l,r,b,k)+caja(l,r,k,h)
    n=caja(140*N//1000,N//2,0,N//2)
    print('Cajas en M y semidiferencia simétrica, margen normalizado',n,float(mmin))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Activar aserciones')
    z=suelo();todas(z)
