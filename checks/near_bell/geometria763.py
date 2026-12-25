"""Anillos, concurrencia, envolvente de la marca y normalización de la lectura."""
from proyeccion763 import *
cfg={1:('.01362','.06265','.06265','.12567',12,395,'.0094'),
     2:('.114','.114','.10450','.20946',7,140,'.0187')}
def colisiones(paso,ns):
    # Sumamos los arcos de todos los pares no ordenados y dividimos por N.
    p=[]
    for i,n in enumerate(ns):
        for k in range(n):
            p.append((iv.sin(i*paso),iv.cos(i*paso),2*pi*k/n))
    B=sum(asin(i*Q/(1+sig*Q)) for sig in [-1,1] for i in [1,2])
    R=asin(2*lam*Q)/2
    h=a('.10450')
    assert B+2*asin(lam*Q*rt(a('.5')))<2*h
    assert B+2*R<pi/2
    T=B+R
    assert iv.cos(R)*iv.cos(T)>iv.cos(2*h)
    val=a(0);n=0
    for i,(s,c,t) in enumerate(p):
        for r,h0,u in p[:i]:
            v=abs(c*h0+s*r*iv.cos(t-u))
            assert v<iv.cos(2*h)
            if v<iv.cos(T+R):continue
            x=(iv.cos(R)-v*iv.cos(T))/(rt(1-v*v)*iv.sin(T))
            val+=a('.5')-arc(x)/pi
            n+=1
    val/=len(p)
    print('Pares posibles, pérdida máxima de prioridad',n,float(val.b))
    assert (1-val)*a('1.053')>1
def parametros():
    assert K<rt(1-Q*Q) and lam*(1+Q)<1
    assert a(cfg[1][-1])+a(cfg[2][-1]) == W or F(cfg[1][-1])+F(cfg[2][-1])==F('.0281')
    t2=(2*lam*Q)**2
    assert (1-rt(1-t2))/2<D
    assert a('21.6')*a('7.6')*4-a('24.6')**2>4*a('21.6')*a('.59')
    assert a('24.6')*D/(4*(1-D))+t2*a('2.5')*(a('.5')+1/(4*rt(1-D)))<a('.011')
    err=a('7.6')*(1-rt(1-D)*(1-2*D)**2)+a('24.6')*D/(4*(1-D))+t2**2/(64*(1-D)**a('1.5'))
    assert err<a('.040')
    assert 16*gain/(pi*lam*rt(1-D))<a('1.748')
    I=1-a('2.5')/3+a('3.8')/5-a('4.1')/7+a('1.8')/9
    fac=2*gain*lam*I/(pi*rt(1-t2))
    assert fac<a('.1122') and fac*Q**2*3<a('.000265')
    assert (rt(1-(2*Q/(1-Q))**2)/2+rt(1-(Q/(1-Q))**2))>a('1.4987')
    assert a('1.4987')/(1+Q)>a('1.457') and a('1.5')/(1-Q)<a('1.544')
    assert 1-gain*a('1.675')*a('1.544')/lam>a('.113')
    def J(x):return a('7.462')-a('53.753')*x+a('122.32')*x**2-a('80.64')*x**3
    def der(x):return -a('53.753')+a('244.64')*x-a('241.92')*x*x
    for i in range(875):
        x=a(i)/1000;y=a(i+1)/1000
        assert min(J(x),J(y),J(x)+der(x)/3000,J(y)-der(y)/3000)>0
    assert J(a('.88'))<0 and der(a('.875'))<0 and a('244.64')-a('483.84')*a('.875')<0
    for i in range(87500,88000):
        x=a([i,i+1])/100000
        assert x*rt(1-x)*(a('3.731')-a('10.64')*x+a('11.52')*x*x)<a('1.007')
    def tail(x):
        t=1-x
        return t*rt(t)*(a('4.611')*2/3-a('12.4')*t*2/5+a('11.52')*t*t*2/7)
    z0=a('.875');z1=a('.88')
    tails=[a(0) for _ in range(3)]
    for j in (1,2):
        dev,delta,h,paso,n,nc,wt=cfg[j]
        dev,delta,h,paso,wt=map(a,(dev,delta,h,paso,wt))
        L,S=radio(j)
        assert n*paso<pi/2-h and paso>2*h
        ns=[1]
        for i in range(1,n+1):
            y=iv.sin(i*paso)
            k=int(float((pi/asin(iv.sin(h)/y)).a))
            assert iv.sin(pi/k)*y>iv.sin(h) and iv.sin(pi/(k+1))*y<iv.sin(h)
            ns.append(k)
        assert sum(ns)==nc
        assert asin(j*lam*Q)/2+(0 if j==1 else asin(Q/(1-Q))+asin(2*Q/(1-Q)))<dev
        assert asin(j*Q/(1-Q))+asin(j*lam*Q)/2<L<S<iv.sin(h)
        p=2/pi*(iv.atan2(rt(d*d-delta*delta),r)-delta*(pi/2-asin(r*delta/(d*rt(1-delta*delta)))))
        assert p>a(['.689','.639'][j-1])
        b=(1+dev)**2;lo=(1-dev)**2*(1-D)
        T=tail(a(0))-tail(z0)+tail(z1)+a('1.007')*iv.ln(z1*b/(z0*lo))
        if j==2:
            assert b*a('.5')<z0
            T+=a('.053')*(T-tail(a(0))+tail(b*a('.5')))
        area=a('1.748')/(1-D)*T
        capacidad=nc*wt*p*j
        assert area<capacidad
        assert lam*Q*j/(2*rt(lo))<L
        if j==2:
            colisiones(paso,ns)
        for k,edge in enumerate(['.23','.30','.45']):
            y=a(edge)-dev
            tails[k]+=a('.1122')*j*Q**2/(2*norma(j))*(1/rt(y*y-S*S)-1/rt(y*y-L*L))
        print('Escala, anillos, integral, capacidad, normalización',j,ns,float(area.b),float(capacidad.a),float(norma(j).a))
    print('Colas de medio J',*[float(t.b) for t in tails])
    assert all(b<a(y) for b,y in zip(tails,['.011','.00025','.000032']))
    assert (1+a('.114'))**2*a('3.731')*a('1.748')/(1-D)<a('8.7')
if __name__=='__main__':parametros()
