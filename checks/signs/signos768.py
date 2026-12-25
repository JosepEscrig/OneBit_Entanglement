"""Cotas de signo para la prolongación .036 a .038."""
from ecuador768 import *
Vsup=V
def tasa(t,V0):
    return (W*central(t,r,d,m)+V0*(central(t,a(1),a(0),5)+2*central(t,c,s,5)))/(2*t)
def arco():
    assert K<rt(1-Q**2)
    assert radio(1)[0]>(a('1.25')+a('.485'))*Q
    assert radio(2)[0]>2*(a('1.015')+a('.482'))*Q
    assert K-Q>a('.95919') and Q<a('.04')
    assert a('.940')*c-a('.175')*s>a('.120')>Q/K
    assert a('.940')*v-a('.175')*w>a('.65')
    assert a('.175')/a('.94')<s/(1+c) and a('.175')/a('.94')<iv.sin(pi/10)/iv.cos(pi/10)
    assert (s+1/(5*c-s))/c<a('8.54') and (d+1/(m*r-d))/r<a('8.54')
    assert a('.1')*a('8.54')<rt(1-a('.1')**2)
    k=a(1)
    for i in range(20):
        q1=a(361+i)/10000
        v0=V
        mx=1-3*gain*a('1.675')/(2*lam*(1-q1))-tasa(q1*a('1.25'),v0)/K
        assert mx>a('.06061')
        k=min(k,mx.a)
    print('Pendiente neta hasta y=1.25',float(k))
    assert tasa(a('.10'),Vsup)/K<a('.117')
    for i in range(1000,3000):
        l=a(i)/10000;h=a(i+1)/10000;t=a([l.a,h.b])
        # Máximo de los casquetes, incluido Y
        def cap(x,b):
            if t.b<c*x-s*b:return a(0)
            g=rt(1-t*t)
            return max(a(0),((arc((s*t+b)/(c*g))-arc(max(((x-c*t)/(s*g)).a,((s*t-b)/(c*g)).a)))/pi).b)
        j=(W*central(t,r,d,m)+Vsup*(central(t,a(1),a(0),5)+2*central(t,c,s,5)+10*cap(a('.94'),a('.175'))))/(2*l)
        assert j<a('.30'),(i,j)
    assert (W+5*Vsup)/2<a('.30')*a('.30')
def casquetes_anteriores():
    # Intervalos donde la comparación de un intervalo con cero no decide.
    # Los demás dan coste cero o una cota superior positiva sin ambigüedad.
    z=v*Q/(K*c)
    assert z<a('.100')
    assert (w+1/(m5*v-w))*a('.143')<v*rt(1-a('.143')**2)
    resto=(a('.124')-a('.100'))*(1/(m5*v-w)+1/(m5*v+w))/(pi*v)
    assert resto>5*a('.00035')
    def revisar(l,h):
        t=a([l,h])/n
        if t.b<c*x-s*b:
            return 0
        g=rt(1-t*t)
        d1=(x-c*t)/(s*g);d2=(s*t-b)/(c*g)
        bajo=max(d1.a,d2.a)
        if bajo>=1:
            return 0
        tope=arc((s*t+b)/(c*g))
        if tope.a>arc(max(d1.b,d2.b)).b:
            return 0
        if h-l>1:
            i=(l+h)//2
            return revisar(l,i)+revisar(i,h)
        z=(tope-arc(bajo))/pi
        if z.a>0 or z.b<=0:
            return 0
        assert 1000*l>=124*n and 1000*h<=143*n and z.b<a('.00035'),(l,h,z)
        return 1
    total=0
    for x,b in [(a('.953'),a('.16')),(a('.950'),a('.166')),(a('.950'),a('.165')),(a('.94'),a('.175'))]:
        for n in [10000,20000]:
            total+=revisar(0,72*n//100)
    print('Celdas iniciales de casquete cubiertas por los dos vértices negativos',total)
def coste(j):
    t=convolucion(j)
    # valor superior para 0<=E<=1 y proyección w<=i/1000
    out=np.zeros(3100,dtype='int64')
    for i,z in enumerate(t):
        out=np.maximum(out,np.maximum.accumulate(z)[np.minimum(len(z)-1,np.arange(3100)*(i+1)//200)])
    # puede haber proyecciones donde se usa cero
    return out.clip(min=0)
def prueba():
    casquetes_anteriores()
    arco()
    g0,g1=tabla()
    c1=coste(1);c2=coste(2)
    assert c1.max()<3800000 and c2.max()<3900000
    assert convolucion(1).max()<3800000 and convolucion(2).max()<3900000
    print('Cargos máximos de las rampas',convolucion(1).max()/S,convolucion(2).max()/S)
    # u>=0 sin rampa 1 y con rampa 2
    assert a('1.015')/a('1.563')*a('.883') > a('.390')+a('.484')/3
    # y>=1.25 con segunda rampa positiva, o con segunda proyección >=0
    assert a('1.25')/a('1.563')*a('.883')>a('.380')+a('.484')/3
    assert a('2.265')/a('1.563')*a('.883')>a('.770')+a('.484')/3
    # y>=2.5 basta el coste global gracias al signo de la primera proyección
    assert (K-Q-a('.30'))*a('2.5')-1>a('1.242')/3
    # si la segunda proyección es positiva
    assert (K-Q-a('.30'))*3-1>a('.770')+a('.484')/3
    assert a('2.5')*(1/a('1.563')-a('.30'))>a('.380')+a('.484')/3
    assert a('3.515')/a('1.563')-a('.30')*a('2.5')>a('.770')+a('.484')/3
    assert (K-Q-a('.30'))*3-1>a('.380')+a('1.242')/3
    def low(x,y):
        assert x.min()>=0 and (y>=x).all()
        return np.minimum(g0[np.minimum(30000,x*10000//963)],g0[np.minimum(30000,y*10000//963)])
    def high(x,y):
        i=np.minimum(30000,x*10000//963);k=np.minimum(30000,y*10000//963)
        return np.where((i<=9370)&(k>=9360),2420000,np.maximum(g1[i],g1[k]))
    y=np.arange(1250,3000,dtype=np.int64)[:,None]
    mmin=10*S
    for i in range(0,2200,100):
        U=np.arange(i,i+100,dtype=np.int64)[None,:]
        w0=np.maximum(0,y-(1563*(U+1)+999)//1000)
        w1=np.maximum(0,(y+1)-1439*U//1000)
        ok=((U+1)*100000>=95919*y-100000000)&(w1>0)
        base=U*10000-(323*(high(y,y+1)-low(w0,w1))+999)//1000-c1[y+1]
        net=base-np.where(y<2500,1170*(U+1),3000*(y+1))
        if ok.any():mmin=min(mmin,net[ok].min())
    print('Segunda proyección negativa con u positivo',mmin/S)
    assert mmin>1000000
    # u<0, segunda proyección en valor absoluto w. v=-u.
    assert 1/(K-Q)<a('1.043')
    assert 1/(K-Q)<a('1.563')
    y=np.arange(1043,dtype=np.int64)[:,None]
    v0=np.arange(1002,dtype=np.int64)[None,:]
    w0=y+1439*v0//1000
    w1=y+1+(1563*(v0+1)+999)//1000
    assert 1/rt(K*K-Q*Q)+a(".563")*a(".020")<a("1.015")
    # E0*w <= 1/sqrt(K²-Q²) + .563*v
    ok=(v0>=20)&(w1>=1015)&(v0*100000<=100000000-95919*y)
    net=v0*10000+323*(low(y,y+1)-high(w0,w1))//1000-c2[w1]
    print('Lado negativo del contacto',net[ok].min()/S)
    assert net[ok].min()>189900
if __name__=='__main__':prueba()
