from fina768 import fina
"""Cortes ecuatoriales. Precios enteros por celda y reparto fraccionario de ambas copias."""
from margenes768 import *
S=10**7
P=10000
I=np.int64
def enc(x):
    z=int(float(x.mid)*S)
    assert (a(z-2)/S<x and x<a(z+2)/S)
    return z-2,z+2
def tabla():
    # Para v>1 se evalúa la integral de Abel por una recurrencia de potencias pares.
    p=[a(1),a('-2.5'),a('3.8'),a('-4.1'),a('1.8')]
    lower=[];upper=[]
    # En [0,1] la única raíz de la derivada interior cae en (.936,.937).
    def tder(z):
        return a('3.75')+z*(-a('14.25')+z*(a('26.90625')-a('17.71875')*z))
    assert tder(a('.936')**2)>0 and tder(a('.937')**2)<0
    assert a('53.8125')**2<4*a('53.15625')*a('14.25')
    top=a(-1)
    for i in range(P):
        h=a([i,i+1])/P
        z=h*h
        assert 2*h*tder(z)<a('1.675')
        g=-1+z*(a('3.75')+z*(-a('7.125')+z*(a('8.96875')-a('4.4296875')*z)))
        top=max(top,g.b)
        x0=int(float(g.a)*S)-2;x1=int(float(g.b)*S)+2
        assert a(x0)/S<g and a(x1)/S>g
        lower.append(x0);upper.append(x1)
    assert top<a('.242')
    assert a('0.1640625')==-1+a('3.75')-a('7.125')+a('8.96875')-a('4.4296875')
    def tail(t):
        h=rt(t*t-1)
        u=iv.atan2(a(1),h)
        k=u;H=u
        val=a(0)
        for j in range(5):
            if j:
                k=((2*j-1)*k-h/t**(2*j))/(2*j)
                H+=k
            val+=2*p[j]*t**(2*j)*(1/h-H)
        return val/pi
    # Tramos de ancho .002, luego la cota en t=3.
    last=enc(a('.1640625'))
    for j in range(1,1001):
        b=enc(tail(1+a(j)/500))
        assert b[0]>0
        lower.extend([b[0]]*20);upper.extend([last[1]]*20)
        last=b
    lower.append(0);upper.append(last[1])
    print('Pico del perfil, cota por intervalos',float(top))
    return np.array(lower,dtype=I),np.array(upper,dtype=I)
def indices(z):
    return np.minimum(3*P,z*P//9630000)
def techo(x,d):
    return (x+d-1)//d
@lru_cache(None)
def angulos(n):
    tab=np.array([enc(iv.cos(pi*i/(2*n))) for i in range(n+1)],dtype=I)
    c0=tab[1:,0,None].clip(min=0)
    c1=tab[:-1,1,None]
    def cosenos(j):
        return np.array([enc(iv.cos(j*pi*(2*i+1)/(4*n)))[0] for i in range(n)],dtype=I)
    p2=cosenos(2);p4=cosenos(4)
    Z=90*S*S-120*np.outer(p2,p2)+30*np.outer(p4,p4)
    assert a('2.45')*pi/2<a('3.85')
    # Cota local de la derivada en la primera variable
    v2=np.array([enc(iv.sin(2*pi*(2*i+1)/(4*n)))[0] for i in range(n)],dtype=I)
    v4=np.array([enc(iv.sin(4*pi*(2*i+1)/(4*n)))[0] for i in range(n)],dtype=I)
    # Los dos extremos de la suma de alturas (0, .0722).
    M=np.outer(v2,p2); W4=np.outer(v4,p4)
    dk=np.maximum(abs(18750*M-9375*W4),abs(18555*M-8070*W4))//(10000*S)+4000
    dk=np.maximum(dk,dk.T)
    # 16*pi²/(32 n²)+16*pi²/(96 n²)<6.59/n²
    K0=techo(Z,128*S)+12+techo(dk*786,1000*n)+techo(660*S,100*n*n)
    assert n>=200
    num=313300*10**10+72200*(np.outer(p2,p2)//10000)-240975*(np.outer(p4,p4)//10000)
    # 15/8 * 1000 / 10^6 = 3/1600
    P0=techo(3*num,1600*10**10)+1
    assert P0.min()>=0 and P0.max()<=1250
    return c0,c1,(K0,P0)
def datos(Z,H,n,dy,tablas,L0=0,zmin=0):
    assert 0<Z<=1000 and 0<H<=1000 and S%dy==0 and dy%100==0
    lower,upper=tablas
    c0,c1,K0=angulos(n)
    def high(a0,a1):
        assert np.all(a0<=a1)
        u=indices(abs(a0));v0=indices(abs(a1))
        q=np.maximum(upper[u],upper[v0])
        q=np.where((u<=9370)&(v0>=9360),2420000,q)
        return np.where(a0>=0,q,np.where(a1<0,-np.minimum(lower[u],lower[v0]),S))
    longitud=6 if L0>=835 else 12
    assert longitud==12 or longitud*38*L0>190000
    y=np.arange(longitud*dy,dtype=I)[None,:]*(S//dy)
    h=y+S//dy
    qz=techo(h*Z*38,1000000)
    t=np.minimum(1900000,techo(38*h*H,1000000))
    gx=c0*(S-techo(505*t*t,1000*S))//S
    zm=int(np.sqrt(max(0,10**6-min(1000,techo(19*H,18))**2)))
    assert zm**2+min(1000,techo(19*H,18))**2<=10**6
    zm=max(zm,zmin)
    bis=1497500*10**6//(10**6+38*Z)
    biu=techo(1500000*10**7,10**7+359*zm)
    dis=1497500*10**7//(10**7-359*zm)
    diu=techo(1500000*10**6,10**6-38*Z)
    # Jensen en la cola de la primera escala, para p0>=2.485.
    J=2*gain*lam*(1-a('2.5')/3+a('3.8')/5-a('4.1')/7+a('1.8')/9)/pi
    assert J>a('.106')
    def ahorro1():
        tab=np.zeros(h.shape,dtype=I)
        def v(x):return 1/rt(x*x-a('1.985')**2)-1/rt(x*x-a('1.780')**2)
        for i in range(249,451):
            q=J*a(L0)*v(a(i)/100)/(2000*norma(1))
            val=int(float(q.a)*S)-1
            assert a(val)/S<q
            tab=np.where((y*L0>=S*2485)&(h*H<=S*10*i)&(tab==0),val,tab)
        return tab
    cargo=ahorro1()
    def lado_fijo(lado,y,h,t,qz,gx):
        qmin=(y*zm*36//1000000)
        cl=(gx-qz).clip(min=0) if lado<=0 else gx+qmin
        cu=c1+qz if lado>=0 else np.maximum(qz,c1-qmin)
        ky=99927*y//100000
        B=1497500*1000000//(1000000+38*Z);C=techo(1500000*1000000,1000000-38*Z)
        assert 1442000<=B<C<=1560000
        zp0=B*(cl+ky)//10**6-y
        zp1=techo(C*(cl+y),10**6)-y
        assert zp0.min()>=0
        zn0=np.minimum(B*(ky-cu),C*(ky-cu))//10**6-y
        zn1=techo(np.maximum(B*(y-cu),C*(y-cu)),10**6)-y
        # C0 k -1 con compensación >= .49631. c = gx + signo * q n_z y cuando gx>=q|n_z|y
        # Error de la compensación <= 1.560*.038*(1-K²) y < .000087 y.
        bueno=gx>=qz
        qlo=496310*y//10**6
        qhi=techo(500087*h,10**6)
        b0,b1,d0,d1=(bis,biu,dis,diu) if lado>0 else ((dis,diu,bis,biu) if lado<0 else (B,C,B,C))
        zp0=np.where(bueno,qlo+b0*gx//10**6,zp0)
        zp1=np.where(bueno,qhi+techo(b1*c1,10**6),zp1)
        zn0=np.where(bueno,qlo-techo(d1*c1,10**6),zn0)
        zn1=np.where(bueno,qhi-d0*gx//10**6,zn1)
        # Comparar L a y bajo manteniendo el coseno transversal constante
        Gn=upper[indices(y)]
        hp=ky+cl-techo(323*(Gn+high(zp0,zp1)),1000)
        hn=ky-cu-techo(323*(Gn+high(zn0,zn1)),1000)
        z0=np.where(bueno,zp1,techo(C*cu+(C-10**6)*h,10**6))
        z1=np.where(bueno,zn1,techo((C-10**6)*h-B*cl,10**6))
        z2=techo(C*cu-(B*99927//100000-10**6)*y,10**6)
        z3=(B*(cl-h))//10**6+h
        extra=cl-h+323*(lower[indices(h)]-high(z3,z2))//1000
        # Uso de la tabla con altura física acotada en una franja
        # Cada entrada se maximiza respecto de la altura y después la proyección.
        def consulta(j):
            assert 0<=L0<H
            a=fina(j)[L0:H].max(0) if L0>=940 else convolucion(j)[L0//5:(H+4)//5].max(0)
            return np.r_[a,0]
        def precio(tab,u,v):
            # Coste máximo en un intervalo de proyección ya orientada.
            # Consulta por bloques de longitud potencia de dos.
            a=np.minimum(len(tab)-1,(2 if L0>=940 else 1)*np.maximum(0,u)*L0//S).astype(np.int32)
            b=np.minimum(len(tab)-1,(2 if L0>=940 else 1)*np.maximum(0,v)*H//S).astype(np.int32)
            assert np.all(a<=b)
            return maximos(tab,a,b)
        p1=consulta(1);p2=consulta(2)
        J1=np.minimum(precio(p1,y,h),np.where(cargo[:,:h.size]>0,-cargo[:,:h.size],S))
        J2=precio(p2,zp0,z0)
        JN=precio(p2,np.where(bueno,zn0,(B*(ky-cu))//10**6-y),z1)
        hp+=np.where(cl>h,(extra-precio(p2,z3,z2)).clip(min=0),0)
        def gastos(lim):
            j0,j1,p1,pl,px=np.repeat(coefs(Z,H,lim),dy//100,axis=0)[:y.size].T
            j=techo(j0*(h-cl).clip(min=0)+j1*h,S)
            j-=np.where(y>=3*S,cl*12//1000,0)
            # Segundo margen central en las dos mitades de la sección condicionada.
            J=slice(None,3*dy)
            l=cl[:,J];u=cu[:,J];T=t[:,J];A=h[:,J]
            sn=np.array([max(0,enc(iv.sin(pi*i/(2*n)))[0]) for i in range(n)],dtype=I)[:,None]
            for b,ab,bb,cc,coef in [(683,702,704,711,312),(854,587,588,809,293)]:
                # sqrt(1-u)>=1-.74u para u<=.87
                v=techo(b*T,100)
                r2=techo(v*v,(S*S-T*T)//S)
                assert r2.max()<=961*S//1000
                segundo=sn*(S-techo(np.where(r2<=87*S//100,74,84)*r2,100))//S
                primero=techo(b*(qz[:,J]+techo(T*T*1007,S*1000)),100)
                t0=ab*segundo-bb*primero
                ahorro=sum((np.minimum(A,(t0+v0)//1000)-l).clip(min=0) for v0 in (cc*l,-(cc+1)*u))
                j[:,J]-=coef*ahorro//20000
            p=techo(p1*h+px*c1,S)+pl
            sn1=np.array([min(S,enc(iv.sin(pi*(i+1)/(2*n)))[1]) for i in range(n)],dtype=I)[:,None]
            p[:,J]-=pl[J]*np.maximum(0,S-sn1)//S
            return j,p
        j,p=gastos(1900)
        pagod=j+p+J2
        pagon=j+JN
        DD=(hp-J1-pagod)*100000//95035
        NN=(hn-J1-pagon).clip(min=0)*100000//95035
        # Sin rampas de coste para N positiva hasta y=1.20. Conservar la cancelación en el contacto.
        NN=np.maximum(NN,np.where(h<=120*S//100,(ky-cu)*59//1000,0))
        return DD,NN
    DD,NN=lado_fijo(0,y,h,t,qz,gx)
    # Cota física antes de reordenar. El cruce de masas grandes usa este valor.
    assert np.all((100*DD>=58*h)|(y*38*L0>1900000*1000000))
    stop=2*dy
    ac=[x[:,:stop] for x in (y,h,t,qz,gx)]
    d1,n1=lado_fijo(1,*ac)
    d2,n2=lado_fijo(-1,*ac)
    def junta(A,U,VV):
        maxdif=0
        for i,j in ((0,dy),(dy,stop)):
            u=np.maximum(U[:,i:j],A[:,i:j])
            v=np.maximum(VV[:,i:j],A[:,i:j])
            # Índices de las dos mitades. Conservar el orden incluso en empates.
            x=np.c_[u,v]
            idx=np.argsort(x,axis=1,kind='stable')
            yord=np.take_along_axis(x,idx,axis=1)
            A[:,i:j]=yord[:,::2]
            w0=np.arange(i+1,j+1,dtype=I)
            # En el empate precede la primera mitad.
            w1=np.where(u<=v,w0,-w0)
            dif=np.take_along_axis(np.c_[w1,-w1],idx,axis=1).cumsum(axis=1)
            assert (dif>=0).all() and (dif[:,-1]==0).all()
            top=dif.max(axis=1)
            maxdif+=int(top.sum())
        assert maxdif<=n*stop*(stop+1)//2
        return techo(57*maxdif,dy*dy*n)
    corrD=junta(NN,n1,n2)
    corrN=junta(DD,d1,d2)
    print('Descuentos por las orientaciones',corrD,corrN,flush=True)
    t=t.copy()
    for i,j in ((0,dy),(dy,stop)):
        t[:,i:j]=t[:,j-1:j]
    DD-=techo(t*(corrD*H),1000000)
    NN=(NN-techo(t*(corrN*H),1000000)).clip(min=0)
    assert DD.min()>0 and NN.min()>=0
    if L0:
        fict=y*38*L0>1900000*1000000
        DD=np.where(fict,12*S,DD);NN=np.where(fict,12*S,NN)
    print('Cotas Z,H, celdas por copia y mínimo D',Z,H,DD.size,DD.min()/S,float((DD/h).min()),flush=True)
    assert DD.min()>6200000 and np.all(100*DD>=58*h)
    # Error al separar ambas orientaciones, con |dK/ds| <= 5/sqrt(3).
    assert (1+eta)*5/rt(a(3))*Q*a('.5')<a('.057')
    # Sesgo de orientación. Filas D, columnas N. A=H físico.
    dcos=c1-c0.T
    amin=L0
    amax=min(1000,techo(19*H,18))
    amax=min(amax,int(np.sqrt(10**6-zmin*zmin))+1)
    assert amax==min(1000,techo(19*H,18)) or amax*amax+zmin**2>=10**6
    if H<=760:
        # Dos tangentes para t+t' según H.
        inc=techo(np.maximum(amin*dcos,amax*dcos),S)+(21 if H<=100 else 70)
        fac=1000000+29*inc
        k,p=K0
        assert fac.min()>970000 and fac.max()<1040000
        K0=techo(k*fac,1000000),techo(p*1029,1000)+techo((730 if H<=100 else 300)*k,S)
    else:
        inc=techo(np.maximum(amin*dcos,amax*dcos),S)+techo(60*Z,1000)
        fac=1000000+29*inc
        assert fac.min()>970000 and fac.max()<1040000
        k,p=K0;K0=techo(k*fac,1000000),techo(p*1029,1000)+techo((15+techo(29*Z,120))*k,S)
    return DD,NN,K0
def reparto(D,N,K0,H,st=108,bins=10000,L=6):
    # La búsqueda propone dos potenciales. Su admisibilidad se comprueba de nuevo.
    n,m=D.shape;dy=m//L
    assert m==dy*L and n<=1050 and dy<=1000 and st<=300 and S%bins==0
    K0,P0=K0
    assert K0.min()>0 and K0.max()<2*S and P0.max()<=2600
    paso=S//bins
    top=12*bins+1
    # Hacia arriba, término de altura de cada extremo de un cruce
    r=np.minimum(190000,np.arange(1,L+1,dtype=I)*H*38)
    X=techo(10000*r*r,1000000**2)
    assert X.max()<=361 and X.min()>=0
    def agrupar(z):
        # Malla adaptada al presupuesto, idéntica para los dos signos.
        indices=z.reshape(n,L,dy)
        pp=np.where(indices<200000,100,np.where(indices<3000000,2000,np.where(indices<20000000,5000,np.where(indices<35000000,25000,100000))))
        if H<=400:pp=np.where(indices<3000000,50,np.minimum(pp,5000))
        top=120000001
        code=(np.arange(n*L,dtype=I).reshape(n,L,1)*top+np.minimum(indices//pp*pp,top-1))
        a0,count=np.unique(code.ravel(),return_counts=True)
        return a0//top,a0%top,count
    gd,vd,cd=agrupar(D);gn,vn,cn=agrupar(N)
    def oferta(F,g,c,gv,vv,comprobar=None):
        k,p=(K0.T,P0.T) if g is gd else (K0,P0)
        mn=int(F.min());h=int(F.max())-mn+1
        assert -4000<=mn and h<=5000
        ids=g*h+(F-mn)
        if comprobar is not None:
            U=np.zeros(n*L*h,dtype=I)
            np.add.at(U,ids,c)
            U=U.reshape(n,L,h)
        else:
            U=np.bincount(ids,weights=c,minlength=n*L*h).astype(I).reshape(n,L,h)
        assert U.min()>=0 and U.sum()==n*m
        b=U.sum(1)
        assert n*m*2*S<2**53
        u=(X@U)
        if comprobar is None:
            f=p.astype(float)
            x=(k.astype(float)@b.astype(float)+f@u.astype(float)).astype(I)
            z=(f@b.astype(float)).astype(I)
        else:
            # Producto entero con vectores contiguos.
            def prod(k,b):return np.ascontiguousarray(k)@np.ascontiguousarray(b.T).T
            x=prod(k,b)+prod(p,u)
            z=prod(p,b)
        # Para cada nivel, sumar clip(st+nivel-F,0,2*st).
        assert (h+4*st)*n*m*3*S<2**63 and 2*st*n*dy*12*S<2**63
        a0=np.pad(np.r_[x,z],((0,0),(2*st,2*st))).cumsum(1).cumsum(1)
        a0=a0[:,2*st:]-a0[:,:-2*st]
        presup=vv*(2*st*n*dy)
        if comprobar is not None:
            idx=np.clip(comprobar-mn+st-1,0,a0.shape[1]-1)
            real=a0[gv//L,idx]+X[gv%L]*a0[n+gv//L,idx]
            real[comprobar<=mn-st]=0
            # Segundo cálculo del coste, separando la parte saturada de la parte lineal.
            # En este paso la posición puede apartarse de los niveles cubiertos.
            assert comprobar.min()>=-4000 and comprobar.max()<=4000
            H0=np.r_[x,z]
            iz=(comprobar-mn-st+1).clip(0,h)
            de=(comprobar-mn+st).clip(0,h)
            def evalua(A):
                P0=np.pad(A.cumsum(1),((0,0),(1,0)))
                def f(j):return P0[gv//L,j]+X[gv%L]*P0[n+gv//L,j]
                return f(iz),f(de)
            izq,der=evalua(H0)
            b0,b1=evalua(H0*np.arange(h,dtype=I))
            assert np.array_equal(real,2*st*izq+(der-izq)*(comprobar-mn+st)-(b1-b0))
            holgura=presup-real
            assert np.all(holgura>=0),(int(holgura.min()),mn,h)
            return int(holgura.min()),int((holgura==0).sum())
        # Índice máximo admisible. Los resultados de búsqueda nunca sustituyen la comprobación.
        e=a0[:n,None,:]+X[None,:,None]*a0[n:,None,:]
        ie=np.r_[0,np.searchsorted(gv,np.arange(1,n*L)),len(gv)]
        V0=np.empty_like(gv)
        for k,zz in enumerate(e.reshape(-1,e.shape[-1])):
            ss=slice(ie[k],ie[k+1])
            V0[ss]=np.searchsorted(zz,presup[ss],side='right')
        return np.minimum(V0+mn-st,5*st)
    F0=np.zeros_like(gd)
    for it in range(34):
        G0=oferta(F0,gd,cd,gn,vn)
        nextF=oferta(G0,gn,cn,gd,vd)
        if np.all(nextF>=F0):
            assert np.all((np.diff(gd)!=0)|(np.diff(F0)>=0))
            assert np.all((np.diff(gn)!=0)|(np.diff(G0)>=0))
            h1=oferta(F0,gd,cd,gn,vn,G0)
            h2=oferta(G0,gn,cn,gd,vd,F0)
            assert h2[0]>0  # Estricta en D para la parada de la moneda.
            print('Reparto válido, pasos, grupos y holguras enteras N y D',it+1,len(gd),len(gn),h1,h2,flush=True)
            return it+1
        if it%10==9:
            k=(nextF-F0).argmin()
            print('Búsqueda',it+1,int((nextF-F0)[k]),int(gd[k]),int(vd[k]),flush=True)
        F0=nextF
    raise AssertionError('No hay reparto verificado')
def maximos(T,l,h):
    n=len(T)
    L=[T]
    for i in range(13):
        s=2**i
        L.append(np.maximum(L[-1],np.r_[L[-1][s:],np.zeros(min(n,s),dtype=int)]))
    M=np.asarray(L);C=np.array([(k+1).bit_length()-1 for k in range(n)])
    k=C[h-l];left=h+1-(1<<k)
    return np.maximum(M[k,l],M[k,left])

def plan():
    from math import isqrt
    from pathlib import Path
    cajas=[tuple(map(int,s.split())) for s in (Path(__file__).resolve().parent/'plan768.txt').read_text().splitlines()]
    for lo,hi,zm,z,n,dy,st in cajas:
        assert 0<=lo<hi<=1000 and 0<=zm<z<=1000
        assert 200<=n<=1050 and dy in (500,1000) and 0<st<=300
    for i in range(1000):
        m=isqrt(max(0,18**2*1000**2-(19*(i+1))**2))//18
        techoZ=isqrt(1000000-i*i-1)+1
        for a0,b in sorted((l,h) for lo,hi,l,h,*_ in cajas if lo<=i<hi):
            assert a0<=m,(i,a0,m)
            m=max(m,b)
        assert m>=techoZ,(i,m,techoZ)
    return cajas

def caso(u,low,hi,zmin,Z,vv,dd0,st):
    assert 0<=zmin<Z<=1000
    print('Caja',low,hi,zmin,Z,vv,dd0,st,flush=True)
    dd,nn,k0=datos(Z,hi,vv,dd0,u,low,zmin)
    reparto(dd,nn,k0,hi,st=st,L=6 if low>=835 else 12)
def pruebas(casos):
    u=tabla()
    for par in casos:caso(u,*par)
def ejecutar():
    import sys
    if not __debug__:raise RuntimeError('Se requieren aserciones.')
    if len(sys.argv)>1:
        l=[tuple(map(int,s.split(','))) for s in sys.argv[1:]]
        pruebas(l)
    else:pruebas(plan())
if __name__=='__main__':ejecutar()
