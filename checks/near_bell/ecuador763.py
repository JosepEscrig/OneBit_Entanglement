"""Cortes ecuatoriales. Precios enteros por celda y reparto fraccionario de ambas copias."""
from margenes763 import *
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
    return np.minimum(3*P,z*P//9720000)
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
def datos(Z,H,n,dy,tablas,L0=0):
    assert 0<Z<=1000 and 0<H<=1000 and S%dy==0 and dy%100==0
    lower,upper=tablas
    c0,c1,K0=angulos(n)
    def high(a0,a1):
        assert np.all(a0<=a1)
        u=indices(abs(a0));v0=indices(abs(a1))
        q=np.maximum(upper[u],upper[v0])
        q=np.where((u<=9370)&(v0>=9360),2420000,q)
        return np.where(a0>=0,q,np.where(a1<0,-np.minimum(lower[u],lower[v0]),S))
    y=np.arange(12*dy,dtype=I)[None,:]*(S//dy)
    h=y+S//dy
    qz=techo(h*Z*28,1000000)
    t=np.minimum(1900000,techo(28*h*H,1000000))
    gx=c0*(S-techo(505*t*t,1000*S))//S
    cl=(gx-qz).clip(min=0)
    cu=c1+qz
    ky=99960*y//100000
    B=1498700*1000000//(1000000+28*Z);C=techo(1500000*1000000,1000000-28*Z)
    assert 1457000<=B<C<=1544000
    zp0=B*(cl+ky)//10**6-y
    zp1=techo(C*(cl+y),10**6)-y
    assert zp0.min()>=0
    zn0=np.minimum(B*(ky-cu),C*(ky-cu))//10**6-y
    zn1=techo(np.maximum(B*(y-cu),C*(y-cu)),10**6)-y
    # J k -1 >= .49806. c = gx + signo * q n_z y cuando gx>=q|n_z|y
    # Error de la compensación <= 1.544*.028*(1-K²) y < .000035 y.
    bueno=gx>=qz
    qlo=498060*y//10**6
    qhi=techo(500035*h,10**6)
    zp0=np.where(bueno,qlo+B*gx//10**6,zp0)
    zp1=np.where(bueno,qhi+techo(C*c1,10**6),zp1)
    zn0=np.where(bueno,qlo-techo(C*c1,10**6),zn0)
    zn1=np.where(bueno,qhi-B*gx//10**6,zn1)
    # Comparar L a y bajo manteniendo el coseno transversal constante
    Gn=upper[indices(y)]
    hp=ky+cl-techo((Gn+high(zp0,zp1)),3)
    hn=ky-cu-techo((Gn+high(zn0,zn1)),3)
    z0=np.where(bueno,zp1,techo(C*cu+(C-10**6)*h,10**6))
    z1=np.where(bueno,zn1,techo((C-10**6)*h-B*cl,10**6))
    z2=techo(C*cu-(B*99960//100000-10**6)*y,10**6)
    z3=(B*(cl-h))//10**6+h
    extra=cl-h+(lower[indices(h)]-high(z3,z2))//3
    # Uso de la tabla con altura física acotada en una franja
    # Cada entrada se maximiza respecto de la altura y después la proyección.
    def consulta(j):
        assert H%5==0 and L0%5==0 and 0<=L0<H
        a=convolucion(j)[L0//5:H//5].max(0)
        return np.r_[a,0]
    def precio(tab,u,v):
        # Coste máximo en un intervalo de proyección ya orientada.
        # Consulta por bloques de longitud potencia de dos.
        a=np.minimum(len(tab)-1,np.maximum(0,u)*L0//S).astype(np.int32)
        b=np.minimum(len(tab)-1,np.maximum(0,v)*H//S).astype(np.int32)
        assert np.all(a<=b)
        return maximos(tab,a,b)
    p1=consulta(1);p2=consulta(2)
    J1=precio(p1,y,h)
    J2=precio(p2,zp0,z0)
    JN=precio(p2,np.where(bueno,zn0,(B*(ky-cu))//10**6-y),z1)
    hp+=np.where(cl>h,(extra-precio(p2,z3,z2)).clip(min=0),0)
    def gastos(lim):
        j0,j1,p1,pl,px=np.repeat(coefs(Z,H,lim),dy//100,axis=0).T
        j=techo(j0*(h-cl).clip(min=0)+j1*h,S)
        j-=np.where(y>=3*S,cl*13//1000,0)
        # Segundo margen central en las dos mitades de la sección condicionada.
        J=slice(None,3*dy)
        l=cl[:,J];u=cu[:,J];T=t[:,J];A=h[:,J]
        sn=np.array([max(0,enc(iv.sin(pi*i/(2*n)))[0]) for i in range(n)],dtype=I)[:,None]
        for b,ab,bb,cc,coef in [(683,702,704,711,243),(854,587,588,809,406)]:
            # sqrt(1-u)>=1-.60u para u<=.53
            v=techo(b*T,100)
            r2=techo(v*v,(S*S-T*T)//S)
            assert r2.max()<=53*S//100
            segundo=sn*(S-techo(60*r2,100))//S
            primero=techo(b*(qz[:,J]+techo(T*T*1005,S*1000)),100)
            t0=ab*segundo-bb*primero
            ahorro=sum((np.minimum(A,(t0+v0)//1000)-l).clip(min=0) for v0 in (cc*l,-(cc+1)*u))
            j[:,J]-=coef*ahorro//20000
        p=techo(p1*h+px*c1,S)+pl
        sn1=np.array([min(S,enc(iv.sin(pi*(i+1)/(2*n)))[1]) for i in range(n)],dtype=I)[:,None]
        p[:,J]-=pl[J]*np.maximum(0,95*S//100-sn1)//S
        return j,p
    j,p=gastos(1900)
    pagod=j+p+J2
    pagon=j+JN
    DD=(hp-J1-pagod)*10000//9529
    NN=(hn-J1-pagon).clip(min=0)*10000//9529
    # Sin rampas hasta y=1.50. Conservar la cancelación en el contacto.
    NN=np.maximum(NN,np.where(h<=15*S//10,(ky-cu)*35//1000,0))
    assert DD.min()>0 and NN.min()>=0
    if L0:
        fict=y*28*L0>1900000*1000000
        DD=np.where(fict,12*S,DD);NN=np.where(fict,12*S,NN)
    print('Cotas Z,H, celdas por copia y mínimo D',Z,H,DD.size,DD.min()/S,flush=True)
    return DD,NN,K0
def reparto(D,N,K0,H,st=108,bins=10000):
    # La búsqueda propone dos potenciales. Su admisibilidad se comprueba de nuevo.
    n,m=D.shape;dy=m//12;L=12
    assert m==dy*L and n<=1050 and dy<=1000 and st<=300 and S%bins==0
    K0,P0=K0
    assert K0.min()>=0 and K0.max()<2*S
    paso=S//bins
    top=12*bins+1
    # Hacia arriba, término de altura de cada extremo de un cruce
    r=np.minimum(190000,np.arange(1,13,dtype=I)*H*28)
    X=techo(10000*r*r,1000000**2)
    assert X.max()<=361 and X.min()>=0
    def agrupar(z):
        code=(np.arange(n*L,dtype=I).reshape(n,L,1)*top+np.minimum(z.reshape(n,L,dy)//paso,top-1))
        a0,count=np.unique(code.ravel(),return_counts=True)
        return a0//top,a0%top*paso,count
    gd,vd,cd=agrupar(D);gn,vn,cn=agrupar(N)
    def oferta(F,g,c,gv,vv,comprobar=None):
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
            f=P0.astype(float)
            x=(K0.astype(float)@b.astype(float)+f@u.astype(float)).astype(I)
            z=(f@b.astype(float)).astype(I)
        else:
            x=K0@b+P0@u
            z=P0@b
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
    for it in range(57):
        G0=oferta(F0,gd,cd,gn,vn)
        nextF=oferta(G0,gn,cn,gd,vd)
        if np.all(nextF>=F0):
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
    for i in range(12):
        s=2**i
        L.append(np.maximum(L[-1],np.r_[L[-1][s:],np.zeros(min(n,s),dtype=int)]))
    M=np.asarray(L);C=np.array([(k+1).bit_length()-1 for k in range(n)])
    k=C[h-l];left=h+1-(1<<k)
    return np.maximum(M[k,l],M[k,left])

def verificar():
    u=tabla()
    for low,hi in [(0,500),(500,700),(700,800),(800,860),(860,900),(900,925),(925,940),(940,955),(955,970),(970,980),(980,1000)]:
        Z=int(np.ceil(np.sqrt(1000**2-low**2)))
        assert Z*Z+low*low>=1000**2
        dd,nn,k0=datos(Z,hi,400,400,u,low)
        reparto(dd,nn,k0,hi,st=110,bins=2500)
if __name__=='__main__':verificar()
