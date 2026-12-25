"""Integración acotada de la diferencia de las dos raíces recíprocas."""
from base768 import *
from functools import lru_cache
lam=a('.963');gain=a('.323');D=a('.00135')
# Unidades de j Q. Paso de 1/1000 de j Q en la proyección.
radios={1:(1780,1985),2:(1500,1670)}
def radio(j):
    l,h=radios[j]
    return a(l)*escala(j)*Q/1000,a(h)*escala(j)*Q/1000
def norma(j):
    l,h=radio(j)
    return iv.ln(h*(1+rt(1-l*l))/(l*(1+rt(1-h*h))))
def acosh(x):
    return iv.ln(x+rt((x-1)*(x+1)))
def fila(j):
    # Primitiva positiva por debajo del salto, negativa por encima
    l,h=radios[j]; z0=0
    g=[];b=[]
    def ac(i,b):
        return a(0) if i<=b else acosh(a(i)/b)
    P=a(0)
    for i in range(l,h+1000):
        U=ac(i+1,l)-ac(i+1,h)
        v=(U-P)*(2*gain/pi)/norma(j)
        P=U
        if i<h:
            r=1+int(float(v.b)*10**9)
            assert a(r)/10**9>v>0
            g.append(r)
        else:
            r=int(float(-v.b)*10**9)-1
            assert -v>a(r)/10**9>0
            b.append(r)
    return np.array(g,dtype=np.int64),np.array(b,dtype=np.int64)
@lru_cache(None)
def convolucion(j):
    # Dista como máximo 0,49 H del centro. Bins de ancho .005 en H.
    l,h=radios[j]
    g,b=fila(j)
    # Máximo de Psi .506, mínimo en cero de la envolvente inferior.
    # Se usan r inferior y superior a paso .00001
    u=np.arange(100001,dtype=np.int64)
    # Psi=C2 b²-1.55 b³+.9 b⁴, creciente en b
    P=[]
    for alto in (0,1):
        def red(x):return (x+(10**9-1)*alto)//10**9
        x=10**9-((u*u+9*(1-alto))//10)
        w=red(900000000*x)-1550000000
        v=red(w*x)+((1152000000 if j==1 else 1156000000) if alto else (1146000000 if j==1 else 1134000000))
        t=red(red(v*x)*x)
        assert t.min()>=0 and t.max()<=506000005
        P.append(t)
    tab=np.zeros((200,h+500),dtype=np.int64)
    # Incluida la dilatación angular y la variación de s_tau
    idx=np.arange(-500,501,dtype=np.int64)
    for i in range(200):
        um=np.maximum(0,abs(idx)-1)*20000000//(482*(i+1))
        # cota inferior con .478 y .471 menores que .482 por el coseno de la sección
        up=((abs(idx)+1)*20000000+(478 if j==1 else 471)*max(1,i)-1)//((478 if j==1 else 471)*max(1,i)) if i else 100000*np.ones_like(idx)
        pos=(P[1][np.minimum(100000,um)]*(1008 if j==1 else 1022)+999)//1000
        neg=P[0][np.minimum(100000,up)]
        assert max(g.sum(),b.sum())*int(pos.max())<2**62
        a0=np.convolve(g,pos)
        a1=np.convolve(b,neg)
        line=tab[i]
        line[l-500:l-500+len(a0)-1]=a0[:-1]
        line[h-500:]-=a1[:1000]
    return (tab+10**11-1)//10**11
if __name__=='__main__':
 for j in (1,2):
    z=convolucion(j);print('Máximos por grupos de altura, escala',j,z.reshape(10,-1).max(1)/1e7)
    print(z[-1,1200:2600:100]/1e7)
    for x in (.28,.30,.45):
        t=x-[.0184,.151][j-1];l,h=map(float,[b.mid for b in radio(j)])
        print(x,.1122*j*.038**2/(2*float(norma(j).mid))*(1/np.sqrt(t*t-h*h)-1/np.sqrt(t*t-l*l)))
