"""Cotas uniformes continuas para los marcos, la rampa y la banda exterior."""
from proyeccion768 import *
from functools import lru_cache
U=10**7
def arriba(x):
    k=int(float(x.b)*U)+2
    assert x<a(k)/U
    return k
@lru_cache(None)
def tasas():
    # Mayorantes acumulados de j/(2t) y de su parte de casquete.
    out=[(0,0)]
    pk=pg=0
    for i in range(1900):
        l=a(i)/10000;h=a(i+1)/10000
        if i<550:
            cap=a(0);g=a('.069')
        else:
            t=a([l.a,h.b])
            cap=4*V*capplus(t)/l
            g=cap+(W*central(t,r,d,m)+V*(central(t,a(1),a(0),m5)+2*central(t,c,s,m5)))/(2*l)
        pk=max(pk,arriba(cap));pg=max(pg,arriba(g))
        out.append((pk,pg))
    print('Tasa de casquete y total, partes por diez millones',pk,pg,flush=True)
    assert pg<=1500000
    return np.array(out,dtype=np.int64)
def tasa_central(t):
    def val(v,b,m):

        return central(t,v,b,m)/t
    return (W*val(r,d,m)+V*(val(a(1),a(0),m5)+2*val(c,s,m5)))/2
@lru_cache(None)
def coefs(Z,H,lim=1900):
    # Divisiones de .01 en y. La última columna cobra también el casquete.
    q=a(Z)/1000;h=a(H)/1000;tab=tasas()
    out=[]
    for i in range(1,1201):
        y=a(i)/100
        idx=min(lim,(38*H*i+9999)//10000)
        t=a(idx)/10000
        z0=arriba(tasa_central(t)) if i<=300 else 0
        z1=tab[idx,int(i>300)]
        pt=pl=px=a(0)
        for b,g,w0 in ((m,e,W),(m5,E,V)):
            den=(1-Q*q/K)*rt(1-t*t)
            k=b+g*Q*q/K
            z=(k*t+(1+g)*min(Q*h,t/(y-a('.01')) if i>1 else Q*h)/K)/den
            if i<=300:
                assert z<a('.998')
            # Cuando el redondeo de t hace crecer z se conserva la secante superior.
            z0p=(k*t+min(Q*h,t/(y-a('.01')) if i>1 else Q*h)/K)/den
            ratio=pi/2 if not z0p<1 else asin(z0p)/z0p
            p=2*w0*ratio/(pi*den)
            pt+=p*k;pl+=p/K
            if not z<a(".998"):
                p0=2*w0*(pi/2 if not z<1 else asin(z)/z)/(pi*den)
                pt+=(p0-p)*k;pl+=(p0-p)/K;px+=p0*g/K
                continue
            if z0p>=1: slope=pi/2
            elif z>=1:slope=(pi/2-asin(z0p))/(1-z0p)
            else:slope=(asin(z)-asin(z0p))/(z-z0p)
            px+=2*w0*slope*g/(K*pi*den)
        out.append([z0,z1,arriba(pt),arriba(pl),arriba(px)])
    return np.array(out,dtype=np.int64)


def signos():
    assert tasa_central(a('.055'))<a('.069')
    assert tasa_central(a('.070'))<a('.090')
    ar=tasas()
    assert ar[-1,1]<1250000 and ar[1400,1]<940000 and ar[900,1]<710000
    assert u*c-beta*s>a('.135')>Q/K and u*v-beta*w>a('.67')
    assert c*rt(1-a('.23')**2)>a('.23') and r>c
    assert W/(2*pi*r*(m*r+d))+V/pi*(1/m5+1/(c*(m5*c+s)))>a('.012')
    for vv,ss,mm,ww,top,ab,bb,cc,factor in [(r,d,m,W/2,683,702,704,711,312),(c,s,m5,V,854,587,588,809,293)]:
        assert (ss+1/(mm*vv-ss))/vv<a(top)/100
        assert ww*(1/(mm*vv-ss)+1/(mm*vv+ss))/(pi*vv)>a(factor)/10000
        assert a(ab)/1000<2*ss*vv<a(bb)/1000 and a(cc)/1000<ss**2-vv**2<a(cc+1)/1000
    assert 1/rt(1-a('.114')**2)<a('1.007')
    assert 1/(1+rt(1-a('.19')**2))<a('.505')
    B=a('1.560');z=a('1.442')
    assert 1/(K-Q)<a('1.041')
    assert lam/(2*rt(1-D))<a('.482')
    assert asin(2*lam*Q)/(4*Q)<a('.482')
    assert a('1.4975')*K-1-a('.000087')>a('.49631')
    assert B*Q*(1-K*K)<a('.000087')
    w0=Q/rt(1-Q*Q)
    assert rt(1-w0**2)+rt(1-4*w0**2)/2>a('1.4975')
    assert a('1.4975')/(1+Q)>z and a('1.5')/(1-Q)<B
    def anchura(x,z):
        return 1/(rt(1-x*x)*rt(1-z)*rt(1-z/(2*(1-x*x)))*(1-z)**2)
    assert anchura(a('.228'),D)<a('1.04')
    for j,ss,xp,xn,down,up in [(1,'.00034','.095','.114','.478','1.008'),(2,'.00135','.165','.203','.471','1.022')]:
        L,S=radio(j)
        assert S+a('.50')*j*Q<a(xp) and S+a('.99')*j*Q<a(xn)
        assert anchura(a(xp),a(ss))<a(up)
        # Errores de la segunda derivada en la base §3.3.
        d0=a(ss); t2=(j*lam*Q)**2
        assert (1-rt(1-t2))/2<d0
        var=a('24.6')*d0/(4*(1-d0))
        errp=var+t2*a('2.5')*(a('.5')+1/(4*rt(1-d0)))
        errn=var+a('7.6')*(1-rt(1-d0)*(1-2*d0)**2)+t2**2/(64*(1-d0)**a('1.5'))
        assert errp<a('.00461' if j==1 else '.01836')
        assert errn<a('.01372' if j==1 else '.05441')
        assert a('1.15')+errp/4<a('1.152' if j==1 else '1.156')
        assert a('1.15')-errn/4>a('1.146' if j==1 else '1.134')
        assert a(down)/rt(1-a(xn)**2)<lam/2
        assert 2*gain/(pi*norma(j))*a('1.04')*a('.506')*acosh(S/L)<a('.50')
        assert a('.1122')*j*Q**2/(2*norma(j)*rt((a('.19')-a('.49')*j*Q)**2-S*S))<a('.018')
        assert int(convolucion(j).max())<[3600000,3720000][j-1]
    assert a('.19')+a('.49')*2*Q<a('.228')
    assert (a('.42')-eta)*(1-R)>max(a('.25')+Q+2*gain*Q+a('.04')+V,2*(Q+2*gain*Q+a('.04')))
    assert 2*a('.50')*Q<a('.04') and a('.018')<a('.50')*Q
    assert tasa_central(a('.0456'))<a('.0632')
    assert 1-gain*a('1.675')*B/lam>a('.1235')
    assert a('.1235')-a('.0632')/K>a('.059')
    L1,S1=radio(1);L2,S2=radio(2)
    assert a('1.20')<L1/Q-a('.485')
    assert (B-1)*a('1.20')<L2/(2*Q)-a('.485')
    assert m5*beta+Q/(K*c)<u
    # Las dos secantes de retención cubren el término en seno sin recargo.
    # Los extremos usados aquí dominan también los de las rondas 764–767.
    for b,g in [(m,e),(m5,E)]:
        assert b>3 and g>1
        assert ((b+g*Q/K)*3*Q+(1+g)*Q/K)/((1-Q/K)*rt(1-9*Q**2))<a('.998')
    assert a('.106')*(1-rt(1-a('.0456')**2))<a('.001')
    assert 1-rt(1-a('.19')**2)<a('.019')
    assert a('.114')*a('8.54')<rt(1-a('.114')**2)
    assert rt(1-a('.87'))>1-a('.74')*a('.87')
    assert rt(1-a('.961'))>1-a('.84')*a('.961')
    # Desde y=12 la anchura de la rampa es a lo sumo .482t/12 por escala.
    assert (z*K-1-a('.482')/12)*a('.16')>S2/2
    assert (1-a('.482')/12)*a('.09')>S1
    assert (z*K-1)*a('.31')-z*Q>S2/2+a('.482')*Q
    def cola(t):
        y=t/Q;v=z*(K*y-1)-y
        assert v>1
        return lam**3*gain*Q*a('.165')*(1/y**3+1/v**3)
    assert cola(a('.31'))<a('.000185')
    for t,e0 in [('.30','.0041'),('.45','.00023')]:
        g=cola(a(t))
        for j,dev in [(1,'.0184'),(2,'.151')]:
            L,S=radio(j)
            x=a(t)-a(dev)
            assert x>S
            g+=a('.1122')*j*Q**2/(2*norma(j))*(1/rt(x*x-S*S)-1/rt(x*x-L*L))
        print('Cola conjunta desde',t,float(g.b))
        assert g<a(e0)
def exterior():
    assert a('1.442')*((K-Q)*12-1)-12>3
    tail=gain*a('.165')*(1/a(12)**3+1/a(3)**3)
    assert (K-Q-a('.125')-(1+a('.372')+tail)/12)/(1-R)>a('.751')
    assert (K-Q-a('.071')-(1+a('.360')+a('.372')+tail)/12)/(1-R)>a('.751')
    def pk(t):return 1-a(10)/7*((3*t**2-1)/2)*((t**2-1)/2)+a(3)/7*((35*t**4-30*t*t+3)/8)*((7*t**4-10*t*t+3)/8)
    def estim(t):
        den=(1-Q/K)*rt(1-t*t)
        P=J=a(0)
        for b,g,w0 in [(m,e,W),(m5,E,V)]:
            z=(b+1/(12*K))*t/den
            if z<a('.992'):
                P+=2*w0*asin(z)/(pi*t)
                J+=2*w0*g*(pi/2-asin(z))/(pi*K*den*(1-z))
            else:P+=w0/t
        assert J<a('.83')
        return P
    assert (K-a('.071')-estim(a('.090'))-(a('.360')+a('.372')+tail)/12)/(1-R)>a('.751')
    assert (K-a('.094')-estim(a('.14'))-(a('.372')+tail)/12)/(1-R)>a('.751')
    assert a('.17')*a('.036')>eta*(1-R)*a('.19')*a('.729')
    gg=1
    for i in range(1900):
        l=a(i)/10000;h=a(i+1)/10000;t=a([l.a,h.b])
        assert pk(t)<a('.729') and a('.729')*(1+eta)<a('.751')
        if i>=1400:
            j=(W*central(t,r,d,m)+V*(central(t,a(1),a(0),m5)+2*central(t,c,s,m5)+8*capplus(t))).b/(2*l)
            gap=(K-j-estim(h)*h/l-(tail+(a(".372") if i<1600 else 0))/12)/(1-R)-pk(t)
            assert gap>0,(i,gap)
            gg=min(gg,gap.a)
    print('Margen en D para y >= 12 y t >= .14, por unidad de t',float(gg))
    # Cota angular y promedio frente al sector opuesto
    assert a(15)/8*4*rt(3)**3/16<a('2.45')
    assert a('.0722')**3/16<a('.000024')
    assert a('.25')+a('.0722')*7/8+a('.000024')<a('.3133')
    assert (a('2.45')+a('.0722')*a(15)/8*(2*a('.0722')+4*a('.240975')))*pi/4+16*pi*pi/(96*200)<a('2.07')
if __name__=='__main__':
    signos();exterior()
    print('Signos, proyección y franjas restantes comprobados')
