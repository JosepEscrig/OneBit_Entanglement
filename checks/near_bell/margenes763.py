"""Cotas uniformes continuas para los marcos, la rampa y la banda exterior."""
from geometria763 import *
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
            cap=a(0);g=a('.075')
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
        idx=min(lim,(28*H*i+9999)//10000)
        t=a(idx)/10000
        z0=arriba(tasa_central(t)) if i<=300 else 0
        z1=tab[idx,int(i>300)]
        pt=pl=px=a(0)
        for b,g,w0 in ((m,e,W),(m5,E,V)):
            den=(1-Q*q/K)*rt(1-t*t)
            k=b+g*Q*q/K
            z=(k*t+(1+g)*min(Q*h,t/(y-a('.01')) if i>1 else Q*h)/K)/den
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
    assert tasa_central(a('.055'))<a('.075')
    assert tasa_central(a('.070'))<a('.081')
    ar=tasas()
    assert ar[-1,1]<1360000 and ar[1400,1]<1020000 and ar[800,1]<760000
    assert u*c-beta*s>a('.142')>Q/K and u*v-beta*w>a('.67')
    assert c*rt(1-a('.19')**2)>a('.19') and r>c
    assert W/(2*pi*r*(m*r+d))+V/pi*(1/m5+1/(c*(m5*c+s)))>a('.013')
    for vv,ss,mm,ww,top,ab,bb,cc,factor in [(r,d,m,W/2,683,702,704,711,243),(c,s,m5,V,854,587,588,809,406)]:
        assert (ss+1/(mm*vv-ss))/vv<a(top)/100
        assert ww*(1/(mm*vv-ss)+1/(mm*vv+ss))/(pi*vv)>a(factor)/10000
        assert a(ab)/1000<2*ss*vv<a(bb)/1000 and a(cc)/1000<ss**2-vv**2<a(cc+1)/1000
    assert 1/rt(1-a('.084')**2)<a('1.005')
    assert 1/(1+rt(1-a('.19')**2))<a('.505')
    B=a('1.544');z=a('1.457')
    assert 1/(K-Q)<a('1.030')
    assert lam/(2*rt(1-D))<a('.487')
    assert a('.10416')+a('.50')*2*Q<a('.1323')
    assert a('.1323')+a('.49')*2*Q<a('.16')
    assert a('1.4987')*K-1-a('.000035')>a('.498060')
    assert B*Q*(1-K*K)<a('.000035')
    for xx,mx in [('.16','1.017'),('.21','1.035')]:
        # Mayorar la amplitud por el denominador mínimo de la sección.
        x=a(xx)
        assert 1/(rt(1-x*x)*rt(1-D)*rt(1-D/(2*(1-x*x))))<a(mx)
    assert a('1.017')/(1-D)**2<a('1.021') and a('1.035')/(1-D)**2<a('1.04')
    assert a('.478')/rt(1-a('.16')**2)<lam/2
    for j in (1,2):
        L,S=radio(j)
        assert 2*gain/(pi*norma(j))*a('1.04')*a('.503')*acosh(S/L)<a('.56')
        assert a('.1122')*j*Q**2/(2*norma(j)*rt((a('.18')-a('.49')*j*Q)**2-S*S))<a('.01')
        assert int(convolucion(j).max())<[4360000,4020000][j-1]
    assert int((convolucion(2).max(1)*np.arange(1,201)).max())<3100000*200
    def fee(j,n):
        return a(int(max(arr[:n*(i+1)//200+1].max() for i,arr in enumerate(convolucion(j)))))/U
    def G(x):
        t=x*x
        return -1+t*(a('3.75')+t*(-a('7.125')+t*(a('8.96875')-a('4.4296875')*t)))
    assert a('.41')*(1-R)>max(a('.23')+Q+2*gain*Q+a('.04')+V,2*(Q+2*gain*Q+a('.04')))
    assert G(a('.47'))>a('-.55')
    assert a('1.20')-a('.47')*B>a('.47')
    for l,h,vv,price in [('1.20',1300,'.33','.043'),('1.30',1400,'.52','.151'),('1.40',1544,'.71','.28')]:
        assert (a(l)-a('1.030'))/(B-a('1.030'))>a(vv)
        assert fee(2,h)<a(price)
        assert a('.47' if h==1300 else vv)>gain*(1+a('.165')/a(l)**3)+a(price)
    assert a('.33')>gain*(a('.55')+a('.165')/a('1.20')**3)+a('.043')
    y=a('.07')/Q
    assert 1-a('.136')*y/((K-Q)*y-1)>a('.76')
    assert a('.76')*((K-Q)*y-1)>gain*(1+a('.165')/y**3)+a('.436')
    assert a('.76')*a('1.20')/B>gain*(a('.242')+a('.165')/a('1.20')**3)+a('.402')
    assert a('.76')*a('2.77')/B>gain*a('.484')+a('.402')+a('.436')
    for y0,top,price in [('1.57',1690,'.065'),('1.69',1810,'.207'),('1.81',1930,'.303'),('1.93',0,'.436')]:
        if top:assert fee(1,top)<a(price)
        assert (1-a('.084')/K)*((K-Q)*a(y0)-1)>gain*(1+a('.165')/a(y0)**3)+a(price)
    assert m5*beta+Q*(1+E)/K<u
    assert 5*3*Q+Q*(1+E)/K<a('.536')
    assert 3*Q*a('.536')/(1-3*Q)<a('.05')
    assert a('.113')-a('.075')/K>a('.035')
    assert rt(1-a('.53'))>1-a('.6')*a('.53')
    assert (z*K-1)*a('.145')>a('.10416')/2+a('.49')*Q
    assert (z*K-1)*a('.236')-z*Q>a('.10416')/2+a('.49')*Q
    assert a('.077')>a('.06258')+a('.49')*Q
    assert Q*(gain*(a('.165')/8+a('.242'))+a('.436')+a('.402'))<a('.0260')
    assert Q*(gain*(a('.165')/(a('.077')/Q)**3+a('.242'))+a('.402'))<a('.0137')
    def cola(t):
        y=t/Q;v=z*(K*y-1)-y
        assert v>1
        return gain*Q*a('.165')*(1/y**3+1/v**3)
    assert cola(a('.19'))+a('.310')*Q<a('.0096')
    assert cola(a('.236'))<a('.00025')
    assert gain*Q*a('.165')*(1+(z*K-1)**(-3))/(a('.145')/Q)**3<a('.0004')
    assert gain*Q*a('.165')*(1+(z*K-1)**(-3))/(a('.19')/Q)**3<a('.0002')
    for t,x,e0 in [('.23','.0043','.012'),('.30','.00025','.00075'),('.45','.000032','.00015')]:
        assert cola(a(t))+a(x)<a(e0)
    assert Q*(1+E)/K<a('.115')
def exterior():
    assert a('1.457')*((K-Q)*12-1)-12>3
    tail=gain*a('.165')*(1/a(12)**3+1/a(3)**3)
    assert (K-Q-a('.136')-(1+a('.402')+tail)/12)/(1-R)>a('.730')
    assert (K-Q-a('.076')-(1+a('.436')+a('.402')+tail)/12)/(1-R)>a('.730')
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
        assert J<1
        return P
    assert (K-a('.076')-estim(a('.08'))-(a('.436')+a('.402')+tail)/12)/(1-R)>a('.730')
    assert (K-a('.102')-estim(a('.14'))-(a('.402')+tail)/12)/(1-R)>a('.730')
    gg=1
    for i in range(1900):
        l=a(i)/10000;h=a(i+1)/10000;t=a([l.a,h.b])
        assert pk(t)<a('.730')
        if i>=1400:
            j=(W*central(t,r,d,m)+V*(central(t,a(1),a(0),m5)+2*central(t,c,s,m5)+8*capplus(t))).b/(2*l)
            gap=(K-j-estim(h)*h/l-(tail+(a(".402") if i<1450 else 0))/12)/(1-R)-pk(t)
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
