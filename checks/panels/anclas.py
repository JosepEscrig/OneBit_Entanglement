from mpmath import mp,iv
from fractions import Fraction as F
import sys,subprocess,math
mp.dps=48
def M(q):return mp.mpf(q.numerator)/q.denominator if isinstance(q,F)else mp.mpf(q)
def calc(q):
 S=mp.sqrt(1-q*q);D=S*S*mp.atanh(q)/q-q
 C=1-D
 if D>(1-q)/2:
    H=2*q/mp.expm1(2*q*C/(S*S));U=mp.asin(S/mp.sqrt(H*(H+2*q)))
 else:
    H=max(0,2*D);U=mp.pi/2
 return [q,S,C,H,U],2*(C-q)/(2*C+H),1-2*q/(2*C+H)
QR=mp.findroot(lambda q:(1-q*q)*mp.atanh(q)/q-q,.67)
D=1<<45;K=32768
def config(a,b,n,A,V,W):
 a=M(a)/1000;b=M(b)/1000 if b<669 else QR
 vals,tl,th=zip(*[calc(a+(b-a)*j/n)for j in range(n+1)])
 lo=int(min(tl)*D*.988);hi=int((max(th)+.001)*D)
 return str('%d %d %d %d %d %d\n'%(A,V,W,n,lo,hi))+''.join(' '.join(mp.nstr(z,30) for z in row)+'\n' for row in vals),float(b-a)/n
def ensayo(a,b,n,A,V,W,label='temp'):
 text,h=config(a,b,n,A,V,W)
 print('ejecución',label,[a,b,n,A,V,W],h,flush=True)
 open(label+'.in','w').write(text)
 with open(label+'.out','w')as out:subprocess.run(['./producto'],input=text,text=True,stdout=out,check=True)
 rows=[[int(k)for k in u.split()]for u in open(label+'.out')]
 mn=min(x[1] for x in rows)/(D*K);mx=max(x[2] for x in rows)/K
 E=330*h*h+2*h*mx+math.pi**2/16/A**2+math.pi**2/4/V**2+60/W**2+1e-8
 print('margen, amplitud, error, saldo',mn,mx,E,mn-E)
if __name__=='__main__':ensayo(*[int(v)for v in sys.argv[1:7]],sys.argv[7])
