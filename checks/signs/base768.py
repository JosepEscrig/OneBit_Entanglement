from mpmath import iv
from fractions import Fraction as F
from pathlib import Path
import numpy as np
iv.dps=35
a=iv.mpf
pi=iv.pi
rt=iv.sqrt
asin=lambda x:iv.atan2(x,rt(1-x*x))
def arc(x):
    if x>=1:return pi/2
    if x<=-1:return -pi/2
    t=max(-a(1),x.a);v=min(a(1),x.b)
    return a([asin(t).a,asin(v).b])
Q=a('.038')
K=a('.99927')
W=a('.036')
V=a('.01365')
R=W+V
r=a('.38');d=rt(1-r*r)
m=(d+a('.60'))/r
e=d/r
m5=a('5')
u=a('.950')
c=iv.cos(2*pi/5);s=iv.sin(2*pi/5);E=s/c
v=iv.cos(pi/5);w=iv.sin(pi/5)
N=20000
T=10**9
def central(t,v,s,m):
    g=rt(1-t*t)*v
    return (arc((1/(m*v+s)-s)*t/g)-arc((-1/(m*v-s)-s)*t/g))/pi
def reten(t,m,e):
    z=(m*t+Q*(1+e)/K)/rt(1-t*t)
    if z<a('.9'):z=(m*t+Q/K)/rt(1-t*t)
    return 2*arc(z.b).b/pi

def grado2(H):
    # Incremento de la norma por la diferencia de masas <= d_m^2/4.
    if H<=F(22,100):return 3*H*H*(1-H)**2/4
    return H/10

beta=a('.165')
def capplus(t):
    g=rt(1-t*t)
    if t.b<c*u-s*beta:return a(0)
    return max(a(0),((arc((s*t+beta)/(c*g))-arc(max(((u-c*t)/(s*g)).a,((s*t-beta)/(c*g)).a)))/pi).b)

eta=a('.029')

rho=a('2')
def escala(j):
    assert j in (1,2)
    return a(1) if j==1 else rho
