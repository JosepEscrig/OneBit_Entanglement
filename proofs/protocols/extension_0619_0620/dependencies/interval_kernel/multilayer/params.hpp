// Ronda002: generic constant rational fractions, centralized in fractions.hpp.
#include "../inherited_AB/v25/memo_interval.hpp"
#include "fractions.hpp"
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>
#include <chrono>

const I PI=piI();
// First-derivative intervals in t. Parameter intervals are held constant.
struct D {
    I v,d; bool regular;
    D(I val=I(0),I der=I(0),bool reg=true):v(val),d(der),regular(reg){}
    D(double val):v(val),d(0),regular(true){}
};
D operator+(D a,D b){return {a.v+b.v,a.d+b.d,a.regular&&b.regular};}
D operator-(D a,D b){return {a.v-b.v,a.d-b.d,a.regular&&b.regular};}
D operator-(D a){return {-a.v,-a.d,a.regular};}
D operator*(D a,D b){return {a.v*b.v,a.d*b.v+a.v*b.d,a.regular&&b.regular};}
D operator/(D a,D b){return {a.v/b.v,(a.d*b.v-a.v*b.d)/square(b.v),a.regular&&b.regular};}
D dsqrt(D a){I v=sqrtI(a.v);if(v.l==0)return {v,I(0),false};return {v,a.d/(I(2)*v),a.regular};}
D dhull(D a,D b){return {hull(a.v,b.v),hull(a.d,b.d),a.regular&&b.regular};}
D dpositive(D a){
    if(a.v.h<=0)return D(0);
    if(a.v.l>=0)return a;
    return {nonneg(a.v),hull(I(0),a.d),a.regular};
}
I ipoint(double A,double B){
    if(A<=0 || B>=A)return I(2)*PI*I(std::max(B,0.));
    if(B<=-A)return I(0);
    I a(A),b(B);
    return nonneg(I(2)*(b*acosI(-b/a)+sqrtI(square(a)-square(b))));
}
I ipointD(double A,I B){return {ipoint(A,B.l).l,ipoint(A,B.h).h};}
I jpoint(double A,double B,double K){
    return ipointD(A,I(B)-I(K))+ipointD(A,-I(B)-I(K));
}
I jbounds(I A,I B,I K){
    A=nonneg(A);B=nonneg(B);K=nonneg(K);
    return {std::max(0.,jpoint(A.l,B.l,K.h).l),
            std::max(0.,jpoint(A.h,B.h,K.l).h)};
}
std::pair<I,I> ipartials(I A,I B){
    // At the vertex A=B=0 use a subgradient enclosure. This degenerate
    // point does not occur as a whole radial box in the main cover.
    if(A.h==0 && B.l==0 && B.h==0)return {I(0,2),I(0,(I(2)*PI).h)};
    if(B.h<=-A.h)return {I(0),I(0)};
    if(B.l>=A.h)return {I(0),I(2)*PI};
    if(A.l<=0)return {I(0,2),I(0,(I(2)*PI).h)};
    I z=B/A;z=I(std::clamp(z.l,-1.,1.),std::clamp(z.h,-1.,1.));
    return {I(2)*sqrtI(I(1)-square(z)),I(2)*acosI(-z)};
}
D jd(D A,D B,D K){
    auto p=ipartials(A.v,(B-K).v),n=ipartials(A.v,(-B-K).v);
    I der=(p.first+n.first)*A.d+(p.second-n.second)*B.d-(p.second+n.second)*K.d;
    return {jbounds(A.v,B.v,K.v),der,A.regular&&B.regular&&K.regular};
}

struct Params {
    I q,sn,cs,eta,delta,tc,cap,om,ellmax,dm,dp;
    std::array<I,NL+1> tau;
    std::array<I,NL> L;
    Params(I q_,I u):q(q_),sn(sinQuarter(PI*u/I(2))),cs(cosQuarter(PI*u/I(2))),
        eta((I(1)-square(q))*atanhI(q)/q),delta(eta-q),
        tc(tanhI(q/(I(1)-q)-atanhI(q))/q),cap((q+I(1)/tc)/I(2)),
        om(I(1)-eta),ellmax(om+cap),dm(om/ellmax),dp(I(1)-q/ellmax){
        // R018: permit the algebraic extension beyond q0 for enclosing its endpoint.
        // Physical clipped-source theorem is asserted ONLY for q<=q0.
        tau[0]=dm;tau[NL]=dp;
        for(int j=1;j<NL;j++)tau[j]=dm+(dp-dm)*I(FRACTIONS.num[j])/I(FRACTIONS.den);
        for(int j=0;j<NL;j++)L[j]=tau[j+1]-tau[j];
    }
    std::array<D,4> weights(D t)const{
        D dk;
        if(t.v.h<=tc.l)dk=D(cap-q);
        else if(t.v.l>=tc.h)dk=(D(1)-D(q)*t)/(D(2)*t);
        else dk=dhull(D(cap-q),(D(1)-D(q)*t)/(D(2)*t));
        D ell=D(I(1)-delta)+dk;
        D den=D(1)-D(square(q))*t*t;
        D common=D(I(1)-square(q))/(D(PI)*den*den);
        return {dk,ell,common*(D(1)-D(q)*t-dk*t),common*ell*t};
    }
    std::array<D,4> geom(D t)const{
        return {D(sn)*dsqrt(D(1)-t*t),D(cs)*t,D(q)*t,D(1)-D(q)*t};
    }
    D row(D t,I z)const{
        auto g=geom(t);auto w=weights(t);
        return w[2]*jd(g[0],g[1],g[2]+D(z)*g[3])/g[3];
    }
    D col(D t,I z)const{
        auto g=geom(t);auto w=weights(t);
        D gap=dpositive(D(1)-D(q)/w[1]-D(z));
        if(gap.v.h==0)return D(0);
        D gam=w[0]/w[1];
        D v=w[3]*(D(I(2)*PI)*gap-gam/g[3]*(jd(g[0],g[1],g[2])-jd(g[0],g[1],g[2]+gap/gam*g[3])));
        v.v=nonneg(v.v);
        return v;
    }
};

// A midpoint enclosure improved using the WIDTH of the derivative range:
// |integral f - h*f(mid)| <= h^2*(sup f'-inf f')/8.
// Subtracting the midpoint slope makes its integral vanish exactly.
template<class F> I integrate(F f,int N){
    I sum(0);
    // N must be a power of 2, so all t endpoints and widths are exact.
    double h=1./N;
    for(int i=0;i<N;i++){
        double a=double(i)/N,b=double(i+1)/N,m=(a+b)/2;
        D box=f(D(I(a,b),I(1)));
        I rect=box.v*I(h),enclosure=rect;
        if(box.regular){
            I mid=f(D(I(m),I(1))).v*I(h);
            double err=(I(h)*I(h)*(I(box.d.h)-I(box.d.l))/I(8)).h;
            enclosure=intersect(rect,mid+I(-err,err));
        }
        sum+=enclosure;
    }
    return sum;
}

D dtanh(D a){I v=tanhI(a.v);return {v,(I(1)-square(v))*a.d,a.regular};}
D datanh(D a){return {atanhI(a.v),a.d/(I(1)-square(a.v)),a.regular};}
struct PD {
    D q,sn,cs,eta,delta,tc,cap,om,ellmax,dm,dp;
    std::array<D,NL+1> tau;std::array<D,NL>L;
    PD(I Q,I U,int axis):q(Q,I(axis==0?1:0)){
        I angle=PI*U/I(2),ad=axis==1?PI/I(2):I(0);
        sn=D(sinQuarter(angle),cosQuarter(angle)*ad);
        cs=D(cosQuarter(angle),-sinQuarter(angle)*ad);
        eta=(D(1)-q*q)*datanh(q)/q;
        delta=eta-q;tc=dtanh(q/(D(1)-q)-datanh(q))/q;
        // R018: same algebraic extension for derivative enclosures.
        cap=(q+D(1)/tc)/D(2);om=D(1)-eta;ellmax=om+cap;
        dm=om/ellmax;dp=D(1)-q/ellmax;
        tau[0]=dm;tau[NL]=dp;
        for(int j=1;j<NL;j++)tau[j]=dm+(dp-dm)*D(I(FRACTIONS.num[j])/I(FRACTIONS.den));
        for(int j=0;j<NL;j++)L[j]=tau[j+1]-tau[j];
    }
    std::array<D,4> weights(I T)const{
        D t(T),dk;
        if(T.h<=tc.v.l)dk=cap-q;
        else if(T.l>=tc.v.h)dk=(D(1)-q*t)/(D(2)*t);
        else dk=dhull(cap-q,(D(1)-q*t)/(D(2)*t));
        D ell=D(1)-delta+dk,den=D(1)-q*q*t*t;
        D common=(D(1)-q*q)/(D(PI)*den*den);
        return {dk,ell,common*(D(1)-q*t-dk*t),common*ell*t};
    }
    std::array<D,4> geom(I t)const{
        return {sn*D(sqrtI(I(1)-square(t))),cs*D(t),q*D(t),D(1)-q*D(t)};
    }
    D row(I t,D z)const{
        auto g=geom(t);auto w=weights(t);
        return w[2]*jd(g[0],g[1],g[2]+z*g[3])/g[3];
    }
    D col(I t,D z)const{
        auto g=geom(t);auto w=weights(t);
        D gap=dpositive(D(1)-q/w[1]-z);
        if(gap.v.h==0)return D(0);
        D gam=w[0]/w[1];
        return w[3]*(D(I(2)*PI)*gap-gam/g[3]*(jd(g[0],g[1],g[2])-jd(g[0],g[1],g[2]+gap/gam*g[3])));
    }
};

template<class F>I derivative_integral(F f,int N){
    I s(0),h(1./N);
    for(int i=0;i<N;i++)s+=f(I(double(i)/N,double(i+1)/N)).d*h;
    return s;
}

struct Box {double ql,qh,ul,uh;int depth;};
