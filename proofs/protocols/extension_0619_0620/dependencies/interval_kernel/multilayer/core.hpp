#pragma once
#include "params.hpp"
Params tight_params(I Q,I U){
    Params P(Q,U);
    I qm((Q.l+Q.h)/2),dq=Q-qm;
    Params C(qm,U);PD X(Q,U,0);
    auto tight=[&](I old,I center,D raw){return intersect(old,center+raw.d*dq);};
    P.eta=tight(P.eta,C.eta,X.eta);
    P.delta=tight(P.delta,C.delta,X.delta);
    P.tc=tight(P.tc,C.tc,X.tc);
    P.cap=tight(P.cap,C.cap,X.cap);
    P.om=tight(P.om,C.om,X.om);
    P.ellmax=tight(P.ellmax,C.ellmax,X.ellmax);
    P.dm=tight(P.dm,C.dm,X.dm);
    P.dp=tight(P.dp,C.dp,X.dp);
    // Algebraic cancellation before interval evaluation is essential.
    I span=(P.cap-Q)/P.ellmax;
    span=intersect(span,(C.cap-qm)/C.ellmax+(X.dp.d-X.dm.d)*dq);
    P.tau[0]=P.dm;P.tau[NL]=P.dp;
    for(int j=1;j<NL;j++)P.tau[j]=P.dm+span*I(FRACTIONS.num[j])/I(FRACTIONS.den);
    for(int j=0;j<NL;j++)P.L[j]=span*I(FRACTIONS.num[j+1]-FRACTIONS.num[j])/I(FRACTIONS.den);
    return P;
}

// E_nu (tau-d)_+: this positive formula avoids subtracting nearly equal
// upper stop losses when obtaining the first, almost full layer.
D lower_col(const Params&P,D t,I tau){
    auto g=P.geom(t);auto w=P.weights(t);
    D e=D(1)-D(P.q)/w[1]-D(tau),gam=w[0]/w[1];
    D v=w[3]*(gam/g[3]*jd(g[0],g[1],g[2]+dpositive(e)/gam*g[3])+D(I(2)*PI)*dpositive(-e));
    v.v=nonneg(v.v);return v;
}
D lower_col(const PD&P,I t,D tau){
    auto g=P.geom(t);auto w=P.weights(t);
    D e=D(1)-P.q/w[1]-tau,gam=w[0]/w[1];
    return w[3]*(gam/g[3]*jd(g[0],g[1],g[2]+dpositive(e)/gam*g[3])+D(I(2)*PI)*dpositive(-e));
}


#include "../inherited_AB/v25/stable_derivatives.hpp"
D hat_radial(const Params&P,D t,I l,I c,I h,I L){
 auto g=P.geom(t);auto w=P.weights(t);
 D jl=jd(g[0],g[1],g[2]+D(l)*g[3]);
 D jc=jd(g[0],g[1],g[2]+D(c)*g[3]);
 D jh=jd(g[0],g[1],g[2]+D(h)*g[3]);
 D out=w[2]/g[3]/D(L)*((jl-jc)/D(c-l)-(jc-jh)/D(h-c));
 out.v=nonneg(out.v);return out;
}
D hat_param(const PD&P,I t,D l,D c,D h,D L){
 auto g=P.geom(t);auto w=P.weights(t);
 // If the whole angular support is below the left knot, the hat is zero.
 if((g[2]+l*g[3]).v.l >= (g[0]+g[1]).v.h)return D(0);
 D jl=jd(g[0],g[1],g[2]+l*g[3]);
 D jc=jd(g[0],g[1],g[2]+c*g[3]);
 D jh=jd(g[0],g[1],g[2]+h*g[3]);
 D out=w[2]/g[3]/L*((jl-jc)/(c-l)-(jc-jh)/(h-c));
 out.v=nonneg(out.v);return out;
}
