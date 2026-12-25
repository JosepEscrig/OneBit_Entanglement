// Analytic truncated-moment derivatives, avoiding cancellation of moving cutoffs.
struct Ang {I J,tail,A,B;};
Ang angular(I A,I B,I K){
 auto plus=ipartials(A,B-K),minus=ipartials(A,-B-K);
 return {jbounds(A,B,K),plus.second+minus.second,plus.first+minus.first,plus.second-minus.second};
}
I positive_bounded(I x,I upper){return intersect(x,I(0,std::max(0.,upper.h)));}
D stable_col(const PD&P,I T,D tau){
 auto g=P.geom(T);auto w=P.weights(T);
 D e=D(1)-P.q/w[1]-tau;
 if(e.v.h<=0)return D(0);
 D ep=dpositive(e),K=w[0]/w[1]/g[3];
 D cutoff=g[2]+ep/K;
 auto a=angular(g[0].v,g[1].v,g[2].v),b=angular(g[0].v,g[1].v,cutoff.v);
 I prob=positive_bounded(a.tail-b.tail,I(2)*PI);
 I mb=positive_bounded(a.J-b.J-(cutoff.v-g[2].v)*b.tail,(cutoff.v-g[2].v)*prob);
 I value=positive_bounded(I(2)*PI*ep.v-K.v*(a.J-b.J),I(2)*PI*ep.v);
 I der=(I(2)*PI-b.tail)*ep.d-K.d*mb-K.v*((a.A-b.A)*g[0].d+(a.B-b.B)*g[1].d-prob*g[2].d);
 if(e.v.l<0)der=hull(I(0),der);
 return {w[3].v*value,w[3].d*value+w[3].v*der,true};
}
D stable_hat(const PD&P,I T,D l,D c,D h,D L){
 auto g=P.geom(T);auto w=P.weights(T);
 if((g[2]+l*g[3]).v.l >= (g[0]+g[1]).v.h)return D(0);
 auto a=angular(g[0].v,g[1].v,(g[2]+l*g[3]).v);
 auto b=angular(g[0].v,g[1].v,(g[2]+c*g[3]).v);
 auto z=angular(g[0].v,g[1].v,(g[2]+h*g[3]).v);
 I wl=(c-l).v,wr=(h-c).v,H=g[3].v;
 I pl=positive_bounded(a.tail-b.tail,I(2)*PI),pr=positive_bounded(b.tail-z.tail,I(2)*PI);
 I ml=positive_bounded((a.J-b.J)/H-wl*b.tail,wl*pl);
 I mr=positive_bounded(wr*b.tail-(b.J-z.J)/H,wr*pr);
 I nl=positive_bounded(wl*pl-ml,wl*pl),nr=positive_bounded(wr*pr-mr,wr*pr);
 I shape=positive_bounded(ml/wl+mr/wr,pl+pr);
 // Geometry derivative of r=(v-Q)/(1-Q) on each active band.
 I vl=(a.A-b.A)*g[0].d+(a.B-b.B)*g[1].d;
 I vr=(b.A-z.A)*g[0].d+(b.B-z.B)*g[1].d;
 I rl=(vl-g[2].d*((I(1)-l.v)*pl-ml))/H;
 I rr=(vr-g[2].d*((I(1)-h.v)*pr+mr))/H;
 I shd=rl/wl-rr/wr-l.d*nl/square(wl)+c.d*(-ml/square(wl)+mr/square(wr))+h.d*nr/square(wr);
 I fac=w[2].v/L.v;
 I fd=w[2].d/L.v-w[2].v*L.d/square(L.v);
 return {fac*shape,fd*shape+fac*shd,true};
}
D stable_lower(const PD&P,I T,D tau){
 auto g=P.geom(T);auto w=P.weights(T);
 D e=D(1)-P.q/w[1]-tau,ep=dpositive(e),en=dpositive(-e),K=w[0]/w[1]/g[3];
 D cutoff=g[2]+ep/K;auto b=angular(g[0].v,g[1].v,cutoff.v);
 I val=K.v*b.J+I(2)*PI*en.v;
 I der=K.d*(b.J+ep.v/K.v*b.tail)+K.v*(b.A*g[0].d+b.B*g[1].d-b.tail*g[2].d)-b.tail*ep.d+I(2)*PI*en.d;
 return {w[3].v*val,w[3].d*val+w[3].v*der,true};
}
