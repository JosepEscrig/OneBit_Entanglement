// Rigorous sufficient tests for product-source degree feasibility.
// Uses the archived outward interval kernel. No numerical grid is a proof.
#include "../dependencies/interval_kernel/multilayer/core.hpp"
#include <sstream>

// E_mu (z-r)_+, angularly combined, with an exact truncated-moment derivative.
D lower_row_impl(std::array<D,4> g,std::array<D,4> w,I z){
 D cutoff=g[2]+D(z)*g[3];
 auto a=angular(g[0].v,g[1].v,g[2].v),b=angular(g[0].v,g[1].v,cutoff.v);
 I prob=positive_bounded(a.tail-b.tail,I(2)*PI);
 I mb=positive_bounded(a.J-b.J-z*g[3].v*b.tail,z*g[3].v*prob);
 I below0=positive_bounded(I(2)*PI-a.tail,I(2)*PI);
 I belowz=positive_bounded(I(2)*PI-b.tail,I(2)*PI);
 I value=positive_bounded(I(2)*PI*z-(a.J-b.J)/g[3].v,I(2)*PI*z);
 value=intersect(value,I((z*below0).l,(z*belowz).h));
 I der=-((a.A-b.A)*g[0].d+(a.B-b.B)*g[1].d-prob*g[2].d)/g[3].v-mb*g[2].d/square(g[3].v);
 w[2].v=nonneg(w[2].v);
 return {w[2].v*value,w[2].d*value+w[2].v*der,g[0].regular&&g[1].regular&&w[2].regular};
}
D lower_row(const Params &P,D t,I z){return lower_row_impl(P.geom(t),P.weights(t),z);}
D lower_row(const PD &P,I t,I z){return lower_row_impl(P.geom(t),P.weights(t),z);}
void tighten(PD &X,const Params &P){
 X.eta.v=P.eta;X.delta.v=P.delta;X.tc.v=P.tc;X.cap.v=P.cap;
 X.om.v=P.om;X.ellmax.v=P.ellmax;X.dm.v=P.dm;X.dp.v=P.dp;
}
struct Test {double fl,fh,z;};
int main(){
 std::cout<<std::setprecision(17);
 std::string line;
 while(std::getline(std::cin,line)){
  std::istringstream in(line);std::string id;double ql,qh,ul,uh;int N,nt;
  if(!(in>>id>>ql>>qh>>ul>>uh>>N>>nt))continue;
  auto start=std::chrono::steady_clock::now();
  try{
   if(N<16||(N&(N-1))||!(0<ql&&ql<=qh&&qh<0.55&&0<=ul&&ul<=uh&&uh<=1))throw std::runtime_error("input_domain");
   std::vector<Test> ts(nt); for(auto &t:ts){if(!(in>>t.fl>>t.fh>>t.z)||!(0<=t.fl&&t.fl<t.fh&&t.fh<=1&&0<t.z&&t.z<1))throw std::runtime_error("witness_domain");}
   mp.cache.clear();I Q(ql,qh),U(ul,uh),qm((ql+qh)/2),um((ul+uh)/2),dq=Q-qm,du=U-um;
   Params P=tight_params(Q,U),P0(qm,um);
   std::array<PD,2> X={PD(Q,U,0),PD(Q,U,1)};
   for(auto &x:X)tighten(x,P);
   int ND=std::max(128,N/2);
   I span=P.dp-P.dm;
   // Avoid a dependent subtraction of d+ and d-.
   span=intersect(span,(P.cap-P.q)/P.ellmax);
   double ming=INF;int wi=-1;std::vector<I> bounds;std::vector<std::array<I,6>> details;
   for(int k=0;k<nt;k++){
    auto t=ts[k];I z(t.z);I lo=P.dm+I(t.fl)*span,hi=P.dm+I(t.fh)*span;
    if(t.fl==0)lo=P.dm;if(t.fh==1)hi=P.dp;
    I low,high,cl,ch;std::array<I,2> dlow,dhigh;
    I tau0l=P0.dm+I(t.fl)*(P0.dp-P0.dm),tau0h=P0.dm+I(t.fh)*(P0.dp-P0.dm);
    if(t.fl==0)tau0l=P0.dm;if(t.fh==1)tau0h=P0.dp;
    if(t.z>=0.5){
     I C=integrate([&](D r){return P0.row(r,z);},N);
     I Bl=t.fl==0?I(0):integrate([&](D r){return lower_col(P0,r,tau0l);},N);
     I Bh=integrate([&](D r){return lower_col(P0,r,tau0h);},N);
     low=tau0l*(I(1)-z)-C-Bl;high=tau0h*(I(1)-z)-C-Bh;cl=low;ch=high;
     for(int axis=0;axis<2;axis++){
      auto &x=X[axis];D tl=x.dm+D(t.fl)*(x.dp-x.dm),th=x.dm+D(t.fh)*(x.dp-x.dm);tl.v=lo;th.v=hi;
      I cd=derivative_integral([&](I r){return x.row(r,D(z));},ND);
      I bld=t.fl==0?I(0):derivative_integral([&](I r){return stable_lower(x,r,tl);},ND);
      I bhd=derivative_integral([&](I r){return stable_lower(x,r,th);},ND);
      dlow[axis]=tl.d*(I(1)-z)-cd-bld;
      low+=dlow[axis]*(axis==0?dq:du);
      dhigh[axis]=th.d*(I(1)-z)-cd-bhd;
      high+=dhigh[axis]*(axis==0?dq:du);
     }
    }else{
     I A=integrate([&](D r){return lower_row(P0,r,z);},N);
     I Tl=integrate([&](D r){return P0.col(r,tau0l);},N);
     I Th=t.fh==1?I(0):integrate([&](D r){return P0.col(r,tau0h);},N);
     low=z*(I(1)-tau0l)-A-Tl;high=z*(I(1)-tau0h)-A-Th;cl=low;ch=high;
     for(int axis=0;axis<2;axis++){
      auto &x=X[axis];D tl=x.dm+D(t.fl)*(x.dp-x.dm),th=x.dm+D(t.fh)*(x.dp-x.dm);tl.v=lo;th.v=hi;
      I ad=derivative_integral([&](I r){return lower_row(x,r,z);},ND);
      I tld=derivative_integral([&](I r){return stable_col(x,r,tl);},ND);
      I thd=t.fh==1?I(0):derivative_integral([&](I r){return stable_col(x,r,th);},ND);
      dlow[axis]=-z*tl.d-ad-tld;
      low+=dlow[axis]*(axis==0?dq:du);
      dhigh[axis]=-z*th.d-ad-thd;
      high+=dhigh[axis]*(axis==0?dq:du);
     }
    }
    I result(std::min(low.l,high.l),std::max(low.h,high.h));bounds.push_back(result);details.push_back({cl,ch,dlow[0],dhigh[0],dlow[1],dhigh[1]});
    if(result.l<ming){ming=result.l;wi=k;}
   }
   std::cout<<id<<" OK "<<ming<<" "<<wi<<" "<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<" "<<mpfr_get_version();
   for(auto x:bounds)std::cout<<" "<<x.l<<" "<<x.h;
   for(auto detail:details)for(auto x:detail)std::cout<<" "<<x.l<<" "<<x.h;
   std::cout<<std::endl;
  }catch(const std::exception&e){std::cout<<id<<" ERROR "<<e.what()<<std::endl;}
 }
}
