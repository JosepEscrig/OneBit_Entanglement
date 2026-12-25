// Certificado de las dos distribuciones de cuotas sobre [0.285,q_R].
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <vector>
#include <array>
#include <iostream>
#include <iomanip>
using namespace std;
using I=int64_t;
using Z=__int128;
constexpr I D=I(1)<<45;
constexpr int K=32768,NQ=128;
constexpr double pi=3.14159265358979323846264338327950288;
struct Nodo {double q,S,C,H,L;};
struct Fila {double u,U,m,l,den,phi,weight,base;I w,z;};
double seno(double x){
 // Taylor de grado 23, argumento en [-pi/2,pi/2]
 double r=1.,x2=x*x;
 for(int i=11;i>=1;--i)r=1.-r*x2/((2*i)*(2*i+1));
 return x*r;
}
double coseno(double x){return seno(pi/2-x);}
struct Histo{
 I r[K+1],d[K+1];
 void vacio(){fill_n(r,K+1,0);fill_n(d,K+1,0);}
 I test(I lo,I hi,int* Q){
    I n=0,s=0;int j=0;
    I h=0,v=0,best=K*D;
    int k=K+1;
    auto cota=[&](I t){
        while(j<K && I(j)*D<t*K){n+=d[j];s+=d[j]*j;j++;}
        Z valor=Z(t)*(K-k)-(v-k*h)-((Z(t)*K*n+D-1)/D-s);
        assert(valor>=-K*D && valor<=K*D);
        best=min(best,I(valor));
    };
    int o=0;
    for(k=K;k>=0;--k){
        I h1=h+r[k];
        while(o<=NQ && o*(D/NQ)<=h1){Q[o++]=k;}
        if(lo<=h1 && h<=hi && h<h1){
            if(h<=lo)cota(lo);
            cota(min(h1,hi));
        }
        h=h1;v+=r[k]*k;
        if(h>=D)break;
    }
    if(h<D){
        k=0;
        if(h<=hi){cota(max(lo,h));cota(hi);}
        while(o<=NQ)Q[o++]=0;
    }
    assert(o==NQ+1 && h>=D/2 && h<2*D && best<K*D);
    return best;
 }
};
int main(){
 int na,nf,nw,n;I lo,hi;
 cin>>na>>nf>>nw>>n>>lo>>hi;
 assert(0<lo && lo<=hi && hi<D);
 vector<Nodo> nodos(n+1);
 for(auto &a:nodos)cin>>a.q>>a.S>>a.C>>a.H>>a.L;
 assert(cin.good() && nf>=10 && na>=10 && nw<=1500 && nf<=512);
 vector<double> cs(nf+1);
 for(int i=0;i<=nf;i++)cs[i]=coseno(pi*i/nf);
 vector<array<int,NQ+1>> ant(na+1);
 Histo hist;
 for(int p=0;p<=n;++p){
    auto a=nodos[p];
    vector<Fila> rows;
    auto trozo=[&](double x,double y){
        if(x>=y)return;
        int N=max(1,int(ceil(nw*(y-x)/(pi/2))));
        double step=(y-x)/N;
        assert(step<=pi/2/nw+1e-13);
        for(int j=0;j<=N;++j){
            double v=x+j*step,u=seno(v),co=coseno(v);
            double m=sqrt(a.S*a.S+a.q*a.q*u*u)-a.q*u;
            double l=min(a.H*u,m),den=min(a.H,m/max(1e-10,u));
            double wt=co*step*((j==0||j==N)?.5:1.)/nf;
            assert(m>.329 && den+2*a.C>.66);
            I w=I(ceil(((2*m-l)*wt)*D))+3;
            I z=I(ceil(((2*a.C*u+l)*wt)*D))+3;
            rows.push_back({u,a.S*co,m,l,den,wt,0.,0.,w,z});
        }
    };
    trozo(0,a.L);trozo(a.L,pi/2);
    I mn=K*D;int pn=-1,spread=0;
    for(int ia=0;ia<=na;ia++){
        double x=coseno(pi/2*ia/na),y=seno(pi/2*ia/na);
        hist.vacio();
        for(auto b:rows){
           I w=b.w,z=b.z;
           double g=x*b.u,amp=y*b.U,qu=a.q*b.u,im=1/b.m;
           double de=1/(b.den+2*a.C);
           for(int j=0;j<=nf;++j){
              double r=max(0.,abs(g+amp*cs[j])-qu)*im;
              double d=1-(2*a.q+b.den*r)*de;
              int i=min(K,int((r+1e-10)*K)+1),l=max(0,int((d-1e-10)*K));
              assert(i>=0 && l<K);
              bool end=!j || j==nf;
              hist.r[i]+=end?(w+1)/2:w;
              hist.d[l]+=end?(z+1)/2:z;
           }
        }
        array<int,NQ+1> Q;
        I z0=hist.test(lo,hi,Q.data());
        if(z0<mn){mn=z0;pn=ia;}
        if(p)for(int j=0;j<NQ;++j)
            spread=max({spread,Q[j]-ant[ia][j+1],ant[ia][j]-Q[j+1]});
        ant[ia]=Q;
    }
    cout<<p<<" "<<mn<<" "<<spread<<" "<<pn<<endl;
 }
}
