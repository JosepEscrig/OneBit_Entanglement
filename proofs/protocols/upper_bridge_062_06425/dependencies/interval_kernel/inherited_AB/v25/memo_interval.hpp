// Outward binary64 intervals. Transcendentals are MPFR correctly rounded.
// Compile without fast-math or contraction. All arithmetic is widened by
// one adjacent binary64 number. Public MPFR ABI declarations are a fallback
// for this environment, which has the shared library but no dev headers.
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <unordered_map>
#include <cstring>
#include <stdexcept>
#if __has_include(<mpfr.h>)
#include <mpfr.h>
#else
static_assert(sizeof(long)==8 && sizeof(unsigned long)==8 && sizeof(void*)==8,
              "Fallback MPFR declarations require the LP64 ABI");
extern "C" {
typedef long mpfr_prec_t;
typedef long mpfr_exp_t;
typedef int mpfr_sign_t;
typedef struct {mpfr_prec_t _mpfr_prec; mpfr_sign_t _mpfr_sign;
                mpfr_exp_t _mpfr_exp; unsigned long* _mpfr_d;} __mpfr_struct;
typedef __mpfr_struct mpfr_t[1];
typedef __mpfr_struct* mpfr_ptr;
typedef const __mpfr_struct* mpfr_srcptr;
typedef enum {MPFR_RNDN=0, MPFR_RNDZ, MPFR_RNDU, MPFR_RNDD,
              MPFR_RNDA, MPFR_RNDF} mpfr_rnd_t;
void mpfr_init2(mpfr_ptr,mpfr_prec_t);
void mpfr_clear(mpfr_ptr);
int mpfr_set_d(mpfr_ptr,double,mpfr_rnd_t);
double mpfr_get_d(mpfr_srcptr,mpfr_rnd_t);
int mpfr_sqrt(mpfr_ptr,mpfr_srcptr,mpfr_rnd_t);
int mpfr_acos(mpfr_ptr,mpfr_srcptr,mpfr_rnd_t);
int mpfr_sin(mpfr_ptr,mpfr_srcptr,mpfr_rnd_t);
int mpfr_cos(mpfr_ptr,mpfr_srcptr,mpfr_rnd_t);
int mpfr_atanh(mpfr_ptr,mpfr_srcptr,mpfr_rnd_t);
int mpfr_tanh(mpfr_ptr,mpfr_srcptr,mpfr_rnd_t);
int mpfr_const_pi(mpfr_ptr,mpfr_rnd_t);
const char* mpfr_get_version(void);
}
#endif
constexpr double INF=std::numeric_limits<double>::infinity();
inline double down(double x){return std::nextafter(x,-INF);}
inline double up(double x){return std::nextafter(x,INF);}
struct I {
    double l,h;
    I(double v=0):l(v),h(v){}
    I(double a,double b):l(a),h(b){
        if(!(a<=b))throw std::runtime_error("Invalid interval");
    }
};
inline I operator+(I a,I b){return {down(a.l+b.l),up(a.h+b.h)};}
inline I operator-(I a,I b){return {down(a.l-b.h),up(a.h-b.l)};}
inline I operator-(I a){return {-a.h,-a.l};}
inline I operator*(I a,I b){
    std::array<double,4> p={a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h};
    return {down(*std::min_element(p.begin(),p.end())),up(*std::max_element(p.begin(),p.end()))};
}
inline I operator/(I a,I b){
    if(b.l<=0 && b.h>=0)throw std::runtime_error("Interval division through zero");
    return a*I(down(1/b.h),up(1/b.l));
}
inline I operator+=(I&a,I b){a=a+b;return a;}
inline I hull(I a,I b){return {std::min(a.l,b.l),std::max(a.h,b.h)};}
inline I intersect(I a,I b){return {std::max(a.l,b.l),std::min(a.h,b.h)};}
inline I nonneg(I a){return {std::max(0.,a.l),std::max(0.,a.h)};}
inline I square(I a){
    double h=std::max(std::abs(a.l),std::abs(a.h));
    double l=(a.l<=0 && a.h>=0)?0:std::min(std::abs(a.l),std::abs(a.h));
    return {l==0?0:down(l*l),up(h*h)};
}
struct MPKey {uint64_t bits; int(*fn)(mpfr_ptr,mpfr_srcptr,mpfr_rnd_t); int rnd;
 bool operator==(const MPKey&o)const{return bits==o.bits&&fn==o.fn&&rnd==o.rnd;}};
struct MPHash {size_t operator()(const MPKey&k)const{return std::hash<uint64_t>{}(k.bits)^(std::hash<void*>{}(reinterpret_cast<void*>(k.fn))<<1)^(size_t(k.rnd)<<3);}};
struct MP {
    std::unordered_map<MPKey,double,MPHash> cache;
    mpfr_t x,y;
    MP(){mpfr_init2(x,53);mpfr_init2(y,53);}
    ~MP(){mpfr_clear(x);mpfr_clear(y);}
    double fun(double v,int(*f)(mpfr_ptr,mpfr_srcptr,mpfr_rnd_t),mpfr_rnd_t r){
        uint64_t bits;std::memcpy(&bits,&v,8);MPKey key{bits,f,int(r)};
        auto it=cache.find(key);if(it!=cache.end())return it->second;
        mpfr_set_d(x,v,MPFR_RNDN);f(y,x,r);double z=mpfr_get_d(y,r);cache.emplace(key,z);return z;
    }
};
inline thread_local MP mp;
inline I sqrtI(I a){
    a=nonneg(a);
    return {mp.fun(a.l,mpfr_sqrt,MPFR_RNDD),mp.fun(a.h,mpfr_sqrt,MPFR_RNDU)};
}
inline I acosI(I a){
    a=intersect(a,I(-1,1));
    return {mp.fun(a.h,mpfr_acos,MPFR_RNDD),mp.fun(a.l,mpfr_acos,MPFR_RNDU)};
}
inline I atanhI(I a){return {mp.fun(a.l,mpfr_atanh,MPFR_RNDD),mp.fun(a.h,mpfr_atanh,MPFR_RNDU)};}
inline I tanhI(I a){return {mp.fun(a.l,mpfr_tanh,MPFR_RNDD),mp.fun(a.h,mpfr_tanh,MPFR_RNDU)};}
inline I piI(){
    mpfr_const_pi(mp.y,MPFR_RNDD);double l=mpfr_get_d(mp.y,MPFR_RNDD);
    mpfr_const_pi(mp.y,MPFR_RNDU);return {l,mpfr_get_d(mp.y,MPFR_RNDU)};
}
// Restricted to a subset of [0,pi/2], with tiny rounding overhang allowed.
inline I sinQuarter(I a){
    return {std::max(0.,mp.fun(a.l,mpfr_sin,MPFR_RNDD)),
            std::min(1.,up(mp.fun(a.h,mpfr_sin,MPFR_RNDU)))};
}
inline I cosQuarter(I a){
    return {std::max(0.,mp.fun(a.h,mpfr_cos,MPFR_RNDD)),
            std::min(1.,up(mp.fun(a.l,mpfr_cos,MPFR_RNDU)))};
}
