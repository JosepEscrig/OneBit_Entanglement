#pragma once
#include <numeric>
#include <vector>
#include <string>
#ifndef NLAYERS
#define NLAYERS 3
#endif
constexpr int NL=NLAYERS;
static_assert(NL>=2);
struct FractionConfig {
 long den=NL;std::array<long,NL+1>num{};
 FractionConfig(){for(int i=0;i<=NL;i++)num[i]=i;}
 void set(const std::vector<std::string>&ss){
  if(ss.size()!=NL-1)throw std::runtime_error("wrong knot count");
  std::array<long,NL-1>ns,ds;long common=1;
  for(int i=0;i<NL-1;i++){
    auto k=ss[i].find('/');if(k==std::string::npos)throw std::runtime_error("fraction expected");
    ns[i]=std::stol(ss[i].substr(0,k));ds[i]=std::stol(ss[i].substr(k+1));
    if(ds[i]<=0||ns[i]<=0||ns[i]>=ds[i])throw std::runtime_error("fraction outside (0,1)");
    __int128 x=(__int128)(common/std::gcd(common,ds[i]))*ds[i];if(x>(1L<<40))throw std::runtime_error("integer bound");common=(long)x;
  }
  den=common;num[0]=0;num[NL]=den;
  for(int i=0;i<NL-1;i++)num[i+1]=ns[i]*(den/ds[i]);
  for(int i=0;i<NL;i++)if(num[i]>=num[i+1])throw std::runtime_error("unordered fractions");
 }
};
inline FractionConfig FRACTIONS;
