// Binary64 interval arithmetic. Compile without fast-math or contraction.
// Every nontrivial endpoint operation is extended by one representable step.
// Sources must be dyadic or supplied with a proven enclosure (see rat and box).
#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
using namespace std;
static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53 && sizeof(double)==8);
inline double up(double x){
    if(!isfinite(x))throw domain_error("nonfinite endpoint");
    if(x==0)return numeric_limits<double>::denorm_min();
    return bit_cast<double>(bit_cast<uint64_t>(x)+(x<0?-1:1));
}
inline double dn(double x){return -up(-x);}
struct I{
    double l,h;
    I():l(0),h(0){}
    I(double a):l(a),h(a){}
    I(double a,double b):l(a),h(b){if(!(a<=b))throw domain_error("inverted interval");}
    double mid()const{return .5*(l+h);}
    double wid()const{return h-l;}
    double mag()const{return max(abs(l),abs(h));}
    double mig()const{return max({0.,l,-h});}
};
ostream& operator<<(ostream&o,I x){return o<<"["<<x.l<<","<<x.h<<"]";}
inline I operator+(I a,I b){return {dn(a.l+b.l),up(a.h+b.h)};}
inline I operator-(I a,I b){return {dn(a.l-b.h),up(a.h-b.l)};}
inline I operator-(I a){return {-a.h,-a.l};}
inline I operator*(I a,I b){
    double p=a.l*b.l,q=a.l*b.h,r=a.h*b.l,s=a.h*b.h;
    return {dn(min(min(p,q),min(r,s))),up(max(max(p,q),max(r,s)))};
}
inline I operator*(double b,I a){return b>=0?I(dn(b*a.l),up(b*a.h)):I(dn(b*a.h),up(b*a.l));}
inline I operator*(I a,double b){return b*a;}
inline I inv(I a){
    if(a.l<=0&&a.h>=0)throw domain_error("divide by zero");
    return I(dn(1/a.h),up(1/a.l));
}
inline I operator/(I a,I b){return a*inv(b);}
inline I sqr(I x){double y=x.mig(),z=x.mag();return {y==0?0.:dn(y*y),up(z*z)};}
inline I rt(I x){
    if(x.l<0)throw domain_error("sqrt");
    return {x.l==0?0:dn(sqrt(x.l)),up(sqrt(x.h))};
}
inline I pos(I x){return I(max(0.,x.l),x.h);} // only for a priori nonnegative quantities
inline I sym(double e){return {-e,e};}
inline I intersect(I x,I y){return I(max(x.l,y.l),min(x.h,y.h));}
inline I rat(long long a,long long b){ // exact integers in use < 2^53
    if(!(abs(a)<(1LL<<53)&&abs(b)<(1LL<<53)&&b))throw invalid_argument("rat");
    return I(double(a))/I(double(b));
}
inline I pi(){return I(0x1.921fb54442d18p+1,0x1.921fb54442d19p+1);}
inline void need(bool x,const char*message){if(!x)throw runtime_error(message);}

// Ordinary Taylor coefficients, not factorial-weighted derivatives.
struct Jet {
    static constexpr int n=4;
    array<I,n+1> c;
    Jet()=default;
    Jet(I x){c[0]=x;}
    Jet(double x){c[0]=I(x);}
};
inline Jet var(I x){Jet a(x);a.c[1]=1;return a;}
inline Jet operator+(Jet a,const Jet&b){for(int k=0;k<=Jet::n;k++)a.c[k]=a.c[k]+b.c[k];return a;}
inline Jet operator-(Jet a,const Jet&b){for(int k=0;k<=Jet::n;k++)a.c[k]=a.c[k]-b.c[k];return a;}
inline Jet operator-(Jet a){for(auto&x:a.c)x=-x;return a;}
inline Jet operator*(const Jet&a,const Jet&b){
    Jet out;
    for(int k=0;k<=Jet::n;k++){
        I t=a.c[0]*b.c[k];
        for(int h=1;h<=k;h++)t=t+a.c[h]*b.c[k-h];
        out.c[k]=t;
    }
    return out;
}
inline Jet operator*(Jet a,double b){for(auto&x:a.c)x=b*x;return a;}
inline Jet operator*(double b,Jet a){return a*b;}
inline Jet operator*(Jet a,I b){for(auto&x:a.c)x=b*x;return a;}
inline Jet operator*(I b,Jet a){return a*b;}
inline Jet inv(const Jet&a){
    Jet b;
    b.c[0]=inv(a.c[0]);
    for(int k=1;k<=Jet::n;k++){
        I t=a.c[k]*b.c[0];
        for(int h=1;h<k;h++)t=t+a.c[h]*b.c[k-h];
        b.c[k]=-t*b.c[0];
    }
    return b;
}
inline Jet sqr(const Jet&a){Jet b=a*a;b.c[0]=sqr(a.c[0]);return b;}
inline Jet pos(Jet a){a.c[0]=pos(a.c[0]);return a;}
inline Jet rt(const Jet&a){
    Jet b;b.c[0]=rt(a.c[0]);
    I v=inv(2*b.c[0]);
    for(int k=1;k<=Jet::n;k++){
        I t=a.c[k];for(int h=1;h<k;h++)t=t-b.c[h]*b.c[k-h];
        b.c[k]=v*t;
    }
    return b;
}
inline I value(I x){return x;}
inline I value(const Jet&x){return x.c[0];}
