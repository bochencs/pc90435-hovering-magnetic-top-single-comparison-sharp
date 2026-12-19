#pragma once
#include "interval.hpp"
template<typename T>struct V {
    T r,t; // coordinates (r, w*t) in the meridional frame
    V operator+(const V&b)const{return {r+b.r,t+b.t};}
    V operator-(const V&b)const{return {r-b.r,t-b.t};}
    V operator*(const T&b)const{return {r*b,t*b};}
    V operator-()const{return {-r,-t};}
};
using Vec=V<I>;
struct Par{I a,k,d;}; // k=b*d
inline Par central(){return {rat(380939343,1000000000),rat(100600314,100000000),rat(29916580,1000000)};}
inline array<I,3> radii(){return {rat(1,100000),rat(4,1000000),rat(4,1000)};}
inline Par region(){
    auto [a,k,d]=central();auto r=radii();
    return {a+sym(r[0].h),k+sym(r[1].h),d+sym(r[2].h)};
}
template<typename T>struct Geo{
    T p,u,u2,w2,v,jac,j0;
    V<T> P,S;
    Geo(T x,T y):p(x){
       u=pos(1-sqr(p));u2=sqr(u);w2=pos(sqr(p)*(2-sqr(p)));
       v=u*sqr(y)*y;j0=6*u*sqr(y);jac=p*j0;
       P={3-9*u2,6*u};
       S={12*v*u*(3-5*u2),9*v*(5*u2-1)};
    }
    T dot(V<T>a,V<T>b) const {return a.r*b.r+w2*a.t*b.t;}
    T norm2(V<T>a)const{return pos(sqr(a.r)+w2*sqr(a.t));}
    T det(V<T>a,V<T>b)const{return a.r*b.t-a.t*b.r;}
};
template<typename T>struct Shift{
    const Geo<T>& g;
    T z,h,q,q5i;
    Shift(const Geo<T>&base,I d):g(base){
       z=base.v*d;
       h=d.l>=0? 1+z*(2*g.u+z):sqr(1+z)-2*z*sqr(g.p);
       q=rt(h);q5i=inv(sqr(h)*q);
    }
    V<T> F()const{ // W_d/d
       T u=g.u;
       T H=(2*u+z)*(q*h+q+inv(q+1));
       return V<T>{3+g.u2+2*u*(z-H),H+u+2*z}*q5i;
    }
    V<T> small()const{ // (F-P)/z
       T u=g.u,iq=inv(q+1);
       T H=(2*u+z)*(q*h+q+iq);
       T Q=2.5+sqr(2*u+z)*iq*(h+q+2-.5*iq);
       return (V<T>{2*u*(1-Q),Q+2}-g.P*H)*q5i;
    }
    V<T> L()const{
       T u=g.u,s=g.u2;
       return (g.P+V<T>{-3*u*(s+5)-z*(6*s+12+z*(6*u)),9-3*s-6*z*(u+z)}*z)*(q5i*inv(h));
    }
    V<T> C()const{
       T u=g.u,s=g.u2;
       return V<T>{12*u*(3-5*s)+z*((45-s*(126+15*s))-z*(36*u*(s+3)+z*(36*s+60+24*z*u))),
                   9*(5*s-1)+z*(u*(99-15*s)+z*(72-36*s-z*(36*u+24*z)))}*(g.v*q5i*inv(sqr(h)));
    }
    V<T> align(Par b)const{
       V<T> v;
       if(value(z).h<=.125){
           v=g.P*(I(1)-b.k)-small()*(z*b.k);
       }else v=g.P-F()*b.k;
       return v-g.S*b.a;
    }
    V<T> diff()const{ // F-L
       if(value(z).h>.125)return F()-L();
       T u=g.u,s=g.u2;
       T H7=(2*u+z)*(q*sqr(h)+q*h+q+inv(q+1));
       V<T> lp={-3*u*(s+5)-z*(6*s+12+z*(6*u)),9-3*s-6*z*(u+z)};
       return (small()-(lp-g.P*H7)*(q5i*inv(h)))*z;
    }
};
struct Point {
    Geo<I> g;
    Shift<I> near;
    Vec V0;
    I n;
    Point(I x,I y,Par b):g(x,y),near(g,b.d),V0(near.align(b)),n(rt(g.norm2(V0))){}
    I rawdot(Vec a)const{
        double m=rt(g.norm2(a)).h;
        if(n.l<=0)return sym(m);
        return intersect(g.dot(V0,a)/n,sym(m));
    }
    I jac_inv()const{ // jac / |V0|, using a bound which is regular even at polar zeros
        I out;
        if(n.l>0)out=g.jac/n;
        else if(V0.t.mig()==0)throw domain_error("zero direction");
        if(V0.t.mig()>0){
            I r=g.j0/(rt(2-sqr(g.p))*V0.t.mig());
            out={n.l>0?max(0.,out.l):0.,n.l>0?min(r.h,out.h):r.h};
        }
        return out;
    }
};
inline Par certified(){
    auto [a,k,d]=central();auto r=radii();
    return {a+sym(r[0].h/16),k+sym(r[1].h/16),d+sym(r[2].h/16)};
}
