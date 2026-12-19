#include "quadrature.hpp"
struct Axis{
    I t;
    bool curve;
    template<typename T>V<T> vector(const Geo<T>&g)const{
        I d=t-1;
        Shift<T> far(g,d);
        if(curve)return far.C()*sqr(t);
        if(value(far.z).h<-.5){
            T h=far.h,h0=g.u+far.z;
            T v=sqr(g.p)*(1+g.u)+g.u*h0;
            V<T> displaced={g.u*h-3*h0*v,h-3*far.z*h0};
            return (V<T>{-2*g.u,1}-displaced*far.q5i)*inv(g.v);
        }
        return far.F()*d;
    }
    template<class T>array<T,1> eval(T x,T y)const{
        Geo<T> g(x,y);
        auto p=certified();
        Shift<T> d(g,p.d);
        V<T> v=d.align(p);
        return {g.dot(v,vector(g))*g.jac*inv(rt(g.norm2(v)))};
    }
    Arr<1> operator()(Box& b)const{
        Point g(b.X(),b.Y(),certified());
        I raw=g.rawdot(vector(g.g))*g.g.jac;
        if(g.n.l==0)return {raw};
        return gl2<1>(b,[this](auto x,auto y){return this->eval(x,y);},{raw},{1});
    }
};
#ifndef AXIS_LIBRARY
int main(int argc,char**argv){
    need(argc>=5,"axis curve tol limit t ...");
    bool curve=stoi(argv[1]);
    double tol=stod(argv[2]);
    int limit=stoi(argv[3]);
    for(int j=4;j<argc;j++){
        auto A=integrate<1>(Axis{I(stod(argv[j])),curve},{tol},limit);
        show(string(curve?"t2 C ":"D ")+argv[j],A);
    }
}
#endif
