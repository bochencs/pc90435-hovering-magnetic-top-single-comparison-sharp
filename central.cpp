#include "quadrature.hpp"
template<bool all>struct Central{
    Par b;
    static constexpr int N=all?5:1;
    template<class T>array<T,N> eval(T x,T y)const{
        Geo<T> g(x,y);
        Shift<T> d(g,b.d);
        V<T> v=d.align(b);
        T n=rt(g.norm2(v));
        if constexpr(!all)return {n*g.jac};
        else{
            auto m=v*(g.jac*inv(n));
            return {n*g.jac,g.dot(m,g.P),g.dot(m,g.S),g.dot(m,d.F())*b.d,g.dot(m,d.L())*b.d};
        }
    }
    Arr<N> operator()(Box& box)const{
        Point u(box.X(),box.Y(),b);
        Arr<N> v;
        v[0]=u.n*u.g.jac;
        if constexpr(all){
            v[1]=u.rawdot(u.g.P)*u.g.jac;
            v[2]=u.rawdot(u.g.S)*u.g.jac;
            v[3]=u.rawdot(u.near.F())*b.d*u.g.jac;
            v[4]=u.rawdot(u.near.L())*b.d*u.g.jac;
        }
        if(u.n.l<=0)return v;
        array<double,N> w{};
        w.fill(1);w[0]=8;
        return gl2<N>(box,[this](auto x,auto y){return this->eval(x,y);},v,w);
    }
};
#ifndef CENTRAL_LIBRARY
int main(int argc,char**argv){
    double tol=argc>1?stod(argv[1]):1.e-6;
    int cap=argc>2?stoi(argv[2]):100000;
    auto c=integrate<5>(Central<true>{central()},{tol*.2,tol,tol,tol,tol},cap);
    show("center I G C D dL",c);
    auto [I0,G,C,D,dL]=c.z;auto [a,k,d]=central();auto s=rt(a*d/(2*k));
    cout<<"residual "<<C-G/(2*s)<<" "<<D/s-G<<" "<<dL<<endl;
}
#endif
