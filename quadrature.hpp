#pragma once
#include "kernels.hpp"
#include <queue>
#include <string>
#include <ctime>
struct Box {
    double x,y,h,g;
    int dir=0;
    I X()const{return {x-h,x+h};}
    I Y()const{return {y-g,y+g};}
    void check()const{
        // dyadic centers, half-widths and boundaries are exact at these depths
        need(min(h,g)>=0x1p-49&&x>=h&&y>=g&&x+h<=1&&y+g<=1,"depth");
    }
};
template<int N>using Arr=array<I,N>;
template<int N>struct Item{
    Box b;
    Arr<N> w;
    double score;
    bool operator<(const Item&a)const{return score<a.score;}
};
template<int N>struct Totals{
    Arr<N> z{};
    long long cells=0;
};
template<int N,typename Fn>
Totals<N> integrate(const Fn& f,array<double,N> tol,int limit=600000,int min_cells=0){
    priority_queue<Item<N>> todo;
    Totals<N> result;
    array<double,N> approx{};
    auto add=[&](Box b){
        b.check();auto val=f(b);
        double score=0;
        for(int i=0;i<N;i++){
            val[i]=val[i]*(4*b.h*b.g);
            score=max(score,val[i].wid()/tol[i]);
            approx[i]+=val[i].wid();
        }
        todo.push({b,val,score});
    };
    add({.5,.5,.5,.5});
    auto done=[&](){for(int i=0;i<N;i++)if(approx[i]>tol[i])return false;return true;};
    while(todo.size()<size_t(limit)){
        if(todo.size()>=size_t(min_cells)&&done()){
            auto check=todo;
            approx.fill(0);
            while(!check.empty()){
                for(int i=0;i<N;i++)approx[i]+=check.top().w[i].wid();
                check.pop();
            }
            if(done())break;
        }
        Item<N> t=todo.top();todo.pop();
        for(int i=0;i<N;i++)approx[i]-=t.w[i].wid();
        auto [x,y,h,g,dir]=t.b;
        if(!dir)dir=h>=g?1:2;
        if(dir==1){
            add({x-h*.5,y,.5*h,g});add({x+h*.5,y,.5*h,g});
        }else{
            add({x,y-g*.5,h,.5*g});add({x,y+g*.5,h,.5*g});
        }
    }
    result.cells=todo.size();
    while(!todo.empty()){
        for(int i=0;i<N;i++)result.z[i]=result.z[i]+todo.top().w[i];
        todo.pop();
    }
    for(auto& v:result.z)v=v*(2*pi());
    return result;
}
template<int N>void show(string name,Totals<N> z){
    cout<<setprecision(14)<<name<<" cells "<<z.cells<<" cpu "<<double(clock())/CLOCKS_PER_SEC<<"\n";
    for(int i=0;i<N;i++)cout<<" "<<i<<" "<<z.z[i]<<" width "<<z.z[i].wid()<<"\n";
    cout.flush();
}
template<int N,typename Fn>
Arr<N> gl2(Box& b,const Fn&fn,Arr<N> direct, array<double,N> weights){
    Jet a=var(b.X()),c=var(b.Y());
    auto dx=fn(a,Jet(b.Y())),dy=fn(Jet(b.X()),c);
    Arr<N> sum{};
    double ex=0,ey=0;
    I ox=rt(rat(1,3))*b.h,oy=rt(rat(1,3))*b.g;
    for(double i:{-1.,1.})for(double j:{-1.,1.}){
        auto vals=fn(b.x+i*ox,b.y+j*oy);
        for(int l=0;l<N;l++)sum[l]=sum[l]+vals[l];
    }
    for(int i=0;i<N;i++){
        I X=dx[i].c[4]*sqr(sqr(I(b.h))),Y=dy[i].c[4]*sqr(sqr(I(b.g)));
        I err=rat(4,45)*(X+Y);
        direct[i]=intersect(direct[i],sum[i]*.25+err);
        ex=max(ex,X.mag()*weights[i]);
        ey=max(ey,Y.mag()*weights[i]);
    }
    if(b.h<.03125*b.g)b.dir=2;
    else if(b.g<.03125*b.h)b.dir=1;
    else b.dir=ex>ey?1:2;
    return direct;
}
