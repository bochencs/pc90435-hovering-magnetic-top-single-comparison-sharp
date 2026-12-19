#define CENTRAL_LIBRARY
#include "central.cpp"
struct Jacobian{
    Par b;
    template<class T>array<T,9> eval(T x,T y)const{
        auto [a,k,d]=b;
        I s=rt(a*d/(2*k));
        Geo<T> g(x,y);
        Shift<T> near(g,d);
        auto F=near.F(),L=near.L(),C=near.C(),W=near.align(b);
        T n=rt(g.norm2(W)),J=g.jac*inv(n),J3=g.w2*J*inv(sqr(n));
        auto dot=[&](V<T> v){return g.dot(W,v)*J;};
        auto tang=[&](V<T> v){return g.det(W,v);};
        array<T,3> U={tang(g.S-g.P*inv(2*s)),tang(F*(d/s)-g.P),tang(L*d)};
        array<T,3> V1={tang(-g.S),tang(-F),tang(near.diff()*(k/d))};
        array<I,3> log={inv(2*a),-inv(2*k),inv(2*d)};
        T G=dot(g.P),D=dot(F)*d,H=dot(L);
        array<T,9> out{};
        for(int col=0;col<3;col++){
            out[0+col]=U[0]*V1[col]*J3+G*(inv(2*s)*log[col]);
            out[3+col]=U[1]*V1[col]*J3-D*(inv(s)*log[col]);
            out[6+col]=U[2]*V1[col]*J3;
        }
        out[5]=out[5]+H*inv(s);
        out[8]=out[8]+dot(L-C*d);
        return out;
    }

    Arr<9> operator()(Box& box)const{
        auto [a,k,d]=b;
        Point p(box.X(),box.Y(),b);
        auto&g=p.g;
        auto F=p.near.F(),L=p.near.L(),C=p.near.C();
        I s=rt(a*d/(2*k)),J=p.jac_inv(),m=g.jac;
        auto nrm=[&](Vec v){return rt(g.norm2(v)).h;};
        auto tang=[&](Vec y){
            I b=sym(nrm(y));
            if(p.n.l<=0)return b;
            return intersect(b,rt(g.w2)*g.det(p.V0,y)/p.n);
        };
        array<I,3> U={tang(g.S-g.P*inv(2*s)),tang(F*(d/s)-g.P),tang(L*d)};
        array<I,3> V={tang(-g.S),tang(-F),tang(p.near.diff()*(k/d))};
        array<I,3> log={inv(2*a),-inv(2*k),inv(2*d)};
        I G=p.rawdot(g.P),D=p.rawdot(F)*d,H=p.rawdot(L);
        Arr<9> out{};
        for(int col=0;col<3;col++){
            out[0+col]=U[0]*V[col]*J+m*G/(2*s)*log[col];
            out[3+col]=U[1]*V[col]*J-m*D/s*log[col];
            out[6+col]=U[2]*V[col]*J;
        }
        out[5]=out[5]+m*H/s;
        out[8]=out[8]+m*p.rawdot(L-C*d);
        if(p.n.l<=0)return out;
        return gl2<9>(box,[this](auto x,auto y){return this->eval(x,y);},out,
            {1,1,240,2,1,500,1,1,450});
    }
};
int main(int argc,char**argv){
    int cap=argc>1?stoi(argv[1]):110000;
    auto b=region();
    // Enforce an integrable majorant also on cells touching the polar axis.
    auto F=[&](Box&box){
        try{return Jacobian{b}(box);}
        catch(const domain_error&e){
            if(string(e.what())!="zero direction")throw;
            Arr<9> out{};out.fill(sym(1.e33));return out;
        }
    };
    auto Y=integrate<9>(F,{.6,1.2,.0008,.18,.5,.00035,.4,.9,.0006},cap,cap);
    show("J",Y);
    for(auto z:Y.z)need(z.mag()<1.e4,"unresolved box near pole");
    I B[][3]={{rat(-247245,10000000),rat(-92809,10000000),rat(33772,10000000)},
              {rat(3615,10000000),rat(36738,10000000),rat(-220421,10000000)},
              {rat(-178277,100000),rat(-1219261,100000),rat(404495,100000)}};
    auto [a,k,d]=central();auto s=rt(a*d/(2*k));
    double tol=4.e-7;
    auto center=integrate<5>(Central<true>{central()},{tol*.2,tol,tol,tol,tol},250000);
    show("moments",center);
    auto [I0,G,C,D,dL]=center.z;
    Arr<3> z={C-G/(2*s),D/s-G,dL},r=radii();
    bool ok=true;
    for(int i=0;i<3;i++){
        I res;
        for(int l=0;l<3;l++)res=res-B[i][l]*z[l];
        cout<<i<<" absolute scaled displacement "<<res/r[i]<<"   scaled Jacobian errors ";
        I radius=(res/r[i]).mag();
        for(int j=0;j<3;j++){
            I L=double(i==j);
            for(int l=0;l<3;l++)L=L-B[i][l]*Y.z[3*l+j];
            L=L*r[j]/r[i];
            cout<<L<<" ";
            radius=radius+L.mag();
        }
        cout<<" total "<<radius<<endl;
        if(radius.h>=.0625)ok=false;
    }
    auto ss=rt(b.a*b.d/(2*b.k));
    cout<<"s "<<ss<<endl;
    need(ok,"self map");
    auto [A,K,T]=certified(); I bc=k/d,B0=K/T,S=rt(A*T/(2*K));
    I eta=1-a/(2*s)-bc*s;
    I rem=4*pi()*sqr(T-d)/sqr(1+T);
    I goal=rat(893279562,100000000);
    I excess=I0-goal*eta+(A-a)*(goal/(2*s)-C)+(B0-bc)*(goal*s-D)
       -goal*B0*sqr(S-s)/s-B0*((T-d)*dL/d+rem);
    I upper=(I0+bc*rem)/(eta-bc*sqr(S-s)/S);
    cout<<"tight s "<<S<<" G exceeds "<<goal<<" by numerator "<<excess<<"  upper "<<upper<<endl;
    need(excess.l>0 && upper.h<rat(893279572,100000000).l,"sharp bracket");
    need(S.l>rat(23799,10000).h && S.h<rat(23801,10000).l && (goal*S).l>21.25,"s and drop");
    cout<<"PASS root"<<endl;
}
