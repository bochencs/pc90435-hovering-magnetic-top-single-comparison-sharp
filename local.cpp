#include "quadrature.hpp"
struct Error{
    Par b;
    I D;
    Arr<1> operator()(Box&box)const{
        Point p(box.X(),box.Y(),b);
        Shift<I> test(p.g,D);
        Vec y=test.diff()*(36*b.k/D);
        // Each dyadic c is a free tangent rescaling. Existence of an optimal c is not assumed.
        double c=0;
        I J=p.jac_inv();
        if(p.n.l>0)c=clamp((p.g.dot(y,p.V0)/sqr(p.n)).mid(),-4.,4.);
        I residual=p.g.norm2(y-p.V0*I(c))*J/(2*(1-abs(c)*rat(21,1000)));
        // c=0 is also available.
        I basic=p.g.norm2(y)*J*.5;
        return {I(0,min(residual.h,basic.h))};
    }
};
int main(int argc,char**argv){
    int reps=argc>1?stoi(argv[1]):12;
    int cells=argc>2?stoi(argv[2]):160000;
    auto b=certified();auto [a,k,d]=b;
    I s=rt(a*d/(2*k)),B=k/d,h=sym(rat(21,1000).h),goal=rat(893276,100000);
    I margin=goal*(B*36/(d+36*h)-B/(s+h));
    I cost=k/(d+36*h)*648*rat(4,1000);
    cout<<setprecision(12)<<"margin "<<margin<<" curvature cost bound "<<cost<<" allowed "<<margin-cost<<endl;
    need((I(1)-a/(2*(s+h))-(s+h)*k/(d+36*h)).l>0,"eta");
    bool ok=true;
    for(int i=0;i<reps;i++){
        I t=d+36*rat(21,1000)*(I(2*i,2*i+2)/reps-1);
        auto F=[&](Box&box){
            try{return Error{b,t}(box);}
            catch(const domain_error&e){
                if(string(e.what())!="zero direction")throw;
                return Arr<1>{I(0,1.e33)};
            }
        };
        auto z=integrate<1>(F,{.00001},cells,cells);
        cout<<i<<" "<<t<<" "<<z.cells<<" "<<z.z[0].h<<endl;
        if(!(z.z[0].h<(margin-cost).l && z.z[0].h<rat(11,100).l))ok=false;
    }
    need(ok,"local upper");
    cout<<"PASS local curvature reduction. Need C(1+t) < .004 on displayed range."<<endl;
}
