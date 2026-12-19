#define CENTRAL_LIBRARY
#include "central.cpp"
struct Row{int l,h;long long a,b,d;};
Row rows[]={
// s in thousandths, a b d in 10^-8. First four coarse triples and last triple: proposal §6.
 {150,250,14000000,230000000,45000000},
 {250,520,25000000,100000000,110000000},
 {520,980,32000000,45000000,240000000},
 {980,1700,36700000,14000000,750000000},
 {1700,2200,37599220,5168972,1956122000LL},
 {2200,2320,37960470,3814691,2640413000LL},
 {2320,2360,38056740,3486068,2886735000LL},
 {2400,2450,38130840,3243076,3101016000LL},
 {2450,2690,38254690,2856954,3516592000LL},
 {2690,3400,38615850,1880305,5330457000LL},
 {3400,0,42400000,0,0}
};
int main(){
    for(auto r:rows){
        I a=rat(r.a,100000000),b=rat(r.b,100000000),d=rat(r.d,100000000);
        I goal=rat(893276,100000);
        auto rhs=[=](I s){return goal*(1-a/(2*s)-b*s);};
        double bound=rhs(rat(r.l,1000)).l;
        if(r.h)bound=min(bound,rhs(rat(r.h,1000)).l);
        else need(r.b==0,"infinite row");
        double tol=(r.l==2320||r.l==2400)?1.e-6:1.e-5;
        auto z=integrate<1>(Central<false>{{a,b*d,d}},{tol});
        cout<<setprecision(14)<<r.l<<" "<<r.h<<" "<<z.cells<<" "<<z.z[0]<<" < "<<bound<<endl;
        need(z.z[0].h<bound,"comparison");
    }
    need((rat(3,10)*8*pi()).h<rat(893276,100000).l,"short ratios");
    cout<<"PASS outside [2.36,2.4]"<<endl;
}
