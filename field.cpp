#define AXIS_LIBRARY
#include "axis.cpp"
void compare(long long i0,long long stop,int p,int q,double tol){
    I last;
    long long prev=i0;
    bool first=true;
    for(long long i=i0;;i=min(stop,i*p/q)){
        I t=rat(i,10000);
        auto z=integrate<1>(Axis{t,false},{tol},75000);
        cout<<"D "<<i<<" "<<z.z[0]<<" cells "<<z.cells;
        if(i==1)need(z.z[0].h<7,"origin");
        if(!first){
            I error=pi()*sqr(rat(i-prev,prev));
            I upper=I(max(z.z[0].h,last.h))+error;
            cout<<" bound "<<upper.h;
            need(upper.h<21.25,"field drop");
        }
        cout<<endl;
        if(i==stop)break;
        first=false;
        prev=i;
        last=z.z[0];
        need(i*p/q>i,"grid");
    }
}
void curve(){
    I last;
    for(int i=25;i<=40;i++){
        auto z=integrate<1>(Axis{I(i),true},{.015},25000);
        I C=z.z[0]/I(i*i);
        cout<<"C "<<i<<" "<<C<<" cells "<<z.cells;
        if(i>25){
            I error=9*pi()/sqr(sqr(I(i-1)));
            I both=I(min(C.l,last.l),max(C.h,last.h))+sym(error.h);
            cout<<" interval "<<both;
            need(both.l>0,"convexity");
            if(i==31||i==32)need(both.h<rat(4,1000).l,"local curvature");
        }
        last=C;
        cout<<endl;
    }
}
int main(){
    cout<<setprecision(12);
    compare(1,20000,2,1,.08);
    compare(20000,60000,3,2,.06);
    compare(60000,140000,5,4,.035);
    compare(140000,210000,11,10,.012);
    compare(210000,250000,21,20,.004);
    curve();
    compare(400000,640000,11,10,.004);
    compare(640000,2000000,5,4,.02);
    compare(2000000,10000000,3,2,.08);
    compare(10000000,4000000000LL,2,1,.2);
    cout<<"PASS axis [0.0001,400000]"<<endl;
}
