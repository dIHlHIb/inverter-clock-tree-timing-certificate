// Units V, ps, fF, fC, mA. Arguments of mv are in mV.
#include "law.hpp"
#include <iomanip>
#include <functional>
#include <sstream>
B mv(int l,int h){return B(l,h)/1000;}
B mv(int x){return mv(x,x);}
ostream& operator<<(ostream& out,B v){return out<<"["<<v.lo<<","<<v.hi<<"]";}
struct Limits {
    B id,ig,is,qd,qg,qs,net;
    B dd,dg,ds,gd,gg,sd,sg,ss;
    B& at(int i){return *array<B*,15>{&id,&ig,&is,&qd,&qg,&qs,&net,&dd,&dg,&ds,&gd,&gg,&sd,&sg,&ss}.at(i);}
    void add(Limits a){for(int i=0;i<15;i++)at(i)=hull(at(i),a.at(i));}
};
Limits inspect(int k,Box box){
    bool got=false;Limits out;
    auto visit=[&](const Four& f,Box b,Point o){
        auto c=full(f.core,b,o);
        auto &d=f.q[0],&g=f.q[1],&s=f.q[2];
        Limits r{current(f,0,c),f.rest[1],current(f,2,c),full(d,b,o),full(g,b,o),full(s,b,o),
            f.rest[0]+f.rest[2],d.p[0],d.p[1],d.p[2],g.p[0],g.p[1],s.p[0],s.p[1],s.p[2]};
        if(got)out.add(r);else out=r;
        got=true;
    };
    pieces(k,box,visit);require(got,"missing piece");return out;
}
template<class F> void bisect(Box b,F f,int j=-1){
    if(j<0){
        j=0;
        for(int i:{1,2})if(width(b[i])>width(b[j]))j=i;
    }
    if(width(b[j])<1e-7)throw logic_error("depth");
    Box c=b;c[j].lo=b[j].hi=b[j].mid();
    f(b);f(c);
}
Limits sweep(int k,Box b,double d,double g,double s){
    auto a=b;
    double pitch[]={d,g,s};
    int j=0;
    for(int i:{1,2})if(width(a[i])/pitch[i]>width(a[j])/pitch[j])j=i;
    if(width(a[j])<pitch[j])try{return inspect(k,b);}catch(runtime_error&){j=-1;}
    bool first=true;Limits out;
    bisect(b,[&](Box q){auto m=sweep(k,q,d,g,s);if(first)out=m;else out.add(m);first=false;},j);
    return out;
}
const B off=mv(-30,30),V=mv(950,1050);
