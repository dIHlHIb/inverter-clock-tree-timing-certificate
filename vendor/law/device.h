// Adapted from capacity/src at 42059ab5 (MIT, dIHlHIb). See LICENSE.
#pragma once
// Constants and helper functions of the transistor law, transcribed from the
// BSIM4 4.8 equations (no BSIM source code is included here). The optional build
// reads the 95 pinned parameter pairs from standard input.
#include "clip.h"
// Quantities in SI up to the final terminal conversion.
const B pi0=dec(3.14159265358979323846), epsSi=dec(1.03594e-10), qe=dec(1.60219e-19);
#include <cstdlib>
#include <string>
inline int input(const char* name){
    auto s=std::getenv(name);
    require(s,"missing temperature endpoint");
    return std::stoi(s);
}
const B Tcell(input("TL"),input("TH"));
const B Tk=dec(273.15)+Tcell, thermal=dec(8.617087e-5)*Tk;
const B thermal0=dec(8.617087e-5)*dec(300.15), tiny=dec(1.713908431e-15), large=dec(5.834617425e14);
inline B atanSmall(B x){
    require(x.mag()<.051,"atan");
    B u=0;
    for(int i=15;i>0;i-=2)u=inv(i)-sq(x)*u;
    return x*u+sym(1e-22);
}
template<class T> T theta(const T &z){
    require(range(z).hi<34,"theta cutoff");
    T e=ex(-z);return e/(sq(1-e)+2*tiny*e);
}
// Read the same binary64 numbers once without embedding any card in the build.
inline double param(bool n, int i) {
    struct Input {
        double table[95][2];
        Input() {
            for(auto &z:table) require(std::scanf("%la %la",&z[0],&z[1])==2,"parameters");
        }
    };
    static Input data;
    return data.table[i][!n];
}
struct Device {
    bool nmos;
    B sign,thresholdEdit;
    B toxe=dec(param(nmos,0));
    B toxp=dec(param(nmos,1));
    B epsrox=dec(param(nmos,2));
    B wint=dec(param(nmos,3));
    B lint=dec(param(nmos,4));
    B xl=dec(param(nmos,5));
    B vth0=dec(param(nmos,6));
    B k1=dec(param(nmos,7));
    B k2=dec(param(nmos,8));
    B dvt1=dec(param(nmos,9));
    B dvt2=dec(param(nmos,10));
    B dsub=dec(param(nmos,11));
    B minv=dec(param(nmos,12));
    B dvtp0=dec(param(nmos,13));
    B dvtp1=dec(param(nmos,14));
    B xj=dec(param(nmos,15));
    B ngate=dec(param(nmos,16));
    B ndep=dec(param(nmos,17));
    B nsd=dec(param(nmos,18));
    B voff=dec(param(nmos,19));
    B nfactor=dec(param(nmos,20));
    B eta0=dec(param(nmos,21));
    B vfb=dec(param(nmos,22));
    B u0=dec(param(nmos,23));
    B ua=dec(param(nmos,24));
    B ub=dec(param(nmos,25));
    B vsat=dec(param(nmos,26));
    B ags=dec(param(nmos,27));
    B keta=dec(param(nmos,28));
    B pclm=dec(param(nmos,29));
    B pdiblc1=dec(param(nmos,30));
    B pdiblc2=dec(param(nmos,31));
    B pdiblcb=dec(param(nmos,32));
    B drout=dec(param(nmos,33));
    B pvag=dec(param(nmos,34));
    B delta=dec(param(nmos,35));
    B pscbe1=dec(param(nmos,36));
    B pscbe2=dec(param(nmos,37));
    B fprout=dec(param(nmos,38));
    B pdits=dec(param(nmos,39));
    B pditsd=dec(param(nmos,40));
    B pditsl=dec(param(nmos,41));
    B rdsw=dec(param(nmos,42));
    B alpha0=dec(param(nmos,43));
    B alpha1=dec(param(nmos,44));
    B beta0=dec(param(nmos,45));
    B agidl=dec(param(nmos,46));
    B bgidl=dec(param(nmos,47));
    B egidl=dec(param(nmos,48));
    B aigc=dec(param(nmos,49));
    B bigc=dec(param(nmos,50));
    B cigc=dec(param(nmos,51));
    B aigsd=dec(param(nmos,52));
    B bigsd=dec(param(nmos,53));
    B cigsd=dec(param(nmos,54));
    B cgdo=dec(param(nmos,55));
    B cgdl=dec(param(nmos,56));
    B ckappad=dec(param(nmos,57));
    B moin=dec(param(nmos,58));
    B voffcv=dec(param(nmos,59));
    B jsd=dec(param(nmos,60));
    B jswd=dec(param(nmos,61));
    B jswgd=dec(param(nmos,62));
    B cjd=dec(param(nmos,63));
    B cjswd=dec(param(nmos,64));
    B cjswgd=dec(param(nmos,65));
    B mjswd=dec(param(nmos,66));
    B acde=dec(param(nmos,67));
    B cgbo=dec(param(nmos,68));
    B aigbacc=dec(param(nmos,69));
    B bigbacc=dec(param(nmos,70));
    B cigbacc=dec(param(nmos,71));
    B aigbinv=dec(param(nmos,72));
    B bigbinv=dec(param(nmos,73));
    B cigbinv=dec(param(nmos,74));
    B nigbacc=dec(param(nmos,75));
    B nigbinv=dec(param(nmos,76));
    B eigbinv=dec(param(nmos,77));
    B cjs=dec(param(nmos,78));
    B cjsws=dec(param(nmos,79));
    B cjswgs=dec(param(nmos,80));
    B kt1=dec(param(nmos,81));
    B kt1l=dec(param(nmos,82));
    B kt2=dec(param(nmos,83));
    B ute=dec(param(nmos,84));
    B ua1=dec(param(nmos,85));
    B ub1=dec(param(nmos,86));
    B uc1=dec(param(nmos,87));
    B at=dec(param(nmos,88));
    B prt=dec(param(nmos,89));
    B tpb=dec(param(nmos,90));
    B tcj=dec(param(nmos,91));
    B tpbsw=dec(param(nmos,92));
    B tcjsw=dec(param(nmos,93));
    B xtid=dec(param(nmos,94));
    B W=dec(1e-6)-2*wint,L=dec(45e-9)+xl-2*lint,ox=epsrox*dec(8.85418e-12);
    B cox=ox/toxe,cp=ox/toxp;
    B temp=dec(300.15),Eg=dec(1.16)-dec(.000702)*sq(temp)/(temp+1108);
    B ni=dec(1.45e10)*ex(dec(21.5565981)-Eg/(2*thermal0));
    B phi=thermal0*ln(ndep/ni)+dec(.4),sphi=root(phi),vb=thermal0*ln(nsd*ndep/sq(ni));
    B xd=root(2*epsSi*phi/(qe*ndep*1000000)),scale=L/root(epsSi*xd/cox);
    B shift=sign*(vth0+thresholdEdit), polyStart=vfb+phi,vt2=4*(shift-polyStart);
    B eta=eta0*theta(dsub*scale),out=pdiblc1*theta(drout*scale)+pdiblc2;
    B flat=shift-theta(dvt1*scale)*(vb-phi)-phi-k1*sphi;
    B edge=thermal0*ln(ngate/nsd),polyK=1000000*qe*epsSi*ngate/sq(cox);
    B m=.5+atanSmall(minv)/pi0,lit=root(3*xj*toxe),bulkCV=1+power(dec(1e-7)/L,dec(.6));
    B rs=.5*rdsw*(1+root(dec(1.01))),vel=W*vsat*cox*rs;
    B fringe=2*ox/pi0*ln(1+dec(.4e-6)/toxe);
    B area=dec(1e-13),width=dec(1e-6),per=dec(1.3e-6)-width;
    B is=area*jsd+per*jswd+width*jswgd,bot=area*cjd,side=per*cjswd+width*cjswgd;
    B pre=dec(nmos?4.97232e-7:3.42537e-7)*W/sq(toxe),barrier=-dec(nmos?7.45669e11:1.16645e12)*toxe;
    B debye=root(epsSi*thermal0/(qe*ndep*1000000))/3;
    B ac=acde*power(ndep/dec(2e16),-.25)/(100000000*toxp);
    B kt,kb,uc,pb,psw;
    Device(bool n,B change=0,B C=Tcell):nmos(n),sign(n?1:-1),thresholdEdit(change){
        if(!n)vt2=0;
        // Only this block depends on the supplied Celsius interval C.
        const B kelvin=dec(273.15)+C, dt=C-27, ratio=kelvin/temp;
        const B x=dt/temp, v=dec(8.617087e-5)*kelvin;
        kt=(kt1+kt1l/L)*x; kb=kt2*x; flat=flat+kt;
        u0=u0*power(ratio,ute); ua=ua+ua1*x; ub=ub+ub1*x; uc=uc1*x;
        vsat=vsat-at*x;
        rs=.5*(rdsw+prt*x)*(1+root(dec(1.01)));
        vel=W*vsat*cox*rs;
        const B bandgap=dec(1.16)-dec(.000702)*sq(kelvin)/(kelvin+1108);
        const B mult=ex(Eg/thermal0-bandgap/v+xtid*ln(ratio));
        for(B* z : {&jsd,&jswd,&jswgd}) *z=(*z)*mult;
        is=area*jsd+per*jswd+width*jswgd;
        pb=1-tpb*dt; psw=1-tpbsw*dt;
        for(B* z : {&bot,&cjs}) *z=(*z)*(1+tcj*dt);
        for(B* z : {&side,&cjsws,&cjswgs}) *z=(*z)*(1+tcjsw*dt);
        for(B z : {pb,psw,bot,side,cjs,cjsws,cjswgs,vsat,u0,rs,mjswd,1-mjswd})
            require(z.lo>0,"thermal domain");
        require((n?shift-polyStart:polyStart-shift).lo>0 && flat.hi<0,"fixed selectors");
    }
};

template<class T> T depleted(T g,const Device& c){
    T a=pos(g-c.polyStart);
    T loss=2*sq(a/c.polyK)*c.polyK/sq(1+root(1+2*a/c.polyK));
    // Rationalize the smooth cap at 1.12 V. At a=0 the loss is identically zero.
    T h=dec(1.07)-loss;
    return g-2*dec(1.12)*loss/(dec(2.24)-h+root(sq(h)+dec(.224)));
}
template<class T> T satFrac(T d,T sat,B delta){
    return 2*d/(sat+d+delta+root(sq(sat-d-delta)+4*delta*sat));
}
template<class T> T checkedExp(T z){
    // The effective overdrive uses the smooth exponential throughout.
    return ex(z);
}
template<class T> T centroid(const Device& c,T g){
    T thickness=dec(1.9e-9)/(1+power((g+c.vt2)/(200000000*c.toxp),dec(.7)));
    return c.cp/(1+(c.cp/epsSi)*thickness);
}
