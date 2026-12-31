// Numerical point evaluation for the independent stress test.
// Equations and symbols adapted from vendor/law (see vendor/law/LICENSE).
// 27 C. Physical units V, ps, mA, fF. Forward derivatives only for charges.
#pragma once
#include <cmath>
#include <algorithm>
#include <cstdio>
#include <stdexcept>
struct Dual {
    double v,x,y;
    Dual(double a=0,double b=0,double c=0):v(a),x(b),y(c){}
};
inline Dual operator+(Dual a,Dual b){return {a.v+b.v,a.x+b.x,a.y+b.y};}
inline Dual operator-(Dual a){return {-a.v,-a.x,-a.y};}
inline Dual operator-(Dual a,Dual b){return a+(-b);}
inline Dual operator*(Dual a,Dual b){
    return {a.v*b.v,a.v*b.x+b.v*a.x,a.v*b.y+b.v*a.y};
}
inline Dual operator/(Dual a,Dual b){
    double w=1/b.v, r=a.v*w;
    return {r,(a.x-r*b.x)*w,(a.y-r*b.y)*w};
}
inline Dual compose(Dual a,double v,double slope){return {v,slope*a.x,slope*a.y};}
inline Dual rt(Dual a){double r=sqrt(a.v);return compose(a,r,0.5/r);}
inline Dual expd(Dual a){double r=exp(a.v);return compose(a,r,r);}
inline Dual logplus(Dual a){return compose(a,log1p(a.v),1/(1+a.v));}
inline Dual powerD(Dual a,double p){double r=pow(a.v,p);return compose(a,r,p*r/a.v);}
template<class T> inline T square(T a){return a*a;}
inline double clip(double a){return a>34?5.834617425e14:(a< -34?1.713908431e-15:exp(a));}
struct Pins { double id,ig,dd,dg,gd,gg,qd,qg; };
struct Transistor {
    const double *p;
    bool n;
    static constexpr double si=1.03594e-10,q=1.60219e-19,kt=8.617087e-5*300.15;
    static double theta(double z){double w=exp(-z);return w/(square(1-w)+2*1.713908431e-15*w);}
    double W=1e-6-2*p[3],L=45e-9+p[5]-2*p[4],eo=8.85418e-12*p[2],ox=eo/p[0],cp=eo/p[1],
        ni=1.45e10*exp(21.5565981-(1.16-.000702*square(300.15)/1408.15)/(2*kt)),
        phi=kt*log(p[17]/ni)+.4, rphi=sqrt(phi), built=kt*log(p[18]*p[17]/square(ni)),
        xd=sqrt(2*si*phi/(q*p[17]*1e6)),scale=L/sqrt(si*xd/ox),v0=(n?1:-1)*p[6],
        flat=v0-theta(p[9]*scale)*(built-phi)-phi-p[7]*rphi,
        poly=1e6*q*si*p[16]/square(ox),eta=p[21]*theta(p[11]*scale),
        rout=p[30]*theta(p[33]*scale)+p[31],rs=.5*p[42]*(1+sqrt(1.01)),vel=W*p[26]*ox*rs,
        deb=sqrt(si*kt/(q*p[17]*1e6))/3,ac=p[67]*pow(p[17]/2e16,-.25)/(1e8*p[1]),
        fringe=2*eo/M_PI*log1p(.4e-6/p[0]),m=.5+atan(p[12])/M_PI,
        cv=1+pow(1e-7/L,.6),lit=sqrt(3*p[15]*p[0]),edge=kt*log(p[16]/p[18]),
        pre=(n?4.97232e-7:3.42537e-7)*W/square(p[0]),bar=-(n?7.45669e11:1.16645e12)*p[0];
    Transistor(const double *w,bool isN):p(w),n(isN){}
    Dual polyGate(Dual a) const {
        Dual v=a-p[22]-phi;
        if(v.v<=0)return a;
        Dual d=2*square(v/(1+rt(1+2*v/poly)))/poly;
        return a-2*1.12*d/(1.17+d+rt(square(1.07-d)+.224));
    }
    Pins eval(double drain,double gate) const {
        Dual D(drain,1,0),G(gate,0,1);
        bool reverse=drain<0;
        Dual d=reverse?-D:D, vb=reverse?-D:Dual(0);
        Dual g=polyGate(G+vb);
        Dual a=vb+29.999, b1=60*vb/(60-a+rt(square(a)+.12));
        Dual t=.95*phi-b1-.001;
        Dual b=1.9*phi*b1/(1.9*phi-t+rt(square(t)+.0038*phi));
        Dual r=rt(phi-b),dep=xd*r/rphi, nf=1+p[20]*si/(dep*ox),swing=nf*kt;
        Dual k=expd(-p[9]*scale*rt(xd/dep)/(1+p[10]*b));
        Dual vt=v0+p[7]*(r-rphi)-p[8]*b-(built-phi)*k/(square(1-k)+2*1.713908431e-15*k)
                -eta*d+swing*logplus(p[13]/L*(1+expd(-p[14]*d)));
        auto effective=[&](double f,double off){
            Dual x=g-vt;
            return swing*logplus(expd(f*x/swing))/(f+nf*ox*xd/si*expd((off-(1-f)*x)/swing));
        };
        Dual v=effective(.5,p[59]),geo=L/(L+2*rt(p[15]*dep)),bk=.5*p[7]/r+p[8];
        Dual first=1+bk*geo,fac=1+p[28]*b,acv=cv*first/fac;
        auto centroid=[&](Dual val){
            Dual z=(val+(n?4*(v0-p[22]-phi):0))/(2e8*p[1]);
            return cp/(1+cp/si*1.9e-9/(1+powerD(z,.7)));
        };
        Dual dr=v-kt*logplus(v*(2*p[7]*rphi+v)/(p[58]*kt*square(p[7])))-.001;
        Dual root=rt(square(dr)+.004*v),drive=dr.v>0?.5*(dr+root):.002*v/(root-dr);
        Dual sat=drive/acv, f=2*d/(sat+d+.02+rt(square(sat-d-.02)+.08*sat));
        Dual z=1-f*.5,unit=z+square(f)/(12*z);
        Dual src=.5*(1+f*(-4./3+f*(2./3-2./15*f)))/square(z);
        Dual charge=W*L*centroid(v)*drive;
        auto overlap=[&](Dual h){
            Dual j=h+.02,neg=.5*(j-rt(square(j)+.08));
            return W*((p[55]+fringe+p[56])*h-p[56]*(neg+.5*p[57]*(rt(1-4*neg/p[57])-1)));
        };
        auto junction=[&](double grade){
            return reverse?D*(1-.5*grade*D):(powerD(1+D,1-grade)-1)/(1-grade);
        };
        Dual jd=1e-13*p[63]*junction(.5)+(.3e-6*p[64]+1e-6*p[65])*junction(p[66]);
        Dual od=overlap(G-D),qd=jd-od-charge*(reverse?src:unit-src);
        Dual u0=g-b-flat,fb=-u0-.02,drop=.5*(fb+rt(square(fb)-.08*flat));
        double link=.001*p[1];
        Dual h=deb-deb*expd(ac*u0)-link;
        Dual thick=deb-.5*(h+rt(square(h)+4*link*deb));
        auto sub=[&](Dual x){return p[7]*(rt(.25*square(p[7])+u0+drop-x)-.5*p[7]);};
        Dual qg=W*L*cp/(1+cp*thick/si)*(sub(v)-drop)+charge*(1-(1-unit)/acv)+od+overlap(G)+p[68]*L*G;
        double u=effective(m,p[19]).v,bulk=(first.v-bk.v*p[27]*pow(geo.v,3)*u)/fac.v;
        double field=(u+2*vt.v)/p[0],mu=p[23]/(1+field*(p[24]+field*p[25])),
            el=2*p[26]*L/mu,w=u+2*kt,lin=w+bulk*el+3*vel*bulk*w,free=w*(el+2*vel*w),
            vs=2*free/(lin+sqrt(square(lin)-4*vel*square(bulk)*free)),
            ds=2*d.v*vs/(vs+d.v+p[35]+sqrt(square(vs-d.v-p[35])+4*p[35]*vs)),diff=d.v-ds,
            va=(el+vs+2*vel*u*(1-.5*bulk*vs/w))/(1+bulk*vel),
            gc=mu*centroid(u).v*W/L*u*(1-.5*ds*bulk/w)/(1+ds/el),gl=gc/(1+gc*rs),
            pocket=w/(w+p[38]*sqrt(L)),pv=1+p[34]*u/el,
            cm=pocket*pv*(1+rs*gl)*L*(1+vs/el)/(p[29]*lit),
            cl=diff>1e-10?log1p(cm*diff/va)/cm:log1p(5.834617425e14/va)/5.834617425e14,
            dibl=w*w*pv/((w+bulk*vs)*rout*(1+p[32]*b.v)),
            dits=(1+(1+p[41]*L)*exp(p[40]*d.v))*pocket/p[39],
            main=ds*gl*(1+diff/dibl)*(1+diff/dits)*(1+cl);
        auto tail=[&](double k,double floor){return diff>k/34?exp(-k/diff):floor;};
        double id=main*(1+diff*p[37]/L*tail(p[36]*lit,1/5.834617425e14));
        double isub=main*diff*(p[43]/L+p[44])*tail(p[45],1.713908431e-15);
        double vox=u+sub(u).v;
        double ig=pre*L*g.v*kt*log1p(clip((g.v-v0)/kt))*clip(bar*(p[49]-p[50]*vox)*(1+p[51]*vox));
        double ed=exp(-ds),den=ds*ds+.0002;
        double igd=ig*((reverse?ed-1+ds:1-(1+ds)*ed)+.0001)/den;
        auto tunnel=[&](double y){
            double a=sqrt(square(y-edge)+.0001);
            return pre*p[4]*y*a*clip(bar*(p[52]-p[53]*a)*(1+p[54]*a));
        };
        double leak=tunnel(gate-drain);
        auto soft=[&](double x,double a){return x>34*kt*a?x:kt*a*log1p(clip(x/(kt*a)));};
        double ba=-7.45669e11*p[0];
        double igb=4.97232e-7*W*L/square(p[0])*(g.v-b.v)*(
            soft(-u0.v,p[75])*clip(ba*(p[69]-p[70]*drop.v)*(1+p[71]*drop.v))
            +.75610*soft(vox-p[77],p[76])*clip(ba*1.31724*(p[72]-p[73]*vox)*(1+p[74]*vox)));
        double gateI=leak+tunnel(gate)+ig*(ds*(1-ed)+.0002)/den+igb;
        double ef=(drain-polyGate(G).v-p[48])/(3*p[0]),gd=0;
        if(ef>0 && drain>0){
            double j3=drain*drain*drain;
            gd=1e-6*p[46]*ef*(p[47]>ef*100?3.720075976e-44:exp(-p[47]/ef))*j3/(j3+.0002);
        }
        double di=(1e-13*p[60]+.3e-6*p[61]+1e-6*p[62])*(1-clip(-drain/kt));
        double drainI=(reverse?-id:id+isub)+gd+di-igd-leak;
        return {1e3*drainI,1e3*gateI,1e15*qd.x,1e15*qd.y,1e15*qg.x,1e15*qg.y,1e15*qd.v,1e15*qg.v};
    }
};
