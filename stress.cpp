// An asymmetric transient control in physical coordinates.
// The voltage solver uses simultaneous Jacobi iterations, not tree elimination.
#include "point.hpp"
#include <vector>
#include <random>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <array>
using namespace std;
struct Node {
    int parent,depth,rep,side;
    double cap,dn,dp,start;
    int target, style, phase, pulse, length, late;
    double rail(double t) const {
        // Return to the same level before every join. All vertices on integer ps.
        double peak=target*.020;
        auto tent=[](double x){return max(0.,1-abs(x)/20.);};
        if(style==0)return 1+peak;
        if(style==1)return 1+peak*(1-2*tent(t-phase));
        if(style==2)return 1+peak*(2*tent(t-phase)-1);
        if(style==3)return 1+peak*(2*tent(fmod(t+80+phase,40.)-20)-1);
        return 1+peak*(1-2*tent(t-340));
    }
    double current(double t,int s) const {
        int oppose=late;
        if(t>=pulse && t<pulse+length)oppose=-oppose;
        if(t>=320)oppose=1;
        return -.005*s*oppose;
    }
};
struct Chart {
    int lo[2][260],hi[2][260];
    Chart(const char* path){
        ifstream in(path);
        for(int n=0;n<520;n++){
            int s,i,a,b;
            if(!(in>>s>>i>>a>>b)||s!=(n<260?1:-1)||i!=n%260)throw logic_error("guard");
            lo[s>0][i]=5*a-150;hi[s>0][i]=5*b-145;
        }
    }
    double slack(int s,double x,double y){
        double i=(x+150)/5;
        int j=clamp(int(floor(i)),0,259);
        double d=min(y-lo[s>0][j],hi[s>0][j]-y);
        if(j>0 && i==j)d=min({d,y-lo[s>0][j-1],hi[s>0][j-1]-y});
        return d;
    }
};
vector<Node> build(int seed,int launch,int mode,int option){
    // mode 0 pilot, 1 late, 2 fast, 3 opposed offsets and loads, 4 pulses and rail reversals
    mt19937 rng(938207u+seed*811u+mode*10001u);
    auto pick=[&](int n){return int(rng()%n);};
    auto sign=[&](){return pick(2)?1:-1;};
    int slow=mode==0?(option&1?-1:1):(mode==2?-1:1);
    vector<Node> a{{-1,1,1,0}};
    int split=mode==0?11:((mode==1 || mode==5) && seed%4!=0?6:2);
    for(int j=0;j<(int)a.size();j++){
        auto x=a[j];int dep=x.depth,s=launch*(dep%2?-1:1);
        int late=slow;
        if(mode>=3 && dep%2==0)late=-late;
        if(x.side)late=(x.side==1?-slow:sign());
        int cap=late,init=-late,offset=late,rail=-late*s;
        x.style=0;
        if(mode==0){
            if(option&2)rail=1;
            if(option&4)rail=-1;
            if(option&8)rail=late*s;
            if(option&16)x.style=3;
            if(option&32)init=-init;
        }else{
            if(x.side || mode>=3){cap=sign();init=sign();rail=sign();x.style=pick(5);}
            else{
                if(!pick(7))init=-init;
                if(!pick(16))cap=-cap;
                if(!pick(3))x.style=1+pick(4);
                if(!pick(5))rail=-rail;
            }
        }
        x.cap=(dep==10?2:1)*(10+cap);
        x.dn=.03*s*offset;x.dp=-x.dn;
        if(mode && (x.side || mode>=3)){
            if(!pick(3))x.dn*=-1;
            if(!pick(3))x.dp*=-1;
        }else if(mode && !pick(30)){
            if(pick(2))x.dn*=-1;else x.dp*=-1;
        }
        x.start=(1-s)*.5+s*.05*init;
        x.target=rail;
        int center=12+(late>0?20:14)*dep;
        x.phase=max(20,center+pick(41)-20);
        x.late=late;x.pulse=max(0,center+pick(43)-22);
        x.length=mode?(mode==4?2+pick(36):pick(10)):0;
        if(mode==5){
            // Perturb the pilot corner. Protect the marked path. Stress its receivers.
            x.cap=(dep==10?2:1)*11;
            x.dn=.03*s; x.dp=-.03*s;
            x.start=(1-s)*.5-.05*s;
            x.target=-s; x.late=1; x.style=0;
            x.pulse=max(0,12+20*dep+pick(35)-17); x.length=pick(3);
            if(x.side){
                if(x.side==1){
                    x.dn=-x.dn;x.dp=-x.dp;
                    x.cap=(dep==10?2:1)*9;
                    x.start=(1-s)*.5+.05*s;
                }
                x.target=sign();x.style=1+pick(4);x.late=sign();
                x.length=1+pick(23);
            }else if(dep==1+seed%10){
                x.style=1;
                x.phase=20+20*dep+pick(19)-9;
            }
        }
        a[j]=x;
        if(dep==10)continue;
        if(!x.side && dep+1>=split){
            for(int t=0;t<3;t++)a.push_back({j,dep+1,1,t});
        }else a.push_back({j,dep+1,3,x.side});
    }
    vector<int> w(a.size(),1);
    int total=0,sinks=0;
    for(int j=0;j<(int)a.size();j++){
        if(j)w[j]=w[a[j].parent]*a[j].rep;
        total+=w[j]; if(a[j].depth==10)sinks+=w[j];
    }
    if(total!=29524||sinks!=19683)throw logic_error("topology");
    return a;
}
using Vec=vector<double>;
struct Matrix {
    Vec diag,up,down,rhs,old;
    Matrix(int n):diag(n),up(n),down(n),rhs(n),old(n){}
    void solve(const vector<Node>& a,Vec& out){
        int n=a.size();
        fill(out.begin(),out.end(),0);
        for(int it=0;it<60;it++){
            old.swap(out);out=rhs;
            for(int i=1;i<n;i++){
                int j=a[i].parent;
                out[i]-=up[i]*old[j];out[j]-=down[i]*old[i];
            }
            double e=0;
            for(int i=0;i<n;i++){
                out[i]/=diag[i];
                e=max(e,abs(out[i]-old[i]));
            }
            if(e<1e-13)return;
        }
        throw logic_error("velocity convergence");
    }
};
double progress(int s,double v){return 1000*(s==1?v:1-v);}
void run(int mode,int seed,int sign,double h,int cycles,const Transistor& n,const Transistor& p,Chart& guard){
    auto a=build(seed,sign,mode,seed);
    int m=a.size();
    Vec v(m),mid(m),k(m),rail(m),dr(m),noise(m);
    Matrix mat(m);
    for(int j=0;j<m;j++)v[j]=a[j].start;
    for(int cycle=0;cycle<cycles;cycle++,sign=-sign){
        int horizon=cycle==0?360:500;
        vector<int> hits(m,0);
        Vec first(m,-1);
        double earliest=1e6,last=-1,minGuard=1e6,minLogic=1e6,minReset=1e6,maxReset=-1e6;
        double vmin=1e6,vmax=-1e6,band=1e6,back=0;
        int mixed=0,retreat=0;
        auto ori=[&](int j){return a[j].depth%2?-sign:sign;};
        auto source=[&](double t){return .5*(1-sign)+sign*min(1.,.04*t);};
        auto velocity=[&](double t,const Vec& z,double extSlope){
            for(int i=0;i<m;i++){
                auto &x=a[i];int j=x.parent;
                double g=j<0?source(t):z[j];
                auto N=n.eval(z[i],g+x.dn),P=p.eval(rail[i]-z[i],rail[i]-g+x.dp);
                mat.diag[i]=x.cap+N.dd+P.dd;
                mat.rhs[i]=noise[i]+P.id-N.id+dr[i]*(P.dd+P.dg);
                mat.up[i]=N.dg+P.dg;
                if(j<0)mat.rhs[i]-=mat.up[i]*extSlope;
                else{
                    mat.diag[j]+=x.rep*(N.gg+P.gg);
                    mat.rhs[j]+=x.rep*(P.ig-N.ig+dr[i]*(P.gd+P.gg));
                    mat.down[i]=x.rep*(N.gd+P.gd);
                }
            }
            mat.solve(a,k);
        };
        for(int l=0;l<=int(horizon/h);l++){
            double t=l*h;
            for(int i=0;i<m;i++){
                int s=ori(i),j=a[i].parent;
                double y=progress(s,v[i]),x=progress(-s,j<0?source(t):v[j]);
                if(!isfinite(y))throw logic_error("voltage");
                minGuard=min(minGuard,guard.slack(s,x,y));
                vmin=min(vmin,y);vmax=max(vmax,y);
                if(t>=300)minLogic=min(minLogic,y);
                if(t>=360){minReset=min(minReset,y);maxReset=max(maxReset,y);}
                rail[i]=a[i].rail(t);
                dr[i]=(a[i].rail(t+h)-rail[i])/h;
                noise[i]=a[i].current(t+h*.5,s);
            }
            if(t==horizon)break;
            double ext=t<25?sign*.04:0;
            velocity(t,v,ext);
            for(int i=0;i<m;i++){mid[i]=v[i]+.5*h*k[i];rail[i]+=.5*h*dr[i];}
            velocity(t+h*.5,mid,ext);
            for(int i=0;i<m;i++){
                int s=ori(i);double y=progress(s,v[i]);
                if(a[i].side==1 && a[i].rep==1 && k[i]*k[i+1]<0)mixed++;
                if(s*k[i]<0)retreat++;
                v[i]+=h*k[i];
                double z=progress(s,v[i]);
                if(max(y,z)>=495 && min(y,z)<=505)band=min(band,(z-y)/h);
                back=max(back,y-z);
                if((y<500)!=(z<500)){
                    hits[i]++;
                    if(first[i]<0)first[i]=t+h*(500-y)/(z-y)-12.5;
                }
            }
        }
        double slowpath=-1;
        int bad=0;
        for(int i=0;i<m;i++){
            if(hits[i]!=1)bad++;
            if(a[i].depth!=10)continue;
            earliest=min(earliest,first[i]);last=max(last,first[i]);
            if(!a[i].side)slowpath=first[i];
        }
        bool fail=bad||minGuard<=0||minLogic<800||minReset<950||maxReset>1050||
            earliest<(sign>0?111.611186:112.229514)||last>(sign>0?271.150025:275.647392);
        cout<<setprecision(12)<<mode<<','<<seed<<','<<sign<<','<<h<<','<<cycle<<','<<m<<','
            <<earliest<<','<<last<<','<<slowpath<<','<<bad<<','<<minGuard<<','<<minLogic<<','
            <<minReset<<','<<maxReset<<','<<vmin<<','<<vmax<<','<<band<<','<<back<<','
            <<mixed<<','<<retreat<<','<<fail<<endl;
    }
}
int main(int argc,char**argv){
    if(argc!=4)throw logic_error("guard mode count");
    double P[2][95];
    for(int j=0;j<95;j++)if(scanf("%la%la",&P[0][j],&P[1][j])!=2)throw logic_error("parameters");
    Transistor n(P[0],true),p(P[1],false);
    Chart g(argv[1]);
    int mode=stoi(argv[2]),count=stoi(argv[3]);
    cout<<"mode,seed,sign,step,cycle,classes,early,late,path,bad,guard,logic,resetLo,resetHi,lo,hi,band,back,mixed,retreat,fail"<<endl;
    int request=mode;
    for(mode=request==6?5:request;mode>=(request==6?1:request);--mode){
      for(int i=0;i<(request==6 && mode!=5?16:count);i++){
        if(mode==0 && ((i&6)==6 || ((i&8)&&(i&6))))continue;
        for(int sign:{1,-1})for(double h:{.5,.25})
            run(mode,i,sign,h,mode && !(i%10)?2:1,n,p,g);
    }
    }
}
