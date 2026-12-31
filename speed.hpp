// Signed integer arithmetic. Voltages in mV. Slope in uV/ps.
// Terminal current in nA. Capacitance in 1e-6 fF.
#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <fstream>
#include <iostream>
#include <vector>
#include <stdexcept>
using namespace std;
using Z = long long;
inline void test(bool ok, const char* why){if(!ok)throw logic_error(why);}
Z fl(Z a,Z b){test(b>0,"denominator");return a/b-(a%b<0);}
Z ce(Z a,Z b){return -fl(-a,b);}
struct I{
    Z l=0,h=0;
    I()=default;
    I(Z x):l(x),h(x){}
    I(Z a,Z b):l(a),h(b){test(a<=b,"empty");}
    void add(I x){l=min(l,x.l);h=max(h,x.h);}
    Z mag()const{return max(-l,h);}
};
I operator+(I a,I b){return {a.l+b.l,a.h+b.h};}
I operator-(I a){return {-a.h,-a.l};}
I operator-(I a,I b){return a+-b;}
I operator*(I a,I b){return {min({a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h}),max({a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h})};}
I operator/(I a,I b){test(b.l>0,"nonpositive pivot");return {fl(a.l,a.l<0?b.l:b.h),ce(a.h,a.h>0?b.l:b.h)};}
ostream& operator<<(ostream& os,I a){return os<<"["<<a.l<<","<<a.h<<"]";}
I pm(Z n){return {-n,n};}
constexpr int H=5, L=-150, U=1150, N=(U-L)/H, SCALE=1000000;
constexpr int indexOf(int x){return (x-L)/H;}
constexpr int volt(int i){return L+i*H;}
constexpr int flip(int i){return N-1-i;}
struct MOS{
    array<I,6> r;
    void add(const MOS& x){for(int i=0;i<6;++i)r[i].add(x.r[i]);}
};
struct Model {
    int step,off=30,rail=20,noise=5000,slew=2000;
    I shunt[2]={{9*SCALE,11*SCALE},{18*SCALE,22*SCALE}};
    vector<MOS> table;
    Model(string file,int pitch=10):step(pitch),table(2*(1400/step)*(1500/step)){
        test(10%step==0,"pitch");
        ifstream f(file);
        for(auto& m:table)for(auto& r:m.r){
            test(bool(f>>r.l>>r.h) && r.l<=r.h && r.mag()<=10000000,"chart");
        }
        f>>ws;test(f.eof(),"trailing");
    }
    MOS query(int k,int d,int g)const{
        int dl=d-rail*k,du=d+H+rail*k,gl=g-off-rail*k,gu=g+H+off+rail*k;
        test(dl>=-200 && du<=1200 && gl>=-250 && gu<=1250,"domain");
        MOS r{};bool first=true;
        for(int a=(dl+200)/step;a*step<du+200;++a)
          for(int b=(gl+250)/step;b*step<gu+250;++b){
            auto &m=table[(k*(1400/step)+a)*(1500/step)+b];
            if(first){r=m;first=false;}else r.add(m);
        }
        test(!first,"coverage");return r;
    }
};
struct Port{
    I A,B,J; // A * own speed = J + B * other speed
};
struct Stamp{Port d,g;};
using Grid=vector<vector<I>>;
Grid filled(I r){return Grid(N,vector<I>(N,r));}
struct Contract{
    vector<vector<Stamp>> a;
    I C[2];

    // Public input contains whole inverter port bounds, after all uncertainty.
    explicit Contract(const string& path):a(N,vector<Stamp>(N)),
        C{{9*SCALE,11*SCALE},{18*SCALE,22*SCALE}}{
        ifstream in(path);
        Z dlo=40*SCALE,glo=40*SCALE,dhi=0,ghi=0;
        for(int y=0;y<N;++y)for(int x=0;x<N;++x){
            auto& t=a[x][y];
            for(auto p:{&t.d,&t.g}){
                for(auto q:{&p->A,&p->B,&p->J}){
                    test(bool(in>>q->l>>q->h) && q->l<=q->h,"port bounds");
                    Z lim=q==&p->J?30000000000000LL:20LL*SCALE;
                    test(q->l>=-lim && q->h<=lim,"port magnitude");
                }
                test(p->A.l>0 && p->B.l>0,"port signs");
            }
            dlo=min(dlo,t.d.A.l-t.d.B.h); glo=min(glo,t.g.A.l-t.g.B.h);
            dhi=max(dhi,t.d.A.h); ghi=max(ghi,t.g.A.h);
        }
        in>>ws;test(in.eof(),"extra port bounds");
        test(C[0].l+dlo+3*glo>=SCALE && C[1].l+dlo>=SCALE,"dominance");
        test(C[0].h+dhi+3*ghi<=40*SCALE && C[1].h+dhi<=40*SCALE,"diagonal");
    }
    Contract(const Model& m):a(N,vector<Stamp>(N)),C{m.shunt[0],m.shunt[1]}{
        // Uniform contraction of v -> v - Q/40 on the entire chart.
        Z dlo=40*SCALE,glo=40*SCALE,dhi=0,ghi=0;
        for(int x=0;x<N;x++)for(int y=0;y<N;y++){
            auto n=m.query(0,volt(y),volt(x)).r;
            auto p=m.query(1,volt(flip(y)),volt(flip(x))).r;
            auto port=[&](int j,int i){
                return Port{n[i]+p[i],-n[i+1]-p[i+1],(p[j]-n[j])*SCALE+(p[i]+p[i+1])*pm(m.slew)};
            };
            a[x][y]={port(0,2),port(1,4)};
            auto& d=a[x][y].d;
            d.J=d.J+pm(m.noise)*SCALE;
            auto& g=a[x][y].g;
            dlo=min(dlo,d.A.l-d.B.mag());glo=min(glo,g.A.l-g.B.mag());
            dhi=max(dhi,d.A.h);ghi=max(ghi,g.A.h);
        }
        test(C[0].l+dlo+3*glo>=SCALE && C[1].l+dlo>=SCALE,"dominance");
        test(C[0].h+dhi+3*ghi<=40*SCALE && C[1].h+dhi<=40*SCALE,"diagonal");
    }
};
