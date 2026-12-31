#include "point.hpp"
#include "vendor/law/law.hpp"
#include <random>
int main(){
    std::mt19937 gen(8173);
    for(int pol=0;pol<2;pol++){
        double p[95];for(int i=0;i<95;i++)p[i]=param(!pol,i);
        Transistor tr(p,!pol);
        double worst[8]={}; int outside[8]={};
        for(int i=0;i<2000;i++){
            double d=i<200?(i%3-1)*1e-9:uniform_real_distribution<>(-.18,1.18)(gen);
            double g=uniform_real_distribution<>(-.22,1.22)(gen);
            auto a=tr.eval(d,g);
            Box b={d,g,0}; Point o={d,g,0};
            auto z=eval(pol,b,o,d<0);
            double u[]={a.id,a.ig,a.dd,a.dg,a.gd,a.gg,a.qd,a.qg};
            B v[]={current(z,0,full(z.core,b,o)),z.rest[1],z.q[0].p[0],z.q[0].p[1],z.q[1].p[0],z.q[1].p[1],z.q[0].v,z.q[1].v};
            for(int j=0;j<8;j++){
                if(!isfinite(u[j]))throw logic_error("bad point");
                double e=max({0.,v[j].lo-u[j],u[j]-v[j].hi});
                worst[j]=max(worst[j],e);
                if(e>0)outside[j]++;
            }
        }
        for(int j=0;j<8;j++)printf("%d %d misses %d/2000 largest_distance %.5g\n",pol,j,outside[j],worst[j]);
    }
}
