// Optional conversion from the per-device enclosure file to cell port bounds.
#include "speed.hpp"
int main(int argc,char**argv){
    test(argc==2,"usage: export chart");
    Contract c{Model(argv[1],5)};
    for(int y=0;y<N;y++)for(int x=0;x<N;x++){
        const Stamp& t=c.a[x][y];
        bool first=true;
        for(Port p:{t.d,t.g})for(I q:{p.A,p.B,p.J}){
            if(!first)cout<<' ';
            first=false;
            cout<<q.l<<' '<<q.h;
        }
        cout<<'\n';
    }
    cout.flush();test(cout.good(),"output");
}
