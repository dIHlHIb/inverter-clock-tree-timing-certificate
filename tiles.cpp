// Enclose the normalized drain and gate rows of each transistor once.
// No model parameters enter the saved file. The integer chart is an intermediate.
#include "boxes.hpp"
#include <fstream>
using namespace std;
int main(int argc,char**argv){
    require(argc==4 && Tcell.lo==27 && Tcell.hi==27,"usage: tiles pitch split file");
    int step=stoi(argv[1]), detail=stoi(argv[2]);
    ofstream file(argv[3]);
    int nn=0;
    for(int k:{0,1}){
        for(int d=-200;d<1200;d+=step)for(int g=-250;g<1250;g+=step){
            auto a=sweep(k,{mv(d,d+step),mv(g,g+step),0},detail*.00101,detail*.00101,1);
            // nA or 1e-6 fF.
            for(auto v:{a.id,a.ig,a.dd,a.dg,a.gg,a.gd}){
                B z=v*1000000;
                require(z.mag()<1e9,"range");
                file<<(int)floor(z.lo)<<' '<<(int)ceil(z.hi)<<' ';
            }
            file<<'\n';++nn;
        }
        stats("polarity done");fflush(stdout);
    }
    require(file.good(),"write");cout<<"tiles "<<nn<<endl;
}
