// Synthesize one common two-orientation relation for all uses of the inverter.
// The main checker does not trust this search.
#define main clock_replay
#include "Clock.cpp"
#undef main
#include <memory>
int main(int argc,char**argv){
    test(argc==4,"pool ports seed output");
    Contract m(argv[1]);
    using Profile=array<array<int,N>,2>;
    Profile lower{},upper{};
    lower[0].fill(N);lower[1].fill(N);
    ifstream f(argv[2]);
    unique_ptr<Proof> banks[2];
    for(int h:{0,1}){
        banks[h]=make_unique<Proof>(m,1-2*h);
        for(int l=1;l<=D;l++)for(int i=0;i<N;i++){
            int d,n,x,a,b;
            test(bool(f>>d>>n>>x>>a>>b)&&d==1-2*h&&n==l&&x==i,"seed");
            if(l==1&&(i<A||i>B))continue;
            int k=h^(l&1);
            lower[k][i]=min(lower[k][i],a);upper[k][i]=max(upper[k][i],b);
        }
    }
    for(int turn=0;turn<25;turn++){
        auto a=lower,b=upper;
        for(int h:{0,1}){
            auto& p=*banks[h];
            for(int l=1;l<=D;l++){
                int k=h^(l&1);
                for(int i=0;i<N;i++){
                    p.j[l].bottom[i]=lower[k][i];p.j[l].cap[i]=upper[k][i];
                }
            }
            for(int l=D;l>=1;l--)p.rates(l);
            for(int l=1;l<=D;l++)p.rates(l);
            for(int l=1;l<=D;l++){
                int k=h^(l&1);
                p.prepare(l);p.project(l);
                int end=l==1?B:hi;
                for(int i=l==1?A:0;i<=end;i++){
                    a[k][i]=min(a[k][i],p.j[l].bottom[i]-1);
                    b[k][i]=max(b[k][i],max(p.j[l].cap[i],p.j[l].cap[min(i+1,end)]));
                    test(a[k][i]>=0&&b[k][i]<hi,"domain");
                }
            }
        }
        cout<<"turn "<<turn<<endl;
        if(a==lower&&b==upper){
            ofstream out(argv[3]);
            for(int k:{0,1})for(int i=0;i<N;i++)
                out<<1-2*k<<' '<<i<<' '<<a[k][i]<<' '<<b[k][i]<<'\n';
            return 0;
        }
        lower=a;upper=b;
    }
    return 1;
}
