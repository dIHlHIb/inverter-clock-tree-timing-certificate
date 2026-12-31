#include "speed.hpp"
constexpr int D=10, A=indexOf(0), B=indexOf(1000), mid=indexOf(500);
constexpr int lo=0,hi=N-1;
constexpr Z inf=1000LL*SCALE,step=1000*H;
using Line=array<I,N>;
using Times=array<array<Z,N+1>,N+1>;
struct Level{
    int s;
    Grid w=filled(pm(300000)),fwd=filled(pm(300000)),rev=filled(0);
    Grid left=filled(0),right=filled(0);
    Line v;
    Times dt;
    int cap[N],bottom[N]; // inclusive last and first feasible output bins by input bin
    Level(){fill(cap,cap+N,hi);fill(bottom,bottom+N,lo);v.fill(pm(300000));for(auto& t:dt)t.fill(inf);}
    void source(){
        for(int x=0;x<N;x++)v[x]=(x>=A && x<B)?I(40000):I(0);
        for(int i=0;i<N;i++)for(int j=0;j<=B;j++)
            dt[i][j]=max(0,j-max(i,A))*step*SCALE/40000;
    }
};
struct Proof{
    Contract c;
    Level j[D+1];
    template<class Input> Proof(const Input& m,int s):c(m){
        for(int l=0;l<=D;l++)j[l].s=l%2?-s:s;
        j[0].source();
    }
    void rates(int l,int start=lo,int stop=hi){
        auto &r=j[l],&p=j[l-1];
        auto ix=[&](int y){return r.s>0?y:flip(y);};
        int k=l==D;
        for(int y=lo;y<=hi;y++){
            int i=ix(y);
            I q,g;
            if(!k){
                auto& f=j[l+1];
                bool first=true;
                for(int z=f.bottom[y];z<=f.cap[y];z++){
                    auto G=c.a[i][flip(ix(z))].g;
                    auto a=G.J*r.s-G.B*f.fwd[y][z];
                    G.A=G.A-(G.B*f.rev[y][z])/SCALE;
                    if(first){g=G.A;q=a;first=false;}else{g.add(G.A);q.add(a);}
                }
                test(!first,"no children");
            }
            bool first=true;
            for(int x=lo;x<=hi;x++){
                auto d=c.a[flip(ix(x))][i].d;
                I den=c.C[k]+d.A+3*g;
                r.fwd[x][y]=(d.J*r.s+3*q)/den;
                r.rev[x][y]=(d.B*SCALE)/den;
                I vel=(d.J*r.s-d.B*p.v[x]+3*q)/den;
                auto& old=r.w[x][y];old=vel;
                if(x<start||x>stop||y>r.cap[x]||y<r.bottom[x]||(l==1&&(x<A||x>B)))continue;
                if(first){r.v[y]=old;first=false;}else r.v[y].add(old);
            }
            if(first)r.v[y]=0;
        }
    }
    void prepare(int l){
        auto&r=j[l];
        for(int y=0;y<N;y++){
            I q=r.w[l==1?A:lo][y],g=r.w[l==1?B:hi][y];
            for(int i=0;i<N;i++){
                if(l!=1||(i>=A&&i<=B))q.add(r.w[i][y]);
                r.left[i][y]=q;
                int k=hi-i;
                if(l!=1||(k>=A&&k<=B))g.add(r.w[k][y]);
                r.right[k][y]=g;
            }
        }
    }
    static Z reach(Z start,Z dur,const vector<I>& row,int sign){
        Z a=start;
        while(dur>0&&a<N*step){
            int y=a/step;
            Z v=sign>0?row[y].h:row[y].l;
            if(v<=0)break;
            Z end=(y+1)*step,dt=sign>0?fl((end-a)*SCALE,v):ce((end-a)*SCALE,v);
            if(dt>dur){
                a+=sign>0?ce(v*dur,SCALE):fl(v*dur,SCALE);break;
            }
            a=end;dur-=dt;
        }
        return a;
    }
    void project(int l){
        auto& r=j[l];auto& p=j[l-1];
        // For x < bin end j, walk forward through the past upper envelope of x.
        Z wall[N];
        for(int x=0;x<N;x++){
            int y=indexOf(50);
            while(y<N&&r.left[x][y].h>0)y++;
            wall[x]=y*step;
        }
        for(int x=lo;x<=hi;x++){
            Z up=N*step;
            for(int i=0;i<N;i++){
                Z a=i?p.dt[i][x+1]:inf,b=p.dt[i+1][x+1];
                if(i==N-1)b=0;
                if(b>=inf)continue;
                up=min(up,wall[i]);
                if(a>b)up=reach(up,a-b,r.left[i],1);
                if(!b)break;
            }
            r.cap[x]=min<Z>(hi,up/step);
        }
        // Bound y below with old equilibrium, then advance using fastest possible x.
        int bot=indexOf(-50);
        while(bot>0&&r.right[lo][bot-1].l<0)bot--;
        Z down=step*bot;
        for(int x=0;x<N;x++){
            r.bottom[x]=int(down/step);
            if(x>=indexOf(50)&&p.v[x].h>0)down=reach(down,fl(step*SCALE,p.v[x].h),r.right[x],-1);
        }
        for(int i=1;i<N;i++){
            auto& t=r.dt[i];
            t.fill(inf);t[0]=0;
            int x=lo;while(x<=hi&&r.cap[x]<i)x++;
            if(x>hi){for(int y=0;y<=N;y++)t[y]=0;continue;}
            if(l==1)x=max(A,x);
            // Conditional on reaching i, the input has reached x.
            // Pick the highest stable start at or below i.
            int start=i;
            int hold=0;while(hold<N-1&&p.dt[x][hold+1]==0)hold++;
            while(start>0 && r.right[hold][start-1].l<0)--start;
            for(int y=1;y<=start;y++)t[y]=0;
            Z a=step*start;
            for(int k=lo;k<=hi;k++){
                Z time=p.dt[x][k],end=p.dt[x][k+1];
                if(time>=inf)break;
                if(end<=time)continue;
                while(a<N*step){
                    int y=a/step;
                    Z v=r.right[k][y].l;
                    if(v<=0)break;
                    Z dt=ce(((y+1)*step-a)*SCALE,v);
                    if(dt>end-time){a+=fl((end-time)*v,SCALE);break;}
                    time+=dt;a=(y+1)*step;
                    t[y+1]=time;
                }
            }
            for(int y=0;y<=N;y++)t[y]=min(t[y],r.dt[i-1][y]);
        }
    }
    void run(int dir,istream* input,ostream* save){
        // The first six guesses are disposable. Only the checked postcondition
        // can authorize a clock claim. With an input witness, check exactly once.
        bool check=input!=nullptr;
        for(int l=1;l<=D;l++)for(int x=lo;x<=hi;x++){
            int a=max(0,volt(x)-(j[l].s==1?500:380));
            j[l].cap[x]=min(hi,indexOf(50+a*a/600));
            if(volt(x)>=850)j[l].cap[x]=hi;
            j[l].bottom[x]=indexOf(-100);
        }
        if(check) for(int l=1;l<=D;l++)for(int x=lo;x<=hi;x++){
            int a,b,d,n,i;
            test(bool(*input>>d>>n>>i>>a>>b)&&d==dir&&n==l&&i==x&&0<=a&&a<=b&&b<N,"guard file");
            j[l].bottom[x]=a;j[l].cap[x]=b;
        }
        for(int turn=0;turn<18;turn++){
            int cap[D+1][N],bottom[D+1][N];
            for(int l=1;l<=D;l++)for(int i=0;i<N;i++){cap[l][i]=j[l].cap[i];bottom[l][i]=j[l].bottom[i];}
            for(int l=1;l<=D;l++){j[l].v.fill(pm(300000));}
            for(int l=D;l>0;l--)rates(l);for(int l=1;l<=D;l++)rates(l);
            for(int l=1;l<=D;l++){prepare(l);project(l);}
            int bad=0;
            for(int l=1;l<=D;l++){
                int x0=l==1?A:lo,x1=l==1?B:hi;
                for(int i=x0;i<=x1;i++){
                    auto& r=j[l];
                    int c1=max(r.cap[i],r.cap[min(x1,i+1)]),b1=r.bottom[i]-1;
                    if(b1<0||c1==hi)bad++;
                    if(c1>cap[l][i]||b1<bottom[l][i])bad++;
                    if(turn>=6){c1=max(c1,cap[l][i]);b1=min(b1,bottom[l][i]);}
                    r.cap[i]=c1;r.bottom[i]=max(0,b1);
                }
            }
            if(!bad){
                for(int l=1;l<=D;l++)for(int i=0;i<N;++i){
                    j[l].cap[i]=cap[l][i];j[l].bottom[i]=bottom[l][i];
                    if(save)*save<<dir<<' '<<l<<' '<<i<<' '<<bottom[l][i]<<' '<<cap[l][i]<<'\n';
                    if(l==1&&(i<A||i>B))continue;
                    test(cap[l][i]<indexOf(1100),"upper range");
                    if((l==1&&i==A)||(l>1&&i>=indexOf(-50)-1&&i<=indexOf(50)))
                        test(bottom[l][i]<indexOf(-50)&&cap[l][i]>=indexOf(50),"start interior");
                }
                return;
            }
            test(!check,"failed invariant");
        }
        throw logic_error("no invariant");
    }
    using Schedule=array<Z,N+1>;
    Schedule follow(int l,const Schedule& p){
        auto& row=j[l].right;
        Schedule ans;ans.fill(inf);
        int start=indexOf(-50);while(start&&row[0][start-1].l<0)--start;
        Z a=start*step;
        for(int i=0;i<=start;i++)ans[i]=0;
        for(int x=0;x<N;x++){
            Z time=p[x],end=p[x+1];if(time>=inf)break;
            if(end<=time)continue;
            while(a<step*N){
                int i=a/step;Z v=row[x][i].l;
                if(v<=0)break;
                Z dt=ce(((i+1)*step-a)*SCALE,v);
                if(dt>end-time){a+=fl((end-time)*v,SCALE);break;}
                time+=dt;a=(i+1)*step;
                ans[i+1]=time;
            }
        }
        return ans;
    }
    Schedule early(int l,const Schedule& p,Z start=indexOf(50)*step){
        auto& row=j[l].left;
        Schedule ans;ans.fill(0);
        Z a=start;
        for(int x=0;x<N;x++){
            Z time=p[x],end=p[x+1];if(time>=inf)break;
            if(end<=time)continue;
            while(a<step*N){
                int i=a/step;Z v=row[x][i].h;
                if(v<=0)break;
                Z dt=fl(((i+1)*step-a)*SCALE,v);
                if(dt>end-time){a+=ce((end-time)*v,SCALE);if(a==(i+1)*step)ans[i+1]=end;break;}
                time+=dt;a=(i+1)*step;
                ans[i+1]=time;
            }
        }
        for(int i=a/step+1;i<=N;i++)ans[i]=inf;
        return ans;
    }
    void timing(int dir){
        Schedule e={},h={};
        for(int i=0;i<=N;i++)h[i]=e[i]=i>B?inf:max(i-A,0)*step*SCALE/40000;
        Z sum=0,sumlo=0;
        for(int l=1;l<=D;l++){
            auto& r=j[l];auto& p=j[l-1];
            auto late=follow(l,p.dt[mid])[mid];
            Schedule fast={};
            for(int i=mid;i<N;i++)fast[i+1]=p.v[i].h<=0?inf:min(inf,fast[i]+fl(step*SCALE,p.v[i].h));
            int pre=*max_element(r.cap+(l==1?A:lo),r.cap+mid+1)+1;
            test(pre<mid,"predecessor order");
            auto soon=early(l,fast,pre*step)[mid];
            h=follow(l,h);e=early(l,e);
            sum+=late;sumlo+=soon;
            Z slew=min(r.v[mid-1].l,r.v[mid].l);
            test(slew>0&&soon>0&&late>=soon&&late<40*SCALE,"crossing");
            test(h[indexOf(800)]<=300*SCALE,"logic");
            test(h[indexOf(850)]<=310*SCALE&&e[mid]<h[mid]&&h[mid]<400*SCALE,"schedule");
            if(l==10){
                Z lower=dir>0?111611186:112229514,upper=dir>0?271150025:275647392;
                test(e[mid]>=lower+12500000&&h[mid]<=upper+12500000,"published time");
            }
            cout<<"stage "<<dir<<' '<<l<<' '<<soon<<' '<<late<<' '<<sumlo<<' '<<sum
                <<' '<<e[mid]<<' '<<h[mid]<<' '<<h[indexOf(800)]<<' '<<h[indexOf(850)]<<' '<<slew<<'\n';
        }
    }
    void recover(int dir,ostream& out){
        // All levels in progress [850,1100] throughout the suffix from 310 ps.
        // Intersect each subsequent suffix with the range left after a 10 ps drain.
        array<int,D+1> low,top,na,nb;
        low.fill(indexOf(850));top.fill(indexOf(1100));low[0]=B;top[0]=B+1;
        for(int t=310;t<450;t+=10){
            for(int l=1;l<=D;l++){
                for(int i=0;i<N;i++){j[l].bottom[i]=low[l];j[l].cap[i]=top[l]-1;}
            }
            // Rebuild the subtree terms, then bound velocities from source to loads.
            for(int l=D;l>0;l--)rates(l,low[l-1],top[l-1]-1);
            for(int l=1;l<=D;l++)rates(l,low[l-1],top[l-1]-1);
            int a=N,b=0;
            for(int l=1;l<=D;l++){
                Z budget=10*SCALE;
                int i=low[l];
                for(;i<top[l];i++){
                    Z v=j[l].v[i].l;
                    if(v<=0)break;
                    budget-=ce(step*SCALE,v);
                    if(budget<0)break;
                }
                na[l]=i;a=min(a,i);
                budget=10*SCALE;
                for(i=top[l];i>low[l];--i){
                    Z v=-j[l].v[i-1].h;
                    if(v<=0)break;
                    budget-=ce(step*SCALE,v);
                    if(budget<0)break;
                }
                nb[l]=i;b=max(b,i);
            }
            test(a<b,"reset crossed");
            if(t>=350)test(volt(a)>=950&&volt(b)<=1050,"reset");
            out<<"suffix "<<dir<<' '<<t+10<<' '<<volt(a)<<' '<<volt(b)<<'\n';
            for(int l=1;l<=D;l++){
                test(na[l]<nb[l],"range");
                low[l]=na[l];top[l]=nb[l];
                if(t==440)out<<"end "<<dir<<" "<<l<<" "<<volt(low[l])<<" "<<volt(top[l])<<endl;
            }
        }

    }
};
int main(int argc,char**argv)try{
    test(argc==4,"usage: Clock ports make|check guard");
    Contract m(argv[1]);
    bool make=string(argv[2])=="make";
    test(make||string(argv[2])=="check","mode");
    ifstream in;ofstream out;
    if(make)out.open(argv[3]);else in.open(argv[3]);
    for(int s:{1,-1}){
        auto z=new Proof(m,s);
        z->run(s,make?nullptr:&in,make?&out:nullptr);
        z->timing(s);z->recover(s,cout);delete z;
    }
    if(make){out.flush();test(out.good(),"save");}
    else{in>>ws;test(in.eof(),"trailing");}
    cout<<"PASS both directions and reset\n";
    return 0;
}catch(const exception& e){cerr<<"refused: "<<e.what()<<'\n';return 1;}
