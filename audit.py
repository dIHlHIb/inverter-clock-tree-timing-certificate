"""Second implementation. Recompute everything after the device inclusions with
unbounded integers, separate range aggregation, electrical and time sweeps.
The public check starts from paired port bounds. The optional device check rebuilds them.
"""
from pathlib import Path
from expand import read

M=10**6
DT=1000*M
N=260
H=5000
zero,mid,one=30,130,230
v=lambda k: 5*k-150
U=lambda x,y:-(-x//y)
def hull(rows):
    return tuple((min if i%2==0 else max)(col) for i,col in enumerate(zip(*rows)))
def read_chart(path):
    # First slide an offset window, then slide in drain voltage. For pMOS
    # this relaxes the common rail to a rectangle just as in the primary run.
    it=iter(open(path))
    library=[]
    for p in range(2):
        n=6+4*p
        by_d=[]
        for d in range(280):
            vals=[tuple(map(int,next(it).split())) for _ in range(300)]
            by_d.append([hull(vals[g+20-n:g+21+n]) for g in range(N)])
        library.append([[hull(q) for q in zip(*by_d[d+10-p*4:d+11+p*4])] for d in range(N)])
    assert not list(it)
    def stamp(n,p,i,j):
        a,b=n[j]+p[j],n[j+1]+p[j+1]
        c,d=-n[j+3]-p[j+3],-n[j+2]-p[j+2]
        assert a>0 and 0<c<=d
        drift=2000*max(abs(p[j]+p[j+2]),abs(p[j+1]+p[j+3]))
        extra=drift+(5000*M if i==0 else 0)
        return a,b,c,d,(p[i]-n[i+1])*M-extra,(p[i+1]-n[i])*M+extra
    def pair(y,x):
        a,b=library[0][y][x],library[1][~y][~x]
        return stamp(a,b,0,4),stamp(a,b,2,8)
    cells=[[pair(y,x) for x in range(N)] for y in range(N)]
    check_cells(cells)
    return cells

def export_chart(chart, dest):
    with open(dest,'w',encoding='ascii',newline='\n') as f:
        for row in read_chart(chart):
            for a,b in row:
                print(*a,*b,file=f)

def read_ports(path):
    with open(path) as f:
        def one():
            z=tuple(map(int,next(f).split()))
            assert len(z)==12
            for a,b,c,d,u,w in (z[:6],z[6:]):
                assert 0<a<=b<=20*M and 0<c<=d<=20*M and -30*M*M<=u<=w<=30*M*M
            return z[:6],z[6:]
        cells=[[one() for x in range(N)] for y in range(N)]
        assert next(f,None) is None
    check_cells(cells)
    return cells

def check_cells(cells):
    margins=[]
    for k in (0,1):
        a,b,c,d,_,_=hull(cell[k] for row in cells for cell in row)
        margins.append((a-d,b))
    (x,y),(z,w)=margins
    assert min(9*M+x+3*z,18*M+x)>=M and max(11*M+y+3*w,22*M+y)<=40*M
    print('uniform dominance lower (micro-fF)', min(9*M+x+3*z,18*M+x),
          'diagonal upper', max(11*M+y+3*w,22*M+y))
def div(a,b,c,d):
    assert 0<c<=d
    return min(a//c,a//d),max(U(b,c),U(b,d))
def stamp_at(grid,s,y,x):
    return grid[y][~x] if s==1 else grid[~y][x]
def orient(s,u,w):
    return (u,w) if s==1 else (-w,-u)
def solve(grid,edge,guard,box):
    # Forest elimination. x and y are signal progress, y advances in direction s.
    spans=[range(a,b) for a,b in box]
    rows={}
    for l in range(10,0,-1):
        s=(-1)**l*edge
        def branch(y):
            if l==10:return 18*M,22*M,0,0
            def one_child(z):
                # coefficient of parent derivative and the independent injection
                a,b,c,d,u,w=stamp_at(grid,-s,z,y)[1]
                u,w=orient(s,u,w)
                e,f,h,k=responses[y,z]
                return a-U(d*k,M),b-c*h//M,u-max(c*f,d*f),w-min(c*e,d*e)
            low,high=guard[l][y] if guard else (box[l+1][0],box[l+1][1]-1)
            a,b,u,w=hull(one_child(z) for z in range(low,high+1))
            return 9*M+3*a,11*M+3*b,3*u,3*w
        shunts={y:branch(y) for y in spans[l]}
        responses={}
        # Keep the full row before division. Eliminate only compatible
        # downstream pairs, but compute hypothetical speeds on the full chart.
        for x in spans[l-1]:
            for y in spans[l]:
                a,b,c,d,u,w=stamp_at(grid,s,y,x)[0]
                u,w=orient(s,u,w)
                e,f,j,k=shunts[y]
                a+=e;b+=f;u+=j;w+=k
                rows[l,x,y]=a,b,c,d,u,w
                responses[x,y]=*div(u,w,a,b),c*M//b,U(d*M,a)
    speeds=[{i:(40000,40000) if zero<=i<one else (0,0) for i in spans[0]}]
    for l in range(1,11):
        possible={y:[] for y in spans[l]}
        mesh=[]
        for x in spans[l-1]:
            r=[]
            low,high=guard[l-1][x] if guard else (0,N-1)
            for y in spans[l]:
                a,b,c,d,u,w=rows[l,x,y]
                z0,z1=speeds[-1][x]
                q=div(u-max(c*z1,d*z1),w-min(c*z0,d*z0),a,b)
                r.append(q)
                if low<=y<=high and (l>1 or zero<=x<=one):possible[y].append(q)
            mesh.append(r)
        speeds.append({y:hull(q) if q else (0,0) for y,q in possible.items()})
        yield mesh,speeds[-1],speeds[-2]

def walk(pos,t,limit,rate,upper):
    """Yield the rightward envelope at each successive bin, or at timeout."""
    while t<limit and pos<N*H:
        i=pos//H
        vel=rate[i]
        if vel<=0:return
        end=(i+1)*H
        next_t=t+(-1 if upper else 1)*U((-1 if upper else 1)*(end-pos)*M,vel)
        if next_t>limit:
            moved=(limit-t)*vel
            yield pos+(U(moved,M) if upper else moved//M),limit
            return
        pos,t=end,next_t
        yield pos,t

def traverse(start,profile,rows,upper=False):
    result=[0]*(start+1)+[DT]*(N-start)
    pos=H*start
    for i,(a,b) in enumerate(zip(profile,profile[1:])):
        assert a<=b
        for pos,when in walk(pos,a,b,rows[i],upper):
            if pos%H==0:result[pos//H]=min(result[pos//H],when)
    return result
def calc(mesh,sp,up,l,lag,allowed):
    # Directed rate bounds using the best lower or upper input information.
    low=[None]*N;high=[None]*N
    wmin=[10**10]*N;wmax=[-10**10]*N
    for i in range(N):
        bot=max(zero,min(one,i)) if l==1 else i
        top=max(zero,min(one,N-1-i)) if l==1 else N-1-i
        low[N-1-i]=wmin=[min(u,q[0]) for u,q in zip(wmin,mesh[top])]
        high[i]=wmax=[max(u,q[1]) for u,q in zip(wmax,mesh[bot])]
    walls=[next((k for k in range(40,N) if r[k]<=0),N) for r in high]
    cap=[]
    for col in list(zip(*lag))[1:]:
        pos=N*H
        for b in range(N):
            age=col[b+1] if b+1<N else 0
            prev=col[b] if b else DT
            assert prev>=age
            if age==DT:continue
            pos=min(pos,walls[b]*H)
            for pos,_ in walk(pos,age,prev,high[b],True):pass
            if not age:break
        cap.append(min(N-1,pos//H))
    assert cap==sorted(cap)
    bot=next(i for i in range(20,0,-1) if low[0][i-1]>=0)
    bounds=[]
    a=bot*H
    for i in range(N):
        bounds.append(a//H)
        if i>=40 and up[i][1]>0:
            for a,_ in walk(a,0,H*M//up[i][1],low[i],False):pass
    X=range(zero,one+1) if l==1 else range(N)
    for i in X:
        a,b=allowed[i]
        assert 0<=a<bounds[i]<=cap[i]<=b<250 and cap[min(X.stop-1,i+1)]<=b
        if 19<=i<=40:assert a<20 and b>=40
    assert max(allowed[i][1] for i in X if i<=mid)+1<mid
    ans=[[DT]*(N+1)]
    for i in range(1,N):
        k=next((x for x in X if cap[x]>=i),None)
        if k is None:
            ans.append([0]*(N+1))
            continue
        initial=max([0]+[q for q in range(N) if lag[k][q]==0])
        start=next((z for z in range(i,0,-1) if low[initial][z-1]>=0),0)
        at=traverse(start,lag[k],low)
        ans.append(list(map(min,ans[-1],at)))
    fast=[0]*(mid+1)
    for x in range(mid,N):
        fast.append(min(DT,fast[-1]+H*M//up[x][1]) if up[x][1]>0 else DT)
    early=traverse(max(allowed[i][1] for i in X if i<=mid)+1,fast,high,True)[mid]
    late=traverse(bot,lag[mid],low)[mid]
    return low,high,bot,ans,early,late

def verify(grid,edge,g):
    ramp=[min(DT,max(0,i-zero)*H*M//40000) if i<=one else DT for i in range(N+1)]
    lag=[[max(0,x-ramp[min(one,k)]) if x!=DT else DT for x in ramp] for k in range(N)]
    early=late=ramp
    sa=sb=0
    for l,(mesh,sp,up) in enumerate(solve(grid,edge,g,[(0,N)]*11),1):
        low,high,bot,lag,a,b=calc(mesh,sp,up,l,lag,g[l-1])
        early=traverse(40,early,high,True)
        late=traverse(bot,late,low)
        sa+=a;sb+=b
        slew=min(sp[mid-1][0],sp[mid][0])
        assert slew>0 and 0<a<b<40*M and late[200]<=310*M and early[mid]<late[mid]<400*M
        assert late[190]<=300*M
        if l==10:
            left,right=(111611186,271150025) if edge>0 else (112229514,275647392)
            assert left+12500000<=early[mid] and late[mid]<=right+12500000
        yield 'stage',edge,l,a,b,sa,sb,early[mid],late[mid],late[190],late[200],slew
    box=[(one,one+1)]+[(200,250)]*10
    for t in range(320,451,10):
        sub=[box[0]]
        for l,(_,speed,_) in enumerate(solve(grid,edge,None,box),1):
            a,b=box[l]
            def count(indices,d):
                left=10*M
                for k,i in enumerate(indices):
                    v=speed[i][d]*(-1)**d
                    if v<=0:return k
                    left-=U(H*M,v)
                    if left<0:return k
                return len(indices)
            sub.append((a+count(range(a,b),0),b-count(range(b-1,a-1,-1),1)))
        box=sub
        assert all(a<b for a,b in box)
        lo,hi=min(a for a,b in box[1:]),max(b for a,b in box[1:])
        if t>=360:assert 950<=v(lo) and v(hi)<=1050
        yield 'suffix',edge,t,v(lo),v(hi)
    for l,(a,b) in enumerate(box[1:],1):yield 'end',edge,l,v(a),v(b)

def main():
    if not __debug__:raise RuntimeError('assertions required')
    grid=read_ports('evidence/ports.txt')
    ref=iter(Path('evidence/clock.txt').read_text().splitlines())
    g=read('evidence/inverter.guard')
    for edge in (1,-1):
        guards=[]
        for l in range(1,11):
            row=[]
            for i in range(N):
                a,b=g[edge*(-1)**l,i]
                row.append((a,b))
            guards.append(row)
        for result in verify(grid,edge,guards):
            actual=' '.join(map(str,result))
            expected=next(ref)
            assert expected==actual,(expected,actual)
            if actual.startswith('stage'):print('checked',actual,flush=True)
    assert list(ref)==['PASS both directions and reset']
    print('Independent integer replay agrees, including both resets')
if __name__=='__main__':main()
