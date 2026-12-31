"""Summarize controls. Print floats only as sample diagnostics."""
from pathlib import Path
from csv import DictReader
import sys
def read(file):
    with open(file) as f:
        return [dict((k,float(v)) for k,v in row.items()) for row in DictReader(f)]
def val(r,k):
    return f"{r[k]:.9f} (mode {int(r['mode'])} seed {int(r['seed'])} sign {int(r['sign'])} cycle {int(r['cycle'])})"
def report(rows):
    base=[r for r in rows if r['cycle']==0]
    fine=[r for r in rows if r['step']==.25]
    coarse=[r for r in rows if r['step']==.5]
    assert len(fine)==len(coarse) and fine
    for r,t in zip(fine,coarse,strict=True):
        assert all(r[k]==t[k] for k in ('mode','seed','sign','cycle'))
    print(len(base)//2,'cases,',len(base),'runs,',len(fine)-len(base)//2,'paired second edges, bad rows',sum(int(r['fail']) for r in rows))
    for s in (1,-1):
        sub=[r for r in fine if r['sign']==s and not r['cycle']]
        print('first edge sign',s,'cases',len(sub))
        for key,f in [('early',min),('late',max),('path',min),('path',max)]:
            print(f.__name__,key,val(f(sub,key=lambda r:r[key]),key))
    print('both edges 0.25 ps')
    for key,f in [('guard',min),('logic',min),('resetLo',min),('resetHi',max),('lo',min),('hi',max),('band',min),('back',max)]:
        print(f.__name__,key,val(f(fine,key=lambda r:r[key]),key))
    print('mixed sibling rows',sum(r['mixed']>0 for r in fine),'with retreat',sum(r['retreat']>0 for r in fine))
    for key in ('early','late','path','resetLo','resetHi'):
        print('max abs change',key,'%.9f'%max(abs(r[key]-t[key]) for r,t in zip(fine,coarse)))
if __name__=='__main__':
    total=[]
    for file in sys.argv[1:]:
        print(Path(file).name)
        rows=read(file)
        report(rows)
        total.extend(rows)
    if len(sys.argv)>2:
        print('combined')
        report(total)
