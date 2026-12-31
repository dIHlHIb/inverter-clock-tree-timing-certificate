"""Connect a single library invariant at every vertex, by polarity alone."""
import sys
from pathlib import Path

def read(p):
    it=iter(Path(p).read_text().splitlines())
    g={}
    for d in (1,-1):
        for x in range(260):
            sign,num,a,b=map(int,next(it).split())
            if (sign,num)!=(d,x) or not 0<=a<=b<260:
                raise ValueError('invalid relation')
            g[d,x]=(a,b)
    if list(it):raise ValueError('trailing')
    return g

def main():
    g=read(sys.argv[1])
    for d in (1,-1):
        for level in range(1,11):
            for x in range(260):
                print(d,level,x,*g[d*(-1)**level,x])
if __name__=='__main__':main()
