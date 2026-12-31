"""Render public timing bounds with exact integer tick conversion."""
from pathlib import Path

def load(name):
    lines=(Path('evidence')/name).read_text().splitlines()
    assert lines.pop()=='PASS both directions and reset'
    d={}
    for line in lines:
        kind,*values=line.split()
        edge,level,*v=map(int,values)
        key=kind,edge,level
        assert key not in d
        d[key]=v
    assert len(d)==68
    return d

def fmt(n,ticks=10**6):
    assert n>=0
    return f'{n//ticks}.{n%ticks:0{len(str(ticks))-1}d}'

def main():
    assert __debug__
    r,a=load('clock.txt'),load('separate.txt')
    zero=12_500_000
    print('# Per-level timing\n')
    print('Exact conversions from [the shared check](evidence/clock.txt) and [the comparison](evidence/separate.txt).')
    print('All times are ps. Arrival is from the source midpoint. Local delay is from the parent midpoint.')
    print('The 800 and 850 mV progress deadlines use the start of the launch.')
    print('The final column gives the lower progress rate in the midpoint band, in mV/ps.\n')
    for edge,name in [(1,'Rising'),(-1,'Falling')]:
        print('##',name,'launch\n')
        print('| Level | Output | Arrival min | Arrival max | Local min | Local max | By 800 | By 850 | Rate |')
        print('|---:|:---|---:|---:|---:|---:|---:|---:|---:|')
        early_sum=late_sum=0
        for level in range(1,11):
            lo,hi,u,v,x,y,val,settle,rate=r['stage',edge,level]
            early_sum+=lo
            late_sum+=hi
            assert (u,v)==(early_sum,late_sum)
            assert 0<lo<hi<40_000_000 and zero<x<y<=val<=300_000_000
            assert val<=settle<=310_000_000 and rate>0
            sign='rise' if edge*(-1)**level>0 else 'fall'
            values=[str(level),sign,*map(fmt,(x-zero,y-zero,lo,hi,val,settle)),fmt(rate,1000)]
            print('| '+' | '.join(values)+' |')
        assert r['suffix',edge,360]==[950,1045]
        assert x-zero>=111_611_000 and y-zero<=275_648_000
        alt=a['stage',edge,10][5]-zero
        print(f'\nAdding local maxima gives {fmt(v)} ps. The full schedule saves {fmt(v-y+zero)} ps.')
        print(f'The comparison with separate guards gives an upper delay of {fmt(alt)} ps.')
        print(f'Sharing adds {fmt(y-zero-alt)} ps to that bound.')
        print(f'The all-sink skew bound is {fmt(y-x)} ps. The sibling bound is {fmt(hi-lo)} ps.\n')
    print('Each range is an enclosure. No attainability of either endpoint is assumed.')
if __name__=='__main__':
    main()
