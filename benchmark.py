"""Reproducible validation and timing; run: python benchmark.py"""
import csv, math, random, statistics, platform, sys
from pathlib import Path
from emst import solve, prim_reference
ROOT=Path(__file__).resolve().parent

def generate(n,kind,seed=23):
    r=random.Random(seed)
    if kind=='uniform': return [(r.randrange(10**6),r.randrange(10**6)) for _ in range(n)]
    if kind=='grid':
        k=math.ceil(math.sqrt(n)); return [(i%k*1000,i//k*1000) for i in range(n)]
    if kind=='line': return [(i*100,i*100) for i in range(n)]
    if kind=='parabola': return [(i,i*i) for i in range(n)]
    if kind=='clusters': return [(r.randrange(10000)+100000*(i%5),r.randrange(10000)+100000*(i%5)) for i in range(n)]
    if kind=='near_line': return [(i*100,r.randrange(-1,2)) for i in range(n)]
    if kind=='circle': return [(round(10**8*math.cos(2*math.pi*i/n)),round(10**8*math.sin(2*math.pi*i/n))) for i in range(n)]
    raise ValueError(kind)


def validate():
    tests=[[],[(1,2)],[(1,1),(4,5)],[(0,0),(3,0),(0,4)],[(0,0),(1,0),(1,1),(0,1)],[(2,3)]*10,[(3,2),(2,2),(2,2),(1,2)],[(3,4),(4,3),(-3,4),(-4,3),(-3,-4),(-4,-3),(3,-4),(4,-3)]]
    for kind in ['grid','line','parabola','clusters','near_line','circle','uniform']:
        for n in [3,10,50,100,300]: tests.append(generate(n,kind))
    for seed in range(300):
        r=random.Random(seed); tests.append([(r.randrange(20),r.randrange(20)) for _ in range(r.randrange(1,100))])
    for p in tests:
        a,b=solve(p),solve(p,False)
        assert len(a.tree)==max(0,len(a.points)-1)
        assert math.isclose(a.length,prim_reference(a.points),rel_tol=1e-12,abs_tol=1e-12)
        assert math.isclose(a.length,b.length,rel_tol=1e-12,abs_tol=1e-12)
        assert len(a.edges)<=max(0,3*len(a.points)-3)
    return len(tests)


def main():
    count=validate(); print(f'{count} tests passed (Prim + baseline)')
    rows=[]
    for kind in ['uniform','grid','line','parabola','clusters','near_line','circle']:
        for n in ([100,500,1000,2000,5000,10000] if kind=='uniform' else [1000,10000]):
            times=[]; bases=[]
            for rep in range(3):
                p=generate(n,kind,23+rep)
                if rep%2: b=solve(p,False); a=solve(p)
                else: a=solve(p); b=solve(p,False)
                assert math.isclose(a.length,b.length,rel_tol=1e-12)
                times.append(a.seconds); bases.append(b.seconds)
            rows.append(dict(kind=kind,n=n,unique=len(a.points),delaunay=len(a.edges),candidates=len(a.candidates),tree=len(a.tree),length=a.length,filtered_ms=round(1000*statistics.median(times),3),baseline_ms=round(1000*statistics.median(bases),3)))
            print(rows[-1],flush=True)
    with (ROOT/'benchmark.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]); w.writeheader(); w.writerows(rows)
    (ROOT/'test_summary.txt').write_text(f'{count} tests passed. Three paired runs per benchmark row. Python {sys.version}\n{platform.platform()}\n',encoding='utf-8')

if __name__=='__main__': main()
