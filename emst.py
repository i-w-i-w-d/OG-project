"""АП4: planar EMST. Integer coordinates, exact orientation/incircle predicates.
Divide-and-conquer quad-edge algorithm (Guibas & Stolfi, 1985).
Implementation in Python; local diameter-disk filtering before Kruskal.
"""
from dataclasses import dataclass
from math import sqrt, fsum
from time import perf_counter


def orient(a,b,c):
    return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])


def dist2(a,b):
    return (a[0]-b[0])**2+(a[1]-b[1])**2


def incircle(a,b,c,d):
    """Positive determinant for d inside the circle of CCW a,b,c."""
    x,y=a[0]-d[0],a[1]-d[1]
    u,v=b[0]-d[0],b[1]-d[1]
    s,t=c[0]-d[0],c[1]-d[1]
    return ((x*x+y*y)*(u*t-v*s)-(u*u+v*v)*(x*t-y*s)
            +(s*s+t*t)*(x*v-y*u))>0


class Edge:
    __slots__=('org','rot','next','slot')
    def __init__(self, org, slot):
        self.org=org; self.slot=slot
    @property
    def sym(self): return self.rot.rot
    @property
    def dest(self): return self.sym.org
    @property
    def oprev(self): return self.rot.next.rot
    @property
    def lnext(self): return self.rot.sym.next.rot


class Delaunay:
    def __init__(self, points):
        self.p=points; self.live=[]; self.free=[]
    def make(self,a,b):
        k=self.free.pop() if self.free else len(self.live)
        q=[Edge(x,k) for x in (a,None,b,None)]
        for j in range(4): q[j].rot=q[(j+1)%4]
        q[0].next=q[0]; q[2].next=q[2]
        q[1].next=q[3]; q[3].next=q[1]
        if k==len(self.live): self.live.append(q[0])
        else: self.live[k]=q[0]
        return q[0]
    @staticmethod
    def splice(a,b):
        alpha,beta=a.next.rot,b.next.rot
        a.next,b.next=b.next,a.next
        alpha.next,beta.next=beta.next,alpha.next
    def connect(self,a,b):
        e=self.make(a.dest,b.org)
        self.splice(e,a.lnext); self.splice(e.sym,b)
        return e
    def delete(self,e):
        r=e.sym
        self.splice(e,e.oprev); self.splice(r,r.oprev)
        self.live[e.slot]=None; self.free.append(e.slot)
        # Break detached quad-edge cycles; do not retain deleted records.
        ring=[e,e.rot,r,r.rot]
        for q in ring: q.next=q.rot=None
    def left(self,i,e): return orient(self.p[e.org],self.p[e.dest],self.p[i])>0
    def right(self,i,e): return orient(self.p[e.org],self.p[e.dest],self.p[i])<0
    def inside(self,a,b,c,d): return incircle(self.p[a],self.p[b],self.p[c],self.p[d])
    def build(self,lo,hi):
        """Sorted range [lo,hi), returns two exterior hull edges."""
        n=hi-lo
        if n==2:
            a=self.make(lo,lo+1); return a,a.sym
        if n==3:
            a=self.make(lo,lo+1); b=self.make(lo+1,lo+2)
            self.splice(a.sym,b)
            sign=orient(*self.p[lo:hi])
            if sign==0: return a,b.sym
            c=self.connect(b,a)
            return (a,b.sym) if sign>0 else (c.sym,c)
        mid=(lo+hi)//2
        ldo,ldi=self.build(lo,mid); rdi,rdo=self.build(mid,hi)
        # Lower common tangent.
        while True:
            if self.left(rdi.org,ldi): ldi=ldi.lnext
            elif self.right(ldi.org,rdi): rdi=rdi.sym.next
            else: break
        base=self.connect(rdi.sym,ldi)
        if ldi.org==ldo.org: ldo=base.sym
        if rdi.org==rdo.org: rdo=base
        # Merge from lower to upper tangent, deleting illegal diagonals.
        while True:
            lc=base.sym.next; rc=base.oprev
            if self.right(lc.dest,base):
                while self.inside(base.dest,base.org,lc.dest,lc.next.dest):
                    nxt=lc.next; self.delete(lc); lc=nxt
            if self.right(rc.dest,base):
                while self.inside(base.dest,base.org,rc.dest,rc.oprev.dest):
                    nxt=rc.oprev; self.delete(rc); rc=nxt
            lv,rv=self.right(lc.dest,base),self.right(rc.dest,base)
            if not lv and not rv: break
            if not lv or (rv and self.inside(lc.dest,lc.org,rc.org,rc.dest)):
                base=self.connect(rc,base.sym)
            else: base=self.connect(base.sym,lc.sym)
        return ldo,rdo
    def edges(self, filter_edges=True):
        if len(self.p)<2: return [],[]
        self.build(0,len(self.p))
        all_edges=[]; filtered=[]
        for e in self.live:
            if e is None: continue
            a,b=e.org,e.dest
            u,v=self.p[a],self.p[b]
            # A witness inside the diameter disk excludes this edge from any EMST.
            def witness(i):
                w=self.p[i]
                return (w[0]-u[0])*(w[0]-v[0])+(w[1]-u[1])*(w[1]-v[1])<0
            edge=(min(a,b),max(a,b))
            all_edges.append(edge)
            if not filter_edges or (not witness(e.lnext.dest) and not witness(e.sym.lnext.dest)):
                filtered.append(edge)
        # Release all quad-edge cycles explicitly.
        for e in self.live:
            if e is not None:
                ring=[e,e.rot,e.sym,e.sym.rot]
                for q in ring: q.next=q.rot=None
        return all_edges,filtered


class DSU:
    def __init__(self,n): self.parent=list(range(n)); self.size=[1]*n
    def find(self,i):
        while self.parent[i]!=i:
            self.parent[i]=self.parent[self.parent[i]]; i=self.parent[i]
        return i
    def union(self,a,b):
        a,b=self.find(a),self.find(b)
        if a==b: return False
        if self.size[a]<self.size[b]: a,b=b,a
        self.parent[b]=a; self.size[a]+=self.size[b]; return True


def kruskal(points,edges):
    ordered=sorted((dist2(points[a],points[b]),a,b) for a,b in edges)
    d=DSU(len(points)); tree=[]
    for w,a,b in ordered:
        if d.union(a,b): tree.append((a,b,w))
        if len(tree)==len(points)-1: break
    if len(tree)!=max(0,len(points)-1): raise RuntimeError('Незв’язний граф кандидатів')
    return tree


@dataclass
class Result:
    points:list
    edges:list
    candidates:list
    tree:list
    length:float
    seconds:float


def solve(points,filter_edges=True):
    start=perf_counter()
    raw=[]
    for x,y in points:
        if not isinstance(x,int) or not isinstance(y,int): raise ValueError('Координати мають бути цілими')
        if max(abs(x),abs(y))>10**9: raise ValueError('Модуль координат не більше 10^9')
        raw.append((x,y))
    raw.sort(); p=[]
    for a in raw:
        if not p or p[-1]!=a: p.append(a)
    n=len(p)
    if n<3 or all(orient(p[0],p[-1],a)==0 for a in p):
        edges=[(i,i+1) for i in range(n-1)]; candidates=edges[:]
    else: edges,candidates=Delaunay(p).edges(filter_edges)
    tree=kruskal(p,candidates if filter_edges else edges)
    return Result(p,edges,candidates,tree,fsum(sqrt(w) for _,_,w in tree),perf_counter()-start)


def prim_reference(p):
    """Independent dense Prim; O(n²) time, O(n) memory."""
    n=len(p)
    if not n: return 0.0
    used=[False]*n; best=[float('inf')]*n; best[0]=0; weights=[]
    for _ in p:
        i=min((j for j in range(n) if not used[j]),key=best.__getitem__)
        used[i]=True; weights.append(best[i])
        for j in range(n):
            if not used[j]: best[j]=min(best[j],dist2(p[i],p[j]))
    return fsum(sqrt(w) for w in weights)
