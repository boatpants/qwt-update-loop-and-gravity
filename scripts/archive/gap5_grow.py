"""
GAP 5 (generating rule, growth version): nodes come into existence one at a time in update order.
Same curvature energy as the relaxation rule, plus a cost of 16 per unfilled relation slot:
    E = sum_e (squares_e - 4)^2 + 4*triangles_e + 16*(empty slots)
A new node relates first to the OLDEST node with a free slot, then adds whichever relation
lowers E most, until no relation lowers E. No coordinates or dimension anywhere.
"""
import random, collections, sys, math
random.seed(int(sys.argv[1]) if len(sys.argv)>1 else 1)
NMAX=int(sys.argv[2]) if len(sys.argv)>2 else 3000; K=6
adj=[set()]; free=collections.OrderedDict({0:None})
def sq(x,y): return sum(1 for p in adj[x] if p!=y for q in adj[p] if q!=x and q in adj[y])
def fe(x,y): return (sq(x,y)-4)**2+4*len(adj[x]&adj[y])
def local(nodes):
    S=set(nodes)
    for z in list(nodes): S|=adj[z]
    return {(min(a,b),max(a,b)) for a in S for b in adj[a]}
def link(a,b):
    adj[a].add(b); adj[b].add(a)
    for z in (a,b):
        if len(adj[z])>=K: free.pop(z,None)
def unlink(a,b):
    adj[a].remove(b); adj[b].remove(a)
    for z in (a,b):
        if len(adj[z])<K and z not in free: free[z]=None
def dE(v,w):
    L=local((v,w)); before=sum(fe(a,b) for a,b in L)
    link(v,w); L2=local((v,w)); after=sum(fe(a,b) for a,b in L2); unlink(v,w)
    return after-before-2*16                      # two slots get filled
while len(adj)<NMAX and free:
    u=next(iter(free)); v=len(adj); adj.append(set()); free[v]=None; link(v,u)
    while len(adj[v])<K:
        cand={y for x in adj[v] for z in adj[x] for y in adj[z]} | {z for x in adj[v] for z in adj[x]}
        cand={w for w in cand if w!=v and w not in adj[v] and w in free}
        best=min(((dE(v,w),w) for w in cand), default=None)
        if best is None or best[0]>=0: break
        link(v,best[1])
N=len(adj)
def balls(src):
    dist={src:0}; dq=collections.deque([src])
    while dq:
        a=dq.popleft()
        for b in adj[a]:
            if b not in dist: dist[b]=dist[a]+1; dq.append(b)
    return [sum(1 for d in dist.values() if d<=r) for r in range(1,11)]
degs=collections.Counter(len(a) for a in adj)
B=[balls(s) for s in range(0,min(N,60),3)]
avg=[sum(b[r] for b in B)/len(B) for r in range(10)]
slope=lambda r1,r2: (math.log(avg[r2-1])-math.log(avg[r1-1]))/(math.log(r2)-math.log(r1))
print(f"grew {N} nodes; relations per node: {dict(sorted(degs.items()))}")
print("nodes within r hops (avg, early nodes):", [round(x) for x in avg])
print("3D lattice                            :", [(4*r**3+6*r**2+8*r+3)//3 for r in range(1,11)])
print(f"dimension estimate (slope r=3..6): {slope(3,6):.2f}")
sqc=collections.Counter(sq(x,y) for x in range(N) for y in adj[x] if x<y)
print("squares per relation:", dict(sorted(sqc.items())), " triangles:", sum(len(adj[x]&adj[y]) for x in range(N) for y in adj[x] if x<y))
