"""
GAP 5 (generating rule): can a local 3D web form from relations alone?
Rule: every node keeps exactly 6 strong relations (its relational budget). Relations rearrange
(two relations swap partners) to lower 'relational curvature':
    E = sum over relations e of (squares through e - 4)^2  +  4 * (triangles through e)
No coordinates, no lattice, no dimension anywhere in the rule. Start: fully random relations.
"""
import random, math, sys, time, collections
random.seed(int(sys.argv[1]) if len(sys.argv)>1 else 7)
N=int(sys.argv[2]) if len(sys.argv)>2 else 512; K=6
def random_regular():
    while True:
        stubs=[v for v in range(N) for _ in range(K)]; random.shuffle(stubs)
        adj=[set() for _ in range(N)]; ok=True
        for a,b in zip(stubs[::2],stubs[1::2]):
            if a==b or b in adj[a]: ok=False; break
            adj[a].add(b); adj[b].add(a)
        if ok: return adj
INIT=sys.argv[4] if len(sys.argv)>4 else 'random'
if INIT=='random': adj=random_regular()
else:                                   # 'scrambled:p' = 8^3 lattice with fraction p of relations swapped at random
    n=round(N**(1/3)); idx=lambda i,j,k:((i%n)*n+(j%n))*n+(k%n); adj=[set() for _ in range(N)]
    for i in range(n):
      for j in range(n):
        for k in range(n):
          for dd in [(1,0,0),(0,1,0),(0,0,1)]:
            u=idx(i,j,k); v=idx(i+dd[0],j+dd[1],k+dd[2]); adj[u].add(v); adj[v].add(u)
    p=float(INIT.split(':')[1]); E0=[(u,w) for u in range(N) for w in adj[u] if u<w]; done=0
    while done<int(p*len(E0)/2):
        (a,b),(c,d)=random.sample([(u,w) for u in range(N) for w in adj[u] if u<w],2)
        if len({a,b,c,d})<4 or c in adj[a] or d in adj[b]: continue
        adj[a].remove(b); adj[b].remove(a); adj[c].remove(d); adj[d].remove(c)
        adj[a].add(c); adj[c].add(a); adj[b].add(d); adj[d].add(b); done+=1
def sq(x,y):
    Ny=adj[y]; return sum(1 for p in adj[x] if p!=y for q in adj[p] if q!=x and q in Ny)
def tri(x,y): return len(adj[x]&adj[y])
def fe(x,y): return (sq(x,y)-4)**2+4*tri(x,y)
def local_edges(nodes):
    S=set(nodes)
    for v in list(nodes): S|=adj[v]
    return {(min(u,w),max(u,w)) for u in S for w in adj[u]}
def energy(): return sum(fe(u,w) for u in range(N) for w in adj[u] if u<w)
edges=[(u,w) for u in range(N) for w in adj[u] if u<w]
E=energy(); t0=time.time(); print('start E',E)
T0=float(sys.argv[5]) if len(sys.argv)>5 else 3.0; T=T0; steps=int(sys.argv[3]) if len(sys.argv)>3 else 400000
for it in range(steps):
    i=random.randrange(len(edges)); a,b=edges[i]
    if random.random()<0.5: a,b=b,a
    if random.random()<0.9:                       # local rearrangement: partner two hops away
        p=random.choice(tuple(adj[a])); c=random.choice(tuple(adj[p]))
    else:
        c=random.randrange(N)
    d=random.choice(tuple(adj[c]))
    if len({a,b,c,d})<4 or c in adj[a] or d in adj[b]: continue
    j=edges.index((min(c,d),max(c,d)))
    L=local_edges((a,b,c,d)); before=sum(fe(u,w) for u,w in L if w in adj[u])
    adj[a].remove(b); adj[b].remove(a); adj[c].remove(d); adj[d].remove(c)
    adj[a].add(c); adj[c].add(a); adj[b].add(d); adj[d].add(b)
    L2=L|local_edges((a,b,c,d)); after=sum(fe(u,w) for u,w in L2 if w in adj[u])
    before2=before+sum(0 for _ in ())
    dE=after-before
    if dE<=0 or random.random()<math.exp(-dE/T):
        edges[i]=(min(a,c),max(a,c)); edges[j]=(min(b,d),max(b,d)); E+=dE
    else:
        adj[a].remove(c); adj[c].remove(a); adj[b].remove(d); adj[d].remove(b)
        adj[a].add(b); adj[b].add(a); adj[c].add(d); adj[d].add(c)
    T=max(0.02,T0*(1-it/(0.85*steps)))
    if it%50000==0: print(f"  step {it:7d}  E={E:6d}  T={T:.2f}  ({time.time()-t0:.0f}s)",flush=True)
E=energy()
def ballsizes():
    out=collections.Counter()
    for s in random.sample(range(N),40):
        dist={s:0}; dq=collections.deque([s])
        while dq:
            u=dq.popleft()
            for w in adj[u]:
                if w not in dist: dist[w]=dist[u]+1; dq.append(w)
        for r in range(1,6): out[r]+=sum(1 for v in dist.values() if v<=r)
    return [out[r]/40 for r in range(1,6)]
sqs=collections.Counter(sq(u,w) for u in range(N) for w in adj[u] if u<w)
tris=sum(tri(u,w) for u in range(N) for w in adj[u] if u<w)
print(f"final E={E}  squares-per-relation histogram={dict(sorted(sqs.items()))}  triangle-relations={tris}")
print("nodes within r hops (avg):", [round(v,1) for v in ballsizes()])

