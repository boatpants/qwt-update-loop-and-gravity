"""
GAP 5: early-universe conditions. Start dense and hot (every node related to every other),
then expand (every node splits in two, dividing its relations at random) and cool, letting
relations rearrange at each stage. No coordinates or dimension anywhere.
Energy: E = sum_e (squares_e - 4)^2 + 4*triangles_e + 16*sum_v (deg_v - 6)^2
Moves: swap partners of two relations, form a relation, drop a relation.
"""
import random, math, sys, collections, time
random.seed(int(sys.argv[1]) if len(sys.argv)>1 else 1)
SWEEPS=int(sys.argv[2]) if len(sys.argv)>2 else 60
K=6; adj=[set(range(8))-{i} for i in range(8)]          # dense start: 8 nodes, all related
def sq(x,y):
    Ay=adj[y]; return sum(1 for p in adj[x] if p!=y for q in adj[p] if q!=x and q in Ay)
def fe(x,y): return (sq(x,y)-4)**2+4*len(adj[x]&adj[y])
def fv(v): return 16*(len(adj[v])-K)**2
def local(nodes):
    S=set(nodes)
    for z in list(nodes): S|=adj[z]
    return {(min(a,b),max(a,b)) for a in S for b in adj[a]}
def E_local(nodes): return sum(fe(a,b) for a,b in local(nodes))+sum(fv(v) for v in set(nodes))
def total(): return sum(fe(a,b) for a in range(len(adj)) for b in adj[a] if a<b)+sum(fv(v) for v in range(len(adj)))
def tog(a,b,on):
    if on: adj[a].add(b); adj[b].add(a)
    else: adj[a].discard(b); adj[b].discard(a)
def step(T):
    N=len(adj); r=random.random(); a=random.randrange(N)
    if not adj[a]: return
    if r<0.6:                                   # swap partners (local)
        b=random.choice(tuple(adj[a])); p=random.choice(tuple(adj[a])); c=random.choice(tuple(adj[p]))
        if not adj[c]: return
        d=random.choice(tuple(adj[c]))
        if len({a,b,c,d})<4 or c in adj[a] or d in adj[b]: return
        nodes=(a,b,c,d); ch=[(a,b,0),(c,d,0),(a,c,1),(b,d,1)]
    elif r<0.8:                                 # form a relation with a node 2-3 hops away
        p=random.choice(tuple(adj[a])); q=random.choice(tuple(adj[p]))
        c=random.choice(tuple(adj[q])) if random.random()<0.7 and adj[q] else q
        if c==a or c in adj[a]: return
        nodes=(a,c); ch=[(a,c,1)]
    else:                                       # drop a relation
        b=random.choice(tuple(adj[a])); nodes=(a,b); ch=[(a,b,0)]
    before=E_local(nodes)
    for x,y,on in ch: tog(x,y,on)
    dE=E_local(nodes)-before
    if dE>0 and random.random()>=math.exp(-dE/T):
        for x,y,on in reversed(ch): tog(x,y,not on)
def expand():                                   # every node splits; relations divided at random
    N=len(adj)
    for v in range(N):
        w=len(adj); adj.append(set())
        nb=list(adj[v]); random.shuffle(nb)
        for u in nb[:len(nb)//2]: tog(v,u,0); tog(w,u,1)
        tog(v,w,1)
def balls():
    N=len(adj); out=[0]*6
    srcs=random.sample(range(N),min(40,N))
    for s in srcs:
        dist={s:0}; dq=collections.deque([s])
        while dq:
            u=dq.popleft()
            for w in adj[u]:
                if w not in dist: dist[w]=dist[u]+1; dq.append(w)
        for r in range(1,7): out[r-1]+=sum(1 for d in dist.values() if d<=r)
    return [round(o/len(srcs),1) for o in out]
t0=time.time(); T=4.0
for stage in range(7):                          # 8 -> 1024 nodes
    if stage>0: expand()
    N=len(adj); Tstart=4.0*0.6**stage           # cools as it expands
    n=SWEEPS*N*6
    for i in range(n):
        step(max(0.05,Tstart*(1-i/n)))
    E=total(); degs=collections.Counter(len(a) for a in adj)
    print(f"stage {stage}: {N:5d} nodes  E={E:6d}  E/relation={E/max(1,sum(len(a) for a in adj)/2):.2f}  degrees={dict(sorted(degs.items()))}  ({time.time()-t0:.0f}s)",flush=True)
sqc=collections.Counter(sq(a,b) for a in range(len(adj)) for b in adj[a] if a<b)
print("squares per relation:",dict(sorted(sqc.items())),"triangles:",sum(len(adj[a]&adj[b]) for a in range(len(adj)) for b in adj[a] if a<b))
print("nodes within r hops :",balls())
print("3D lattice (infinite):",[7,25,63,129,231,377])
