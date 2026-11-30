"""
GAP 5: early universe as THINNING. Node count fixed. Start: every node strongly related to every
other (dense, hot). Expansion/cooling = the number of strong relations each node can hold, K(t),
falls from N-1 to 6. At every moment the web prefers 'flat' relations: each relation in K-2 squares
(the flat value at that density; K = 6 gives 4), no triangles.
   E = sum_e (squares_e - (K-2))^2 + 4*triangles_e + 16*sum_v (deg_v - K)^2
Moves: drop a relation, form a relation (2 hops away), swap partners. No coordinates anywhere.
Squares/triangles tracked exactly with matrix powers updated incrementally.
"""
import numpy as np, sys, time, math, collections
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 1)
N=int(sys.argv[2]) if len(sys.argv)>2 else 216
MOVES=int(sys.argv[3]) if len(sys.argv)>3 else 400000
A=np.ones((N,N))-np.eye(N); A2=A@A; A3=A2@A
iu=np.triu_indices(N,1)
def energy(K):
    d=A.sum(1); sq=A3-d[:,None]-d[None,:]+1
    Ee=((sq-(K-2))**2+4*A2)*A
    return Ee[iu].sum()+16*((d-K)**2).sum()
def toggle(a,b):
    global A,A2,A3
    s=-1.0 if A[a,b] else 1.0
    Aa,Ab=A[:,a].copy(),A[:,b].copy(); A2a,A2b=A2[a,:].copy(),A2[b,:].copy()
    Aab=A[a,b]
    # A2' = A2 + s(AD + DA) + D^2
    d2=np.zeros((N,N))
    d2[:,b]+=s*Aa; d2[:,a]+=s*Ab; d2[a,:]+=s*Ab; d2[b,:]+=s*Aa; d2[a,a]+=1; d2[b,b]+=1
    # A3' = A3 + d2 A + s A2 D + s d2 D
    d3=d2@A if False else None
    d3=np.outer(s*Aa,A[b,:])+np.outer(s*Ab,A[a,:])
    d3[a,:]+=s*A2b; d3[b,:]+=s*A2a; d3[a,:]+=A[a,:]; d3[b,:]+=A[b,:]
    d3[:,b]+=s*A2[:,a]; d3[:,a]+=s*A2[:,b]
    # s*d2*D : d2 D puts column a of d2 into column b and column b into column a
    d3[:,b]+=s*d2[:,a]; d3[:,a]+=s*d2[:,b]
    A[a,b]=A[b,a]=1.0 if s>0 else 0.0
    A2+=d2; A3+=d3
def check():
    return np.abs(A2-A@A).max()+np.abs(A3-A@A@A).max()
toggle(0,1); toggle(0,1); assert check()<1e-6, check()
t0=time.time(); K=N-1.0
E=energy(K); acc=0
for it in range(MOVES):
    frac=it/MOVES
    K=max(6.0,(N-1)*(1-frac/0.6)+6*(frac/0.6)) if frac<0.6 else 6.0   # relations per node shrink, then hold at 6
    T=max(0.05,30*(1-frac/0.9))
    if it%200==0: E=energy(K)
    r=rng.random(); a=int(rng.integers(N)); nb=np.flatnonzero(A[a])
    if len(nb)==0: continue
    if r<0.45:
        ch=[(a,int(rng.choice(nb)))]
    elif r<0.7:
        p=int(rng.choice(nb)); nb2=np.flatnonzero(A[p]); c=int(rng.choice(nb2))
        if c==a or A[a,c]: continue
        ch=[(a,c)]
    else:
        b=int(rng.choice(nb)); p=int(rng.choice(nb)); c=int(rng.choice(np.flatnonzero(A[p])))
        nc=np.flatnonzero(A[c]);
        if len(nc)==0: continue
        d=int(rng.choice(nc))
        if len({a,b,c,d})<4 or A[a,c] or A[b,d]: continue
        ch=[(a,b),(c,d),(a,c),(b,d)]
    for x,y in ch: toggle(x,y)
    E2=energy(K); dE=E2-E
    if dE<=0 or rng.random()<math.exp(-dE/T): E=E2; acc+=1
    else:
        for x,y in reversed(ch): toggle(x,y)
    if it%50000==0: print(f"  move {it:7d}  K={K:6.1f}  T={T:5.2f}  E={E:10.0f}  mean degree={A.sum()/N:6.1f}  ({time.time()-t0:.0f}s)",flush=True)
print("drift check (should be ~0):", check())
d=A.sum(1); sq=(A3-d[:,None]-d[None,:]+1)
edges=[(i,j) for i,j in zip(*iu) if A[i,j]]
print(f"final: E={energy(6):.0f}, degrees={dict(sorted(collections.Counter(d.astype(int).tolist()).items()))}")
h=collections.Counter(int(sq[i,j]) for i,j in edges); print("squares per relation:",dict(sorted(h.items())) if len(h)<20 else f"{len(h)} distinct values","triangles:",int(sum(A2[i,j] for i,j in edges)))
adj=[set(np.flatnonzero(A[i])) for i in range(N)]
def balls():
    out=[0]*5
    for s0 in range(0,N,max(1,N//40)):
        dist={s0:0}; dq=collections.deque([s0])
        while dq:
            u=dq.popleft()
            for w in adj[u]:
                if w not in dist: dist[w]=dist[u]+1; dq.append(w)
        for r in range(1,6): out[r-1]+=sum(1 for v in dist.values() if v<=r)
    n=len(range(0,N,max(1,N//40))); return [round(o/n,1) for o in out]
print("nodes within r hops:",balls())
