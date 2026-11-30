"""
GAP 5: distance from relations.
Definition: d(i,j) = l_P * (fewest strong-relation hops from i to j)   [layer 2 only; layer 1 is uniform baseline]
Dimension test: count nodes within n hops, N(n) ~ n^D. 3D space needs D = 3.
Then: does the gap-3 load rule still give 1/r on that web?
Webs tested (same node count, same 6 strong relations per node):
  (a) local web: strong relations only between nodes that share relational neighborhoods (cubic lattice)
  (b) local web + a fraction p of strong relations rewired to random far nodes
  (c) fully random strong relations
"""
import numpy as np, scipy.sparse as sps
from scipy.sparse.csgraph import breadth_first_order, shortest_path
from scipy.sparse.linalg import cg
rng=np.random.default_rng(1)
s=41; N=s**3; idx=lambda i,j,k: (i*s+j)*s+k
rows=[];cols=[]
for i in range(s):
  for j in range(s):
    for k in range(s):
      a=idx(i,j,k)
      for di,dj,dk in [(1,0,0),(0,1,0),(0,0,1)]:
        if i+di<s and j+dj<s and k+dk<s: rows.append(a); cols.append(idx(i+di,j+dj,k+dk))
edges=np.array([rows,cols]).T
def web(edges):
    A=sps.coo_matrix((np.ones(len(edges)),(edges[:,0],edges[:,1])),shape=(N,N)); return (A+A.T).tocsr()
def rewire(p):
    E=edges.copy(); sel=rng.random(len(E))<p; E[sel,1]=rng.integers(0,N,sel.sum()); return E
def random_web():
    E=edges.copy(); E[:,1]=rng.integers(0,N,len(E)); return E
c=idx(s//2,s//2,s//2)
def ball(A):
    d=shortest_path(A,indices=c,unweighted=True)
    return np.array([(d<=n).sum() for n in range(1,13)])
def dim(Nn):   # local slope of log N vs log n at n=6..10
    n=np.arange(1,13); return np.polyfit(np.log(n[5:10]),np.log(Nn[5:10]),1)[0]
webs={"(a) local":web(edges),"(b) local + 1% far":web(rewire(0.01)),"(b) local + 10% far":web(rewire(0.10)),"(c) fully random":web(random_web())}
print("A. Dimension from relations: nodes within n hops")
print("   web                    n=2     n=4     n=8    n=12   dimension")
for name,A in webs.items():
    Nn=ball(A); print(f"   {name:22s} {Nn[1]:6d}  {Nn[3]:6d}  {Nn[7]:6d}  {Nn[11]:6d}   {dim(Nn):.2f}")
print("   (a local 3D web gives ~3; for a perfect lattice N(n) = (4n^3+6n^2+8n+3)/3, slope -> 3 as n grows)")

print("\nB. Gap-3 load rule on each web (graph Laplacian, outer shell of lattice held at 0)")
coords=np.array(np.unravel_index(np.arange(N),(s,s,s))).T
edge_nodes=np.any((coords==0)|(coords==s-1),axis=1)
inner=np.where(~edge_nodes)[0]
for name,A in webs.items():
    deg=np.array(A.sum(1)).ravel(); Lp=(sps.diags(deg)-A).tocsr()[inner][:,inner]
    b=np.zeros(len(inner)); b[np.searchsorted(inner,c)]=1.0
    x,_=cg(Lp,b,rtol=1e-10,maxiter=20000); L=np.zeros(N); L[inner]=x
    d=shortest_path(A,indices=c,unweighted=True)
    prof=[L[d==r].mean() for r in (2,4,8)]
    print(f"   {name:22s} L*r at r=2,4,8 hops: " + "  ".join(f"{p*r:.4f}" for p,r in zip(prof,(2,4,8))) + f"   (falloff 2->8: x{prof[0]/prof[2]:.1f}; 1/r gives x4)")
