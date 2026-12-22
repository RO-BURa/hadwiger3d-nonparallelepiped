"""Penalty search for 12-vertex polytopes with the class structure of note section 7.1 (exploration only).
Usage: python3 -I realize_classes.py SEED 3,3,3,3 STEPS"""
import sys, numpy as np, itertools
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from illum import vertex_cones, antipodal_number, illumination_number
from scipy.optimize import linprog
rng=np.random.default_rng(int(sys.argv[1])); sizes=[int(x) for x in sys.argv[2].split(',')]; iters=int(sys.argv[3])
n=sum(sizes); cls=sum([[i]*s for i,s in enumerate(sizes)],[])
def margin(A):
    # max t s.t. A d <= -t, -1<=d<=1
    m=len(A); c=np.zeros(4); c[3]=-1
    Aub=np.hstack([A,np.ones((m,1))]); r=linprog(c,A_ub=Aub,b_ub=np.zeros(m),bounds=[(-1,1)]*3+[(None,1)])
    return -r.fun if r.status==0 else -1
def pen(V):
    try: verts,F,cones=vertex_cones(V)
    except Exception: return 1e9
    p=10.0*(n-len(verts))
    for u,v in itertools.combinations(verts,2):
        t=margin(np.array(cones[u]+cones[v]))
        if cls[u]!=cls[v]: p+=max(t+0.01,0)
        else: p+=max(0.02-t,0)
    return p
T=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]],float)
V=np.vstack([T[i]+rng.normal(scale=0.25,size=(s,3)) for i,s in enumerate(sizes)])
s=pen(V); T0=0.1
for it in range(iters):
    W=V+rng.normal(scale=T0,size=V.shape)*(rng.uniform(size=(n,1))<0.3)
    s2=pen(W)
    if s2<=s: V,s=W,s2
    T0=max(0.005,T0*0.997)
    if it%200==0: print(it,round(s,4),flush=True)
    if s==0: break
np.save('real4_%s_%s.npy'%(sys.argv[1],sys.argv[2].replace(',','')),V)
print('final',s)
if s==0: print('a',antipodal_number(V)[0],'I',illumination_number(V)[0])
