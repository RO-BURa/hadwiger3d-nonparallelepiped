"""Largest set of pairwise non-antipodal vertices in which every triple has no common
illuminating direction, over random polytopes (floating point, exploration only).
Usage: python3 -I tight_sets.py SEED TRIALS"""
import sys, numpy as np, itertools, networkx as nx
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from illum import vertex_cones, antipodal
from scipy.optimize import linprog
def common(cs):
    A=np.array(sum(cs,[])); r=linprog(np.zeros(3),A_ub=A,b_ub=-np.ones(len(A)),bounds=[(None,None)]*3); return r.status==0
rng=np.random.default_rng(int(sys.argv[1])); best=0
for t in range(int(sys.argv[2])):
    n=int(rng.integers(8,40)); V=rng.normal(size=(n,3))
    if t%3==1: V=rng.uniform(size=(n,3))
    if t%3==2: V=V/np.linalg.norm(V,axis=1)[:,None]*rng.uniform(0.8,1,size=(n,1))
    verts,F,cones=vertex_cones(V)
    G=nx.Graph(); G.add_nodes_from(verts)
    for u,v in itertools.combinations(verts,2):
        if not antipodal(cones[u],cones[v]): G.add_edge(u,v)
    # graph of tight triples among G-triangles: find largest set S, clique in G, all triples tight
    tight={}
    def is_tight(a,b,c):
        k=tuple(sorted((a,b,c)))
        if k not in tight: tight[k]=not common([cones[a],cones[b],cones[c]])
        return tight[k]
    # grow: brute force over cliques
    def ext(S,cand):
        global best
        if len(S)>best: best=len(S); print('n',n,'size',len(S),S,flush=True)
        for v in cand:
            if all(is_tight(a,b,v) for a,b in itertools.combinations(S,2)):
                ext(S+[v],[w for w in cand if w>v and G.has_edge(v,w)])
    for v in verts: ext([v],[w for w in verts if w>v and G.has_edge(v,w)])
print('best',best)
