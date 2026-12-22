"""Random 3-polytopes: joint distribution of (a(P), I(P)) (floating point, exploration only).
Usage: python3 -I explore.py SEED TRIALS"""
import sys, collections, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from illum import illumination_number, antipodal_number

rng = np.random.default_rng(int(sys.argv[1]))
stats = collections.Counter()
for trial in range(int(sys.argv[2])):
    n = int(rng.integers(9, 25))
    kind = int(rng.integers(4))
    if kind == 0:
        P = rng.normal(size=(n, 3))
    elif kind == 1:
        P = rng.uniform(size=(n, 3))
    elif kind == 2:
        P = np.array(list(np.ndindex(2, 2, 2)), float) + rng.normal(scale=0.08, size=(8, 3))
        P = np.vstack([P, rng.uniform(size=(n - 8, 3))])
    else:
        P = rng.normal(size=(n, 3))
        P /= np.linalg.norm(P, axis=1)[:, None]
        P *= rng.uniform(0.7, 1, size=(n, 1))
        P[:, 2] *= 0.3
    try:
        k = illumination_number(P)[0]
        a = antipodal_number(P)[0]
    except Exception:
        continue
    stats[(a, k)] += 1
print("(a, I): count")
for key in sorted(stats):
    print(key, stats[key])
