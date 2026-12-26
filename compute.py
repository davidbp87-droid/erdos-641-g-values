#!/usr/bin/env python3
"""Exact G(n)=max chi(G) over n-vertex graphs with no two edge-disjoint
cycles on the same vertex set, for n=4..8 (Erdos problem #641, finite part).

Method: MILP (HiGHS via scipy.optimize.milp) + CEGAR.
Variables x_e in {0,1}.  To force chi>=K+1 we add, for every partition of
the vertex set into <=K classes (restricted-growth strings), the clause
"at least one monochromatic edge".  To force cycle-pair-freeness we
iteratively forbid all edges of every pair of edge-disjoint cycles on a
common vertex set found in the current candidate.  Every added row is a
necessary condition, so MILP infeasibility certifies that no graph with
chi>=K+1 and no such cycle pair exists.  A returned candidate is checked
directly (not K-colourable, no cycle pair).
"""
import itertools, json, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

WITNESS7 = [(0,1),(0,2),(0,3),(0,4),(0,5),(0,6),(1,2),(1,4),(1,5),
            (2,3),(2,4),(2,5),(2,6),(3,5),(3,6),(4,6)]

def cycles_by_mask(n, edges):
    adj = {i: set() for i in range(n)}
    for u, v in edges:
        adj[u].add(v); adj[v].add(u)
    eidx = {e: i for i, e in enumerate(edges)}
    by = {}
    for s in range(n):
        stack = [(s, [s])]
        while stack:
            v, path = stack.pop()
            for w in adj[v]:
                if w == s and len(path) >= 3:
                    mask = 0
                    for x in path: mask |= 1 << x
                    es = frozenset(eidx[tuple(sorted((path[i], path[(i+1) % len(path)])))]
                                   for i in range(len(path)))
                    by.setdefault(mask, set()).add(es)
                elif w > s and w not in path:
                    stack.append((w, path + [w]))
    return by

def has_cycle_pair(n, edges):
    for cycs in cycles_by_mask(n, edges).values():
        for a, b in itertools.combinations(cycs, 2):
            if a.isdisjoint(b):
                return True
    return False

def colourable(n, edges, k):
    adj = [[] for _ in range(n)]
    for u, v in edges:
        adj[u].append(v); adj[v].append(u)
    order = sorted(range(n), key=lambda x: -len(adj[x]))
    col = [-1] * n
    def bt(i):
        if i == n: return True
        v = order[i]
        forb = {col[w] for w in adj[v] if col[w] >= 0}
        for c in range(k):
            if c in forb: continue
            col[v] = c
            if bt(i + 1): return True
            col[v] = -1
        return False
    return bt(0)

def partitions(n, K):
    a = [0] * n
    def bt(i, used):
        if i == n:
            yield tuple(a); return
        for c in range(min(used + 1, K)):
            a[i] = c
            yield from bt(i + 1, max(used, c + 1))
    yield from bt(1, 1)

def exists_chi_ge(n, K, tl=900):
    """Decide: graph on n vertices, chi>=K+1, no two edge-disjoint cycles
    on the same vertex set.  Returns (bool, witness_edges_or_None, info)."""
    edges = list(itertools.combinations(range(n), 2)); m = len(edges)
    eidx = {e: i for i, e in enumerate(edges)}
    rows, lb, ub = [], [], []
    for col in partitions(n, K):
        rows.append([i for i, (u, v) in enumerate(edges) if col[u] == col[v]])
        lb.append(1); ub.append(np.inf)
    t0 = time.time(); it = 0
    while time.time() - t0 < tl:
        it += 1
        A = lil_matrix((len(rows), m))
        for r, row in enumerate(rows):
            for c in row: A[r, c] = 1
        res = milp(c=np.ones(m),
                   constraints=LinearConstraint(A.tocsr(), np.array(lb), np.array(ub)),
                   integrality=np.ones(m), bounds=Bounds(0, 1),
                   options={'time_limit': max(1, tl - (time.time() - t0)),
                            'mip_rel_gap': 0})
        if res.status == 2:
            return False, None, {'iters': it, 'rows': len(rows),
                                 'seconds': round(time.time() - t0, 1)}
        if res.x is None:
            raise RuntimeError(f'solver status {res.status} at n={n} K={K}')
        sel = [edges[i] for i, v in enumerate(res.x) if v > 0.5]
        added = 0
        for cycs in cycles_by_mask(n, sel).values():
            for a, b in itertools.combinations(cycs, 2):
                if a.isdisjoint(b):
                    union = sorted(eidx[sel[e]] for e in a | b)
                    rows.append(union); lb.append(-np.inf); ub.append(len(union) - 1)
                    added += 1
        print(f'  n={n} K={K} iter {it}: {len(sel)} edges, +{added} cycle-pair rows',
              flush=True)
        if not added:
            assert not colourable(n, sel, K) and not has_cycle_pair(n, sel)
            return True, sel, {'iters': it, 'rows': len(rows),
                               'seconds': round(time.time() - t0, 1)}
    raise TimeoutError(f'n={n} K={K}')

def main():
    out = {}
    # chi>=5 impossible for n<=6; witness at n=7; chi>=6 impossible at n=8
    # (hence also at n=7, by adding an isolated vertex).  K4+isolates gives
    # G(n)>=4 for n>=4; witness+isolate gives G(8)>=5.
    for n in (4, 5, 6):
        ok, wit, info = exists_chi_ge(n, 4)
        print(f'n={n}: chi>=5 cycle-pair-free exists? {ok} {info}', flush=True)
        assert not ok
        out[str(n)] = {'G': 4, 'chi_ge_5': False, **info}
    assert not colourable(7, WITNESS7, 4) and colourable(7, WITNESS7, 5)
    assert not has_cycle_pair(7, WITNESS7)
    print('n=7: witness chi=5, no cycle pair', flush=True)
    out['7'] = {'G': 5, 'witness_edges': WITNESS7}
    ok, wit, info = exists_chi_ge(8, 5)
    print(f'n=8: chi>=6 cycle-pair-free exists? {ok} {info}', flush=True)
    assert not ok
    out['8'] = {'G': 5, 'chi_ge_6': False, **info}
    with open('results.json', 'w') as f:
        json.dump(out, f, indent=1)
    print('G(4..8) =', [out[str(n)]['G'] for n in range(4, 9)])

if __name__ == '__main__':
    main()
