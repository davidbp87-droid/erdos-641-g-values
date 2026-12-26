#!/usr/bin/env python3
"""Independent verification (second implementation) for publish-641.

1. Brute force over ALL labelled graphs on n<=6 vertices computes G(n)
   directly from the definitions (cycles via permutations, colourings via
   product enumeration) -- no MILP, no shared code with compute.py.
2. The n=7 witness is rechecked from the definitions.
3. Negative controls: tampered witnesses must be rejected.
"""
import itertools

WITNESS7 = [(0,1),(0,2),(0,3),(0,4),(0,5),(0,6),(1,2),(1,4),(1,5),
            (2,3),(2,4),(2,5),(2,6),(3,5),(3,6),(4,6)]

def has_cycle_pair(n, edges):
    E = set(edges); by = {}
    for k in range(3, n + 1):
        for S in itertools.combinations(range(n), k):
            for p in itertools.permutations(S[1:]):
                cyc = (S[0],) + p
                if cyc[1] > cyc[-1]: continue
                es = frozenset(tuple(sorted((cyc[i], cyc[(i + 1) % k])))
                               for i in range(k))
                if es <= E:
                    by.setdefault(S, set()).add(es)
    return any(a.isdisjoint(b) for cs in by.values()
               for a, b in itertools.combinations(cs, 2))

def chi(n, edges):
    for k in range(1, n + 1):
        if any(all(col[u] != col[v] for u, v in edges)
               for col in itertools.product(range(k), repeat=n)):
            return k
    return n

def brute_G(n):
    all_e = list(itertools.combinations(range(n), 2))
    best = 0
    for mask in range(1 << len(all_e)):
        edges = [all_e[i] for i in range(len(all_e)) if mask >> i & 1]
        if has_cycle_pair(n, edges): continue
        best = max(best, chi(n, edges))
    return best

def main():
    for n in range(4, 7):
        g = brute_G(n)
        print(f'brute force G({n}) = {g}')
        assert g == 4
    assert chi(7, WITNESS7) == 5 and not has_cycle_pair(7, WITNESS7)
    print('witness7: chi=5, no cycle pair  OK')
    # negative controls
    k5 = list(itertools.combinations(range(5), 2))
    assert has_cycle_pair(5, k5), 'K5 must contain a cycle pair'
    tampered = WITNESS7 + [(1, 3)]
    assert has_cycle_pair(7, tampered), 'adding edge (1,3) must create a pair'
    weakened = [e for e in WITNESS7 if e != (0, 2)]
    assert chi(7, weakened) <= 4, 'removing (0,2) must drop chi to <=4'
    print('negative controls: K5 rejected, tampered witness rejected, '
          'weakened witness chi<=4  OK')
    print('ALL CHECKS PASSED')

if __name__ == '__main__':
    main()
