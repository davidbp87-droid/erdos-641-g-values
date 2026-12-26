# Erdős #641 — exact small values of G(n) (finite partial)

Problem #641 (Erdős–Hajnal): is there F(r) such that every graph with
chromatic number at least F(r) contains r edge-disjoint cycles on the
same vertex set? Janzer–Steiner–Sudakov (arXiv:2410.02437) answered no
for r>=2, with fractional chromatic number
Omega(log log n / log log log n) and no 4-regular subgraph. This package
does **not** reprove that; it computes exact finite values of

  G(n) = max{ chi(G) : |V(G)|=n, G has no two edge-disjoint cycles
              on the same vertex set }.

## Result (exact, computer-assisted)

  n    : 4  5  6  7  8
  G(n) : 4  4  4  5  5

Lower bounds: K4 plus isolated vertices (chi=4; K4 has no two
edge-disjoint cycles on a common vertex set) for n>=4; for n=7 the
16-edge witness in `compute.py`/`results.json` (two universal vertices
plus the complement of C5 on the other five; chi=5, checked directly),
plus an isolated vertex for n=8.
Upper bounds: MILP/CEGAR infeasibility certificates (HiGHS via
scipy.optimize.milp) for chi>=5 at n=4,5,6 and chi>=6 at n=8; the n=8
result also bounds n=7 (add an isolated vertex). See `compute.py`
docstring: every CEGAR row is a necessary condition, so infeasibility
of the accumulated system certifies non-existence. Solver-trusted
infeasibility is the one non-elementary ingredient.

## Not to be confused with #585

The edge-extremal function for the same cycle property is Erdős #585
(OEIS A402994; Chakraborti–Janzer–Methuku–Montgomery,
doi:10.1016/j.aim.2025.110228; Hexagon, Dec 2026, edge threshold
Theta(n log log n)). G(n) here is the chromatic-number function for
#641; no OEIS sequence for it was located (searched by description and
by values, including b-files/Links of neighbouring sequences), and no
Zenodo or Erdős Problem a Day record with these values was located
(checked 2026-12-26).

## Reproduce

  python3 compute.py    # MILP/CEGAR; writes results.json (minutes)
  python3 verify.py     # independent brute force n<=6 + witness +
                        # negative controls (about a minute)

Requires Python 3, numpy, scipy (HiGHS) for compute.py; verify.py is
standard library only.
