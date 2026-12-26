# Adversarial checks — #641

- Second implementation: `verify.py` brute-forces all labelled graphs
  on n<=6 vertices from the definitions (permutation cycles, product
  colourings), no MILP, no shared code: G(4)=G(5)=G(6)=4. Passed.
- Witness n=7 rechecked from definitions: chi=5, no cycle pair. Passed.
- Negative controls: K5 contains a cycle pair; witness + edge (1,3)
  contains a cycle pair; witness - edge (0,2) has chi<=4. All rejected
  as required. Passed.
- CEGAR soundness: partition clauses and cycle-pair rows are necessary
  conditions only; truncating/capping rows could only weaken the
  system, never create a false infeasibility. Infeasibility is
  solver-trusted (HiGHS).
- Monotonicity step (n=8 bound implies n=7 bound; witnesses extend by
  isolated vertices) checked by hand.
- Novelty rechecked 2026-12-26: OEIS by description/values incl.
  b-files/Links (only #585/A402994 found, different function);
  Zenodo/DataCite and Erdős Problem a Day Dec 2026 by number/topic:
  no record with these values; exact-phrase submission search: none.
