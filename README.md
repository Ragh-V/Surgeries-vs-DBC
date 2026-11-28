# Surgeries vs DBC

Results of a pipeline testing, for each knot K through 16 crossings, whether a
p/q-surgery on K can be its double branched cover. Stages: Heegaard Floer rank
bound, Casson invariants, cover counts and cover homology (degrees up to 6),
PSL(2,q) surjection counts, Turaev-Viro at r = 5.

Each `N crossings/` directory holds the invariant lists and results yaml for
that census.

## Checker

Run from the repository root, in a Sage environment with snappy, regina and
GAP:

    sage checker.sage KNOT

e.g. `sage checker.sage 16n500278`. The crossing number is read off the knot
name. Reports the recorded verdict and recomputes the deciding invariant from
scratch.

Options:

    --report-only       print the recorded results without recomputing
    --recheck-ladder    re-run the full cover/PSL ladder on slopes recorded
                        as unresolved
    --raw               print the raw yaml entry
    --yaml FILE         use a specific results file
    --data-dir DIR      read the invariant lists from elsewhere
    --gap-limit N       GAP coset table limit (default 2^22)

Exit code 0 if every recomputation matches the record, 1 on a mismatch.
