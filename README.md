# Set Cover Blitz: Minimum Subsets in Least CPU

[![make.fun](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![rank](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/shincanx/set-cover-bryan-e3-x7m4k9/rank.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![reward](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/shincanx/set-cover-bryan-e3-x7m4k9/reward.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)

Exact minimum set cover solver in Python (standard library only) for the
[make.fun bounty](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499).

## Method

Each instance is reduced first: duplicate and dominated subsets are dropped,
elements appearing in a single subset force that subset into every cover, and
the remaining elements are renumbered so the rarest ones sit in the low bits.
Three lower bounds are then combined: a counting bound from the largest subset
sizes, a packing bound from elements no two of which share a subset, and a
fractional dual bound whose element weights start proportional to the inverse
square root of their degree, are scaled to feasibility, and are raised by a
dual ascent pass (with extra subgradient iterations when the gap is wide).
An upper bound comes from a greedy cover improved by a beam search over the
subsets scored by uncovered popcount. When the bounds do not meet, a
decision depth-first search with exclusion branching on a rare element proves
whether a cover of a given size exists, pruning with all three bounds inline
per child and resolving budgets of at most two without recursion. The answer
is exact: the smallest budget the search accepts, or the upper bound when no
smaller budget works, and -1 when some element belongs to no subset.

## I/O

Reads the batch file from the input directory (`MAKEFUN_INPUT_DIR`, default
`/input`) and writes answers to the output directory (`MAKEFUN_OUTPUT_DIR`,
default `/output`); falls back to standard input/output when no input file is
present.
