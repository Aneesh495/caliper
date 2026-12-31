# Finite axis-aligned bounds

This module handles abstract points and ordered finite binary64 axis-aligned boxes. The empty fold identity uses the largest finite coordinate and its negative, not an arbitrary application-scale sentinel. Union is componentwise minimum/maximum; for every finite box B, union(empty,B) = B. Centers of empty or reversed boxes are undefined.

For finite ordered endpoints of the same sign, the midpoint is lo + (hi - lo)/2. Their difference is bounded; opposite-sign endpoints use (lo + hi)/2, whose sum is bounded. Both avoid spurious overflow from adding two large same-sign endpoints.

The gap vector is the componentwise nonnegative distance outside the closed interval. The Euclidean norm uses the scaled vector norm, so a representable distance does not disappear or overflow simply because its square does. The separately named squared-distance operation still follows binary64 and may overflow or underflow when the squared result is unrepresentable.

The maximum gap is an L-infinity lower bound on the Euclidean gap. It uses no squaring or square root. If a later query uses this bound to prune a subtree, a strict comparison is necessary to preserve equal-distance candidates. A bound on an abstract box does not by itself certify a floating-point primitive output lies inside that box. This is a numerical foundation, not a claim of a complete nearest-surface hierarchy.

Native regression cases exercise positive and negative coordinates around 1e200, representable 5e200 and 5e-200 gaps, centers near 1e308, and gap lower bounds. No throughput result is inferred from these cases.

## Compact near-first hierarchy for abstract boxes

The tree stores m original leaves at heap indices m through 2m-1, and internal nodes at 1 through m-1 (index zero is unused). Each internal node is the componentwise union of its child bounds. Bottom-up construction takes O(m) work and O(m) storage, including arbitrary non-power-of-two counts. The input order is retained as the result identity. The current constructor does not sort Morton keys or promise a spatially optimal layout.

The query accepts ordered boxes and points with absolute coordinates at most 1e150. Invalid boxes reject the batch; an invalid point or an empty collection has index -1 and zero evaluations. In this domain the gap differences and the scaled norm stay finite. The maximum gap to an ancestor is no greater than the maximum gap to any of its descendants: each ancestor interval contains the child interval, and the rounded subtraction is monotone. The scaled Euclidean norm of each descendant gap is at least its maximum component (the scale-normalized largest component is exactly one). Pruning only when the ancestor bound is strictly greater than the incumbent distance therefore cannot remove a closer or equally close box. For equal computed distances, the smaller original index wins.

The traversal chooses the child with the lower bound, breaking ties toward the left heap child. After completing or pruning a subtree, it ascends over completed second children and visits the next sibling of a completed first child. This reconstructs the near-first ordering from immutable bounds and the query, without a per-query stack. Each visited heap node is processed at most once; sibling-order gap calculations are repeated during ascents. Worst-case work is O(m), with O(1) traversal state per point. The batched entry point constructs the tree once.

The native test suite independently scans original leaf order and checks exact returned indices and binary64 distances across 256 disjoint intervals and 127 queries against 63 permuted boxes; adversarial overlap and ties force the expected evaluation behavior. In the disjoint interval fixture, the asserted bound is at most two leaf distance calculations and 17 node visits per query (including the seed). Completely coincident boxes require every leaf calculation. These are operation counters, not timings, and exclude repeated lower-bound comparisons for sibling ordering. The existing triangle-surface pipeline remains distinct: this entry point queries abstract boxes, not a validated nearest-surface accelerator.
