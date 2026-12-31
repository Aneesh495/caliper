# Finite axis-aligned bounds

This module handles abstract points and ordered finite binary64 axis-aligned boxes. The empty fold identity uses the largest finite coordinate and its negative, not an arbitrary application-scale sentinel. Union is componentwise minimum/maximum; for every finite box B, union(empty,B) = B. Centers of empty or reversed boxes are undefined.

For finite ordered endpoints of the same sign, the midpoint is lo + (hi - lo)/2. Their difference is bounded; opposite-sign endpoints use (lo + hi)/2, whose sum is bounded. Both avoid spurious overflow from adding two large same-sign endpoints.

The gap vector is the componentwise nonnegative distance outside the closed interval. The Euclidean norm uses the scaled vector norm, so a representable distance does not disappear or overflow simply because its square does. The separately named squared-distance operation still follows binary64 and may overflow or underflow when the squared result is unrepresentable.

The maximum gap is an L-infinity lower bound on the Euclidean gap. It uses no squaring or square root. If a later query uses this bound to prune a subtree, a strict comparison is necessary to preserve equal-distance candidates. A bound on an abstract box does not by itself certify a floating-point primitive output lies inside that box. This is a numerical foundation, not a claim of a complete nearest-surface hierarchy.

Native regression cases exercise positive and negative coordinates around 1e200, representable 5e200 and 5e-200 gaps, centers near 1e308, and gap lower bounds. No throughput result is inferred from these cases.
