# Projection Overlap for the Square and Other Convex Bodies

Corrected English edition of research draft v0.2, 26 December 2026

[Read the 14-page PDF](OpaquePackets_EN_errata.pdf) or [download the editable Word manuscript](OpaquePackets_EN_errata.docx).

A barrier for a planar convex body meets every line that intersects the body. This draft studies how repeated projection coverage constrains the length of a barrier. It gives a candidate lower bound for general convex bodies, with examples for the square, the disk, an equilateral triangle and ellipses.

**Status.** The proofs await independent review. The proposed unrestricted bound for the unit square is 2.01948. The larger thresholds on pages 2 and 10–11 have additional hypotheses. The manuscript makes no claim to a record.

## What changed on page 3

The earlier formula omitted the portion of the projected union outside the target interval. Let $E(t)$ denote coverage in excess of the first hit, $O(t)$ the length of the exterior part of the projected union, $M(t)$ the sum of projected lengths, $w(t)$ the width and $h(t)$ the uncovered target length. The corrected identity is

$$
E(t)+O(t)=M(t)-w(t)+h(t).
$$

The right side bounds repeated coverage and exterior multiplicity separately. Adding those two quantities can double-count repeated exterior hits.

## Reading guide

| Pages | Topic |
| --- | --- |
| 1–2 | Proposed bounds and the effect of restricting the barrier to an enlarged square |
| 3–5 | Finite approximation, the correction, the two-point kernel and the angular estimate |
| 6–8 | Determinant estimate, scalar test and obstacle problem |
| 9 | Universal constant and examples |
| 10–11 | Conditional bounds from four groups of segments |
| 12 | Review of the earlier endpoint rearrangement argument |
| 13–14 | Interval experiment, open checks, references and contributions |

## Reproduce the computations

Use Python 3.10 or later. The two scripts share a directory and require only the standard library.

```sh
python verify.py
python packets.py
```

Compare the first output with [scalar_output.txt](scalar_output.txt) and the second with [packet_output.txt](packet_output.txt).

- [verify.py](verify.py) uses rational interval arithmetic for the numerical checks. The reported margin measures slack in the scalar inequality. It is not an extra length increment.
- [packets.py](packets.py) imports the interval routines from the first script and encloses the determinant integral for the four-segment example. The 32-part run uses 8,128 unordered pairs of distinct pieces.

These checks cover the arithmetic. They do not establish the geometric or PDE arguments, verify external certificates or test arbitrary barriers.

## Contributions

The project initiator chose the research direction and emphasized methods applicable to multiple convex bodies. Astra (ChatGPT, OpenAI) assisted with mathematical derivations, implementation, internal checks, the page 3 correction and the English translation. Qwen suggested combining wave packets with interval arithmetic.
