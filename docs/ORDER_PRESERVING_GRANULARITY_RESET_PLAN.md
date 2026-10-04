# Order-preserving granularity reset (plan)

This is an unimplemented design for the O(M) reset claimed in C91 §4.1,
[tex 339](../papers/chazelle1991-transcribed.tex). The current implementation
still uses comparison sorting, as recorded in [DEVIATIONS.md](DEVIATIONS.md).
`C91 tex N` and `tex N` below refer to line N of that local transcription.

The idea is to preserve the already ordered boundary pieces while removing
chords, then serialize that inherited order. Sorting an arbitrary collection
of pieces is unnecessary if each deletion maintains their boundary order.
This is a derived implementation plan for tex 339, not an algorithm spelled
out verbatim in the paper or a claim that the current departure is resolved.

M counts the input submap's regions, chords, arcs, and decomposition records;
these sizes have the same asymptotic order. Use M+1 if counting only chords,
to include a chordless map. The curve may have many more vertices than M.
Tex 106 and tex 133 require succinct enumerations and a shared immutable input
table: the proposed reset must neither scan that curve nor allocate arrays
indexed by all its vertices.

The specialized path would start from a compact, conformal submap in normal
form and increase its granularity. It would operate on a mutable copy, leaving
the stored canonical map and its ray structures intact. It would handle chord
deletion and local arc gluing; general insertion/fusion normalization would
retain its separate O(M log M) budget permitted by tex 276.

## 1. Initialize boundary-order links in O(M)

Walk the existing canonical arc table once and initialize a circular doubly
linked list. Store predecessor/successor indices and arc-to-entry mappings
in reset-local arrays indexed by arc records. Keep those IDs stable until
final serialization. The normal-form input premise supplies the initial order
(tex 138); no sort or traversal of the entire input curve is needed.

## 2. Preserve that order during contraction

Keep the current bounded worklist in
[granularity.cpp](../src/algorithm/merge/granularity.cpp), including the bounded rechecks
documented in [DEVIATIONS.md](DEVIATIONS.md).
With e initial chords, there are e initial work items and at most four added
items per removal, hence at most 5e items.

At each local glue in `Submap::remove_chord` in
[submap.cpp](../src/algorithm/submap/submap.cpp):

1. Identify the logical before/after entries using the chord-adjacency and
   endpoint rules, and assert that they are consecutive at that junction.
2. Replace them with their union at the before-entry's logical position.
3. Repair only neighboring links and the correspondence to the surviving arc.

The retained numerical row does not establish its logical boundary position.
Gluing a point arc, for example, can change that row's first endpoint to the
other arc's endpoint.

The hooks must cover both null-chord branches and their two glues, nonvertex
endpoints, companion contacts, endpoint turnarounds, the circular origin, and
removal of the final chord. The last case leaves a one-entry ring representing
the closed double-boundary arc. Zero-length entries must retain the canonical
zero-before-nonzero ordering at a shared start.

**Invariant and conditional proof:** every live list entry represents its
current boundary interval, and list order matches clockwise boundary order.
Initially this holds by normal form. Replacing consecutive intervals by their
union preserves all other intervals' order, including across the circular cut.
This follows the cleanup/gluing operation at tex 94-96. Conformality bounds
the number of glues and adjacency updates per removal, so their list work is
O(1) per removal and O(M) altogether.

The correspondence between actual glue cases and these consecutive intervals
remains an implementation and validation obligation. The code that updates
the order must still be written and checked against this induction.

## 3. Serialize canonical order and remap references in O(M)

Find the canonical first live entry with one minimum-key scan, using the exact
traversal-position, symbolic-height, and point-arc comparator already used by
`Submap::normalize` in [normalization.cpp](../src/algorithm/submap/normalization.cpp).
Walk the ring from that entry. This rotates an inherited ordered sequence;
it does not sort arbitrary records.

Write the live region, chord, and arc tables while constructing old-to-new
maps. Remap every chord-adjacency slot, arc-region pointer, region incidence,
`start_arc`, `end_arc`, and LEFT/RIGHT boundary index. Each table record and
bounded adjacency slot is visited O(1) times. A linear adjacent-key check,
with the circular cut handled explicitly, asserts the final canonical order.

## 4. Reuse the existing O(M) tree-decomposition builder

Rebuild the decomposition on the compacted surviving tree with
[tree_decomposition.cpp](../src/algorithm/submap/tree_decomposition.cpp). Contraction
can invalidate the old decomposition's balance and IDs; deleting dead nodes
from it is insufficient. Mark the new decomposition clean only after its
compact-index references and actual `region[0]`/`region[1]` child sides are valid.

For completeness, this stage's linear bound is already implemented. One
iterative traversal roots the R surviving regions and records preorder
intervals `[begin[v], end[v])`. A deterministic height-balanced sequence stores
each remaining component in that order, with record counts and maximum `end`
values. Its original-subtree intersections are contiguous intervals, counted
by `D_F(v) = lower_bound_F(end[v]) - rank_F(v)`.

For a component of size s, select w at zero-based position floor(s/2).
As a searched preorder prefix grows toward w, its deepest recorded ancestor
of w moves downward, and that ancestor's subtree size never increases.
Binary search finds the last prefix whose ancestor z has
`D_F(z) > floor(s/2)`, using O(log²(s+1)) query work. The parent branch and
the child branch toward w each have at most floor(s/2) regions. Other child
branches occupy intervals excluding the median position and cannot be larger
than floor(s/2). Thus z is an actual centroid.

With m=s-1 edges and largest centroid branch B, degree at most four gives
`ceil(m/4) <= B <= floor(s/2)`. Cutting its incident chord leaves B-1 and
m-B edges, both at most `floor(3m/4)`, exactly as required by tex 114. This cut
is auxiliary decomposition state; the surviving submap chord is not removed.
Splitting and joining the balanced sequence avoids copying whole components.

There are O(R/2^j) components in the size range `2^j <= s < 2^(j+1)`: the
edge-balance guarantee gives only constant nesting within each range along
a root-to-leaf path. Total construction work is therefore
`O(R * sum_{j>=0} (j+1)^2 / 2^j) = O(R)`, since that series equals 12.
Labels, sequence records, cut flags, and the 2R-1 output nodes occupy O(R)
space. Tex 116 notes that "optimal methods exist" for the decomposition; the exact
median-prefix query above is a derived construction, not a quoted paper step.

## Complete budget and adoption requirements

| Proposed reset stage | Time | Extra space |
| --- | --- | --- |
| Copy the submap and initialize order links | O(M) | O(M) |
| Existing contraction worklist and local list splices | O(M) | O(M) |
| Canonical serialization and reference remapping | O(M) | O(M) |
| Existing fresh tree-decomposition builder | O(R), hence O(M) | O(R) |
| Final normal-form/granularity checks with bounded helpers | O(M) | O(M) |
| Total, after arc-order maintenance is verified | O(M) | O(M) |

For several initial maps, this is O(sum M_i), matching tex 339's reset budget
in the paper's arithmetic-operation model.

A later implementation would add a deletion-only normalization path and
replace only `reset_chain_granularity`'s general normalization call in
[up_phase.cpp](../src/algorithm/visibility/up_phase.cpp). It must preserve contraction
eligibility, rechecks, and removal order. No curve-sized scan, repeated global
scan inside a contraction, or whole-component copy may enter that path.

Assertions must verify the source normal form and granularity increase,
consecutive glue entries, successful remapping, canonical order, centroid
balance, chord/region bijections, and child-side identities. Use final O(M)
passes or already-budgeted local operations, with overflow-safe integer bounds.

Tests must exercise point/null arcs, both null-chord branches, clipped
nonvertex endpoints, turnarounds, circular-origin glues, cascades, and the
final-chord closure. The current normalizer can supply a **test-only oracle**
for canonical tables and references. Check §2-§4, equal-height/exact-geometry
and LT79 integration, transformed and nonroot chains, sanitizer builds, and
the normal production library without expensive diagnostics. Operation
counters must bound splices, table visits, and decomposition work on adversarial
families, and confirm that stored canonical maps and ray structures are intact.

The current sort must not remain in production as a recovery path for a failed order
invariant. Keep the reset entry in [DEVIATIONS.md](DEVIATIONS.md) until the
complete replacement exists and its local O(M) bound and normal-form contract
have been verified.
