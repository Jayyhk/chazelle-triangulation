# Deviations from the cited papers

These are the places where the implementation departs from C91, LT79 or FM84 as
printed, and why. An entry exists only where the printed words admit no
consistent reading. Either the printed algorithm is wrong (a *correction*,
shown by a counterexample), or the paper contradicts itself (a
*contradiction*, where the entry names the instruction followed and the one
departed from). Ambiguous wording, and behavior another paper instruction
requires, are not deviations. Entries are ordered by paper position (C91 by
line, then LT79, then FM84); a new entry is inserted at its place. Code never
cites an entry; entries cite the code and tests.

`tex N` is line N of the local transcription in [papers/](../papers/). Each
quoted passage matches the original publication; printed page numbers are
given. Every entry is pinned by a named regression test.

## 1. C91 tex 170: arc-cutter maps are semigranular (contradiction)

**Paper:** the arc-cutter oracle must supply, for each non-exempt piece ᾱⱼ, "an
h(γᵢ)-granular conformal submap of V(ᾱⱼ) ... in normal form" (tex 170(3);
p. 501). The Lemma 4.1 proof, which builds this oracle, decomposes α′ into
"O(λ) pieces for which we have conformal submaps of granularity at most
2^⌈β⌈βλ⌉⌉" and states "We verify that all the requirements of the arc-cutting
oracle are satisfied by this decomposition", with h(γ) ≤ 2^⌈β⌈βλ⌉⌉
(tex 343-346; p. 517). The maps available for those pieces are the stored
canonical submaps (tex 341).

**We do:** follow tex 343-346. Both cutters (`UpPhase` and the region-boundary
cutter in `src/visibility/region_oracles.cpp`) hand out the stored canonical
map of each piece. The cutter contract (`src/merge/oracle.h`) asserts a tree
decomposition and, in checked builds, conformality and h-semigranularity.

**Why the two instructions conflict:** granularity is not monotone in γ.
Criterion (i) of γ-granularity (tex 120) bounds every region's weight by γ.
Criterion (ii) (tex 121) requires that contracting any tree edge incident to a
node of degree less than 3 produce weight above γ. Raising γ preserves (i) and
can break (ii); lowering γ preserves (ii) and can break (i).
- A canonical grade-0 map is 1-granular. Each of its two chords contracts to
  weight 2, so it is not 2-granular.
- A canonical grade-1 map is 2-granular, but a region of weight 2 makes it not
  1-semigranular.

A single cut contains pieces of both grades, so no single h makes every
supplied map h-granular. `check_up_phase_unexempted_piece_conformance`
(`tests/c91-s4.1-tests.cpp`) and `check_region_boundary_unexempted_piece_conformance`
(`tests/c91-s4.2-down-phase-tests.cpp`) each cut a subarc into a partial edge, a grade-0
chain and a grade-1 chain, and assert that no h ≤ γ makes both canonical maps
h-granular.

**Why tex 343-346 suffices:** the only consumer of these maps is Lemma 3.2's
search (tex 246; p. 509), which uses two properties.
1. "There are only O(h(γ₂)) vertices in the region" at a leaf. This needs only
   region weight at most h, i.e. h-semigranularity. A grade-k piece's
   canonical map is 2^⌈βk⌉-granular with k ≤ ⌈βλ⌉ (tex 339-341), so its weights
   are at most 2^⌈β⌈βλ⌉⌉ = h.
2. "The depth of the tree is O(log γ₂)". A piece has at most γ edges, hence
   O(γ) regions, and the tree decomposition has depth logarithmic in the number
   of regions (tex 114).

Criterion (ii) at h is never used. Each cutter query therefore keeps tex 246's
O(f(γ₂)(h(γ₂) + log γ₂)) bound. `check_cut_contract_requires_semigranular_maps`
(`tests/c91-s4.1-tests.cpp`) checks that the contract accepts the canonical maps
and rejects a 4-granular map with a region heavier than h = 2.

## 2. C91 tex 246: the vertices of the end pieces are tested (correction)

**Paper:** Lemma 3.2's search cuts the arc A₁ with the arc-cutter into at most
g(γₗ) subarcs and says: "Except for at most two single-edge subarcs attached to
the endpoints of A₁ (which we ignore), for each subarc α we have a normal-form
h(γₗ)-granular conformal submap S_α of V(ᾱ). We search each subarc in turn,
stopping as soon as we find a good vertex or point, if ever" (tex 246;
p. 509). Restoring conformality applies Lemma 3.2 "to every pair of
nonconsecutive arcs" and relies on Lemma 3.3: if a region has k > 4 arcs, some
nonconsecutive pair has "Aᵢ has a vertex of ∂C that sees Aⱼ" (tex 257-260,
267; p. 510).

**We do:** `find_visible_point` (`src/merge/conformality.cpp`) searches the
subarcs with maps as printed. It also tests each vertex of an end piece that
lies on A₁ and is not inside a companion, by one local shot
(`try_candidate_vertex`).

**Why the printed rule is wrong:** when A₁ contains no complete edge, the
cutter returns only end pieces, so ignoring them searches nothing. This happens
when A₁ runs from a point inside an edge, around one vertex w, to a point
inside the next edge, or doubles back around an endpoint of C₁ or C₂, since no
piece may double back (tex 246). If w is the only vertex of the region that
sees across, Lemma 3.3's pair is never found and restoration cannot progress.

**Counterexample:** `check_end_piece_vertex_sees_across`
(`tests/c91-s3-e2e-tests.cpp`) triangulates the polygon (5,4), (6,1), (3,3), (0,0),
(2,6), (4,5), whose x and y coordinates are all distinct.
- Padding (tex 316) gives the curve (5,4), (5.5,2.5), (6,1), (4.5,2), (3,3),
  (1.5,1.5), (0,0), (2,6), (4,5), with C₁ = edges 0-3 and C₂ = edges 4-7.
- After fusion one region has five arcs:
  - the left side of edge 6, heights 2.5 to 6;
  - the arc around (2,6);
  - the right side of edge 6, heights 6 to 1.5;
  - the right side of edge 4, heights 1.5 to 3;
  - A₁ on edge 0, from its right side at height 3, around v₀ = (5,4), to its
    left side at height 2.5.
- A₁ contains no complete edge, so the cutter gives two single-edge end pieces
  and nothing else.
- The leftward ray from v₀ at height 4 meets edge 6 at x = 4/3 on its right
  side, so v₀ sees the third arc, which is not consecutive with A₁. No other
  point of the region sees a nonconsecutive arc.
- With the end pieces ignored as printed, every pair returns nothing and the
  Lemma 3.3 assertion in `restore_regions` fails on this input. The same
  change also fails 12 of the 31 test suites. With the correction the polygon
  triangulates into 4 triangles.

**Why the correction is right:** an end piece is a single edge, so its only
vertices are its two ends. A vertex of A₁ that sees A₂ therefore lies either
in a searched subarc, where the printed search finds it, or at an end of an
end piece, where the added shot tests it. So Lemma 3.2 reports a good vertex
whenever one exists. The added work is at most four local shots per A₁, each
within tex 246's O(f(γ₂)) test cost, so Lemma 3.2's bound and Lemma 3.4's total
are unchanged.

## 3. C91 tex 276: granularity enforcement rechecks chords (correction)

**Paper:** tex 276 enforces granularity by processing "each exit chord in turn"
and states: "Chords need be processed only once since the removals cannot make
any chord removable if it was not already so before." It concludes that
γ-granularity "can be enforced in this nondeterministic fashion in time linear
in the size of the submap tree" (p. 512).

**We do:** after each contraction, `enforce_granularity`
(`src/merge/granularity.cpp`) re-enqueues every chord incident to the merged
node.

**Why the printed claim is false:** removability has two parts.
- **Weight.** A contraction keeps every arc of both nodes, so merged weights
  never decrease (tex 106).
- **Degree.** This part is not monotone. Criterion (ii) constrains only
  contractions "incident upon at least one node of degree less than 3"
  (tex 121; p. 496). Contracting an edge (A, L) with deg L = 1 leaves A with
  degree deg A - 1. So an edge joining two degree-3 nodes is ineligible when
  first tested, but becomes eligible after a neighboring contraction. If γ
  exceeds the whole double-boundary weight, it is then removable.

Tex 276 prescribes no processing order, so the claim fails for any order that
tests such an edge first. Reading "removable" as the weight test alone would
make the sentence true, but would contradict tex 276's "the removal keeps the
submap conformal": merging nodes of degree 3 and 4 gives degree 5 > 4
(tex 114).

**Counterexample:** `check_degree_drop_recheck` (`tests/c91-s3.3-tests.cpp`) builds a
§3.2-conformal comb submap: a 13-vertex curve with 11 chords, 12 nodes, maximum
degree 4, and region weights ≤ 8. It sets γ = 100, above the double-boundary
weight 2·12 = 24; tex 276 and Lemma 3.5 (tex 279) admit any γ ≥ γ₂. The test
reverses the chord order and asserts what happens:
- The chords tested first, r10-r11 (degrees 3, 4), r9-r11 (3, 4) and r0-r9
  (3, 3), each join two nodes of degree ≥ 3.
- A once-only pass in that order leaves exactly those three chords live.
- Each is then incident to a node of degree < 3, with contraction weights 8, 17
  and 17 ≤ γ. Those are three criterion-(ii) violations, so the result is not
  100-granular.
- `enforce_granularity` contracts the same input completely.

**Why the correction is right and linear:** a chord's eligibility, weight test
and adjacent arcs depend only on its two endpoint nodes, and a contraction
changes only the merged node. So when the worklist empties, every live chord
satisfies criterion (ii), and `enforce_granularity` asserts this.

Let m be the number of chords on entry. There are m initial work items and at
most m removals. Each removal adds at most 4 items: the eligible endpoint has
degree ≤ 2 and the other ≤ 4 (tex 114), so the merged node has degree
≤ 4 + 2 - 2 = 4. Total pops are therefore ≤ 5m. Each test and contraction
touches only the ≤ 4 incident chords of two regions, so it costs O(1). Time and
space are O(m), the tex 276 bound, so Lemma 3.5 and the overall O(n) are
preserved.

## 4. LT79 Steps 6-9: they run only when the middle part costs more than 2/3 (contradiction)

**Paper:** Steps 6-9 carry no condition. Step 8 says "Choose any nontree edge
(v₁, w₁)" (tex 603; p. 186). Step 10 says "Use the cycle found in Step 9 and
the levels found in Step 4 to construct a satisfactory vertex partition as
described in the proof of Lemma 3" (tex 643-645; p. 187). That proof uses a
cycle only when "the middle part has cost exceeding 2/3". Otherwise it takes
A as "the most costly part of the three", B as "the remaining two parts", and
C as "the set of vertices on levels l₁ and l₂" (tex 296-300; p. 181).

**We do:** follow Lemma 3's case split. After Step 5,
`partition_connected_graph` (`src/separator/planar_separator.cpp`) tests the
middle band's cost. At most 2/3, it returns Lemma 3's first partition, with C
the algorithm's levels l₀ and l₂. Above 2/3, it runs Steps 6-9 and uses the
cycle.

**Why the instructions conflict:** the printed order cannot always be
followed. Take the path a-c-b with root c:
- Step 4 gives l₁ = 1 and k = 3.
- Step 5 gives l₀ = 1, since 2 ≤ 2√3, and l₂ = 2, since 0 ≤ 0.
- The middle band, levels l₀ + 1 to l₂ - 1, is empty. Step 6 shrinks the
  graph to the single vertex x, and Step 8 has no nontree edge to choose.

The same happens whenever Step 5 returns l₀ = l₁ and l₂ = l₁ + 1. Step 5
never leaves exactly one vertex in the middle band. If level l₁ held a single
vertex, then 1 ≤ 2√k would make l₀ = l₁. If level l₁ + 1 held a single
vertex, then 1 ≤ 2√(n - k) would make l₂ = l₁ + 1.

A middle band costing more than 2/3 has at least two vertices. With x the
graph of Step 7 then has at least three vertices, so its triangulation has a
nontree edge. Where the printed order can be followed and the middle costs at
most 2/3, Step 10 discards the cycle, so the two orders give the same
partition.

`check_light_middle_skips_cycle` (`tests/lt79-separator-tests.cpp`) runs the path a-c-b
rooted at c and the 5-vertex path rooted at an end. Both have an empty middle
band, and both separate on levels l₀ and l₂ alone. Without the case split,
both stop at the shrink step's assertion that the middle band is nonempty.

**Time:** O(n). The test costs O(1) after Step 5.

## 5. LT79 Step 9: the scan alternates over both cycles (contradiction)

**Paper:** when neither (vᵢ, y) nor (y, wᵢ) is a tree edge, Step 9 says: "Scan
the tree edges inside the (y, wᵢ) cycle, alternately scanning an edge in one
cycle and an edge in the other cycle. Stop scanning when all edges inside one
of the cycles have been scanned" (tex 629-631; p. 187). The time proof counts
"the number of edges scanned inside the (vᵢ, y) and (y, wᵢ) cycles". It relies
on "For every two edges scanned during an iteration of Step 9, at least one
edge is inside the current cycle but outside all subsequent cycles"
(tex 656-666; p. 188).

**We do:** follow the alternation and the time proof. `improve_cycle`
(`src/separator/planar_separator.cpp`) steps the two cycle scans in turn and
stops when one finishes. Checked builds also run both scans to completion and
assert that at most twice the smaller side plus one edge are scanned.

**Why the instructions conflict:** the first clause names a single cycle, but
the alternation, the stopping rule and the time proof all need both. The
nontree edge (vᵢ, wᵢ) is unordered, so "the (y, wᵢ) cycle" is an arbitrary one
of the two. Scanning it alone costs the larger side's edges whenever it is the
larger one, and the proof's two-edges-for-one argument then fails.

`check_step9_scans_both_cycles` (`tests/lt79-separator-tests.cpp`) runs 40 grid, diagonal
grid and wheel graphs. Their 140 such iterations scan 137 edges, while the
larger sides contain 64,682. Every graph stays within 6n plus the number of
iterations. On two of them, scanning the larger side each time would exceed
that bound.

**Time:** O(n), by the tex 656-666 argument.

## 6. FM84 Algorithm 3: the step after a removal avoids the extrema (correction)

**Paper:** after emitting a triangle, tex 432-435 saves `save = prev(current)`,
removes `current`, and continues at `next(first)` if the removed vertex equals
`first`, otherwise at `save` (p. 160). `first` is the argument Algorithm 2
passes to `triangulate_monotone(first, last)` (tex 354-355, 367, 374, 379),
which is a list head or diagonal endpoint, not an extremum. Algorithm 3 begins
at `current = next(start)` (tex 423). `start` is the topmost vertex if the
monotone chain is on the right, and the bottommost if it is on the left
(tex 420-421).

Correctness needs `current` to stay a chain vertex.
- The ear-emptiness argument (tex 448-452) places any contained vertex's height
  between those of `prev(current)` and `next(current)`.
- The induction (tex 453-457) rests on "we do not remove the topmost or
  bottommost vertex".

Inputs are clockwise (tex 182), with no collinear adjacent or horizontal edges
(tex 183-185). Angles ≤ π count as convex (tex 447), and convexity is tested by
a cross product (tex 491-494).

**We do:** `triangulate_unimonotone` (`src/triangulation/triangulation.cpp`)
never consults `first`. It derives `start` from the piece's extrema: the bottom
extremum when `next(top)` is the bottom (the chain is on the left), and the top
extremum otherwise. Counterclockwise pieces are reoriented first. It begins at
`next(start)`. After each removal it continues at the saved predecessor, unless
that is `start`; then it continues at the new `next(start)`. This replaces the
printed test `current = first` with `save = start`, and `next(first)` with
`next(start)`.

**Why the printed rule is wrong:** each printed branch can make `current` a
height extremum, whose ear need not be empty. After the bad triangle, the
remaining three-vertex cycle winds counterclockwise. Every cross-product test
on it then reports a reflex angle, so the `while` loop (tex 424) never
terminates. `tests/fm84-triangulation-tests.cpp` runs the printed rule, step-capped,
on three valid inputs. For each, it asserts the emitted triangles, the three
negative side determinants that place vertex 3 strictly inside the bad
triangle, the overlap shown by doubled areas, and positive orientation of the
final cycle.

1. **Backtracking onto `start`** (`check_endpoint_backtracking`). Take
   `0: (0,8), 1: (6,6), 2: (4,4), 3: (1,2), 4: (0,0)`.
   - The doubled signed area is -44, so the polygon is clockwise and simple.
     Heights are distinct and there are no horizontal edges.
   - The extrema 0 and 4 share the closing edge, and 0→1→2→3→4 strictly
     decreases in y, so the polygon is unimonotone (tex 334-337), with
     `start = first = 0`.
   - Vertex 1 is convex and gives triangle (0,1,2). Since 1 ≠ `first`,
     `current = save = 0`.
   - The angle at 0 is convex, and triangle (4,0,2) strictly contains vertex 3:
     the side determinants are -8, -20 and -4.
   - Doubled triangle area reaches 16 + 32 = 48, more than the polygon's 44.
     The cycle 2→3→4 has orientation +4.
2. **Jumping forward onto the other extremum** (`check_forward_jump_to_extremum`).
   Take `0: (3,3), 1: (2,0), 2: (-2,8), 3: (0,5), 4: (1,4)`.
   - The doubled signed area is -14, and no three points are collinear.
   - The chain 2→3→4→0→1 strictly decreases, so `start = 2`, the bottom
     extremum is 1, and Algorithm 2 yields `first = 0`.
   - Vertices 3 and 4 are reflex, and vertex 0 gives triangle (4,0,1). The
     removed vertex equals `first`, so `current = next(first) = 1`, the bottom
     extremum.
   - Triangle (4,1,2) strictly contains vertex 3, with determinants -3, -4 and
     -1. Doubled triangle area is 7 + 8 = 15, more than 14.
   - No backtrack onto `start` occurs, so guarding only that case is not enough.
3. **No choice of `first` helps** (`check_every_list_head`). Take the clockwise
   hexagon `0: (-2,1), 1: (-9,5), 2: (-10,6), 3: (-1,9), 4: (0,10), 5: (2,0)`.
   - The doubled signed area is -117, no three points are collinear, and
     5→0→1→2→3→4 strictly increases, so `start = 5`.
   - Under each of the six input rotations, Algorithm 2 makes the list head
     `first`. The printed rule then emits (4,5,2) when the head is vertex 0,
     and (4,5,1) otherwise.
   - Both triangles strictly contain vertex 3, and doubled triangle area
     reaches 123, more than 117.

Each test also pins the corrected triangle sequence. For case 1 it is (0,1,2),
(0,2,3), (0,3,4).

**Why the correction is right:**
- **Correctness.** The chain vertices strictly between `start` and `current`
  stay reflex. While at least four vertices remain, tex 443-448 guarantees a
  convex chain vertex. So `current` never reaches either extremum, every
  removed vertex is a chain vertex, and tex 448-457 apply unchanged.
  Assertions keep both extrema until m - 2 triangles leave a two-vertex list.
- **Step bound.** A piece of m vertices has m - 2 deletions. Let r be the
  number of chain vertices strictly between `start` and `current`.
  - r starts at 0, rises by one on each forward step and falls by one on each
    backward step.
  - A deletion whose predecessor is `start` resets r to 0, and r is 0 at exit.
  - So forward steps equal backward steps, and both are at most m - 3.
  - Convexity tests number (m - 2) + forward ≤ 2m - 5.
- **Total length.** Algorithm 2 inserts d ≤ n - 3 non-crossing diagonals, and
  each adds two boundary occurrences. Total piece length is therefore
  n + 2d ≤ 3n - 6, and Algorithm 3 over all pieces is O(n) (tex 467-468).
