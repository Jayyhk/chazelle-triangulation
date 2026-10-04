# Confirmed deviations from the cited papers

Only **established, current departures** belong here. Each entry identifies the
paper instruction, a concrete contradictory implementation behavior, and its
complexity consequences. Ambiguous wording, hypotheses, corrected historical
exceptions, and behavior required by another explicit paper instruction are
excluded. Where the paper contradicts itself, the entry names the instruction
the implementation departs from and the instruction it follows instead.
Absence from this list is not a certificate of compliance. Entries are ordered
by where the departed-from instruction appears: C91 by tex line, then LT79, then
FM84.

Every entry's witness is pinned by a named regression test. Statements marked
*audit* were reproduced on scratch builds on 2026-11-26 and are not asserted by
a test.

Scope covers the implemented C++ visibility-map construction through C91 §4.2
and its LT79 separator, plus FM84 visibility-to-trapezoid extraction and
Algorithms 2-3, including triangle output and vertex adjacency. `FM84 tex N`
refers to [FM84's local transcription](../papers/fournier-montuno1984-transcribed.tex).
`C91 tex N` and
`LT79 tex N` refer to [C91's local transcription](../papers/chazelle1991-transcribed.tex)
and [LT79's local transcription](../papers/lipton-tarjan1979-transcribed.tex).
Each cited paper passage was checked against the original publication's scan;
printed and PDF page numbers are given.

## 1. C91 §3.3: removable chords require bounded rechecks

**Paper:** C91 tex 276 enforces granularity by processing "each exit chord in
turn" and states: "Chords need be processed only once since the removals cannot
make any chord removable if it was not already so before." It concludes that
γ-granularity "can be enforced in this nondeterministic fashion in time linear
in the size of the submap tree". The wording is identical in the original
publication, p. 512 (PDF page 28). Criterion (ii), tex 121 (p. 496, PDF page 12),
constrains only contractions "incident upon at least one node of degree less
than 3". Conformal submap trees have node degree at most 4 (tex 114, p. 495,
PDF page 11). A region's weight is its longest arc (tex 106), and contracting
a tree edge removes its chord (tex 110).

**Established contradiction:** removability has two components. The weight
component is monotone: a contraction keeps every arc of both nodes, so merged
weights never decrease (`src/algorithm/submap/granularity_queries.cpp:83`
starts from max(w0, w1)). The degree component is not monotone. Contracting
an edge (A, L) with deg L = 1 leaves A with degree deg A - 1. An edge joining
two degree-3 nodes is therefore ineligible when first tested but becomes
eligible after a neighboring contraction. When γ exceeds the whole
doubled-boundary weight, it is then removable. Tex 276 prescribes no
processing order, so the monotonicity sentence is false for any order that
tests such an edge first. Reading "removable" as the weight test alone would
make the sentence true, but would contradict tex 276's "the removal keeps the
submap conformal": merging nodes of degree 3 and 4 gives degree 5 > 4.

`tests/s3.3-tests.cpp::test_degree_drop_recheck` builds the §3.2-conformal
comb submap: a 13-vertex curve with 11 live chords, 12 nodes, maximum degree 4,
and region weights ≤ 8. It sets γ = 100, above the doubled-boundary weight
2·12 = 24; tex 276 and Lemma 3.5 (tex 279) admit any γ ≥ γ₂. The test reverses
the chord table and asserts that the chords tested first, r10-r11 (degrees 3, 4),
r9-r11 (3, 4) and r0-r9 (3, 3), each join two nodes of degree ≥ 3. A
test-local once-only pass over that order, using only the public `Submap` API,
leaves exactly those three chords live. Each is now incident on a node of
degree < 3, with contraction weights 8, 17 and 17 ≤ γ: three criterion-(ii)
violations, and `is_granular(100)` fails. Production `enforce_granularity`
contracts the same input completely. *Audit:* deleting the re-enqueue loop from
`enforce_granularity` makes the criterion-(ii) postcondition assertion abort in
`s3.3-tests`, `s3-e2e-tests`, `s4.1-tests`, `s4.2-tests`, `down-phase-tests`
and `equal-y-tests`, so the pipeline's own processing orders reach the
degree-drop case.

**Implemented correction:** after each contraction,
`src/algorithm/merge/granularity.cpp:71-84` (mirrored in
`src/animation/merge/granularity.cpp:86-99`) re-enqueues every chord incident
to the surviving node. A chord's eligibility, weight test and adjacent arcs
depend only on its two endpoint nodes, and a contraction changes only the
merged node. So when the worklist empties, every live chord satisfies
criterion (ii), as asserted at `granularity.cpp:104-112`. This restores the
tex 121 definition and the γ-granularity Lemma 3.5 claims (tex 279). It
departs only from the once-only processing instruction.

**Time:** let m be the chord-table size on entry. In the merge path
(`merge.cpp:88`) every slot is live, because neither fusion nor §3.2 removes
chords. There are m initial work items and at most m removals. Each removal
adds at most 4 items: the eligible endpoint has degree ≤ 2 and the other ≤ 4
(tex 114), so the merged node has degree ≤ 4 + 2 - 2 = 4 (asserted at
`granularity.cpp:78`). Total pops are ≤ 5m; the fixture uses 11 initial and
16 added items. Each test and contraction touches only the ≤ 4 incident chords
of two regions, so each costs O(1) by conformality. Time and space are
O(m) = O(n₁/γ₁ + n₂/γ₂ + 1), the tex 276 bound, so Lemma 3.5 and overall O(n)
are preserved. Checked builds with `CHAZELLE_EXPENSIVE_ASSERTS` recount live
chords on each call and are not linear.

## 2. C91 §4.1: the granularity reset is not linear once normal form is restored

**Paper:** the Lemma 4.1 proof resets each input map Sᵢ to γ = 2^⌈βλ⌉
"(Section 3.3)". It states that "the time to do that is proportional to the
total number of chords in all the Sᵢ … O(2^(λ(1-β)))" (C91 tex 339; original
p. 517, PDF page 33), and repeats that "the initial cost of resetting the
granularity is only O(2^(λ(1-β)))" (tex 351; p. 518, PDF page 34). Neither
passage mentions normal form. But Lemma 3.5, which then merges the Sᵢ,
requires "normal-form γᵢ-granular conformal" inputs (tex 279; also tex 166).
Contraction invalidates normal form, including the tree decomposition
(tex 139). The paper's only normal-form procedure costs O(m log m): tex 276
(p. 512, PDF page 28), via the tree decomposition of tex 116 ("We use this
result below"; p. 496, PDF page 12). So the publication does not attain its
stated reset bound with its own declared method. The cost of re-establishing
normal form is not accounted for at tex 339/351.

**Established departure:** `UpPhase::compute_canonical_portion`
(`src/algorithm/visibility/up_phase.cpp:391-445`) resets each partition chain
through `reset_chain_granularity` (`up_phase.cpp:476-491`). That copies the
stored canonical map (line 479), calls `enforce_granularity` (line 483), and,
whenever a chord was removed, calls `Submap::normalize` (line 484). A reset
that removes nothing leaves the map unchanged and still in normal form, so it
skips the sort (asserted by `is_normal_form` in checked builds). Normalization
is required whenever a chord is removed:
`remove_chord` marks the decomposition dirty (`submap.cpp:259`), and `merge`
asserts that its inputs have decompositions (`merge.cpp:31-35`).

`normalize` (`src/algorithm/submap/normalization.cpp:149-201`) compacts in
O(M) and rebuilds the tree decomposition in O(M). In
`tree_decomposition.cpp`, each component of size s costs an O(log² s) centroid
search plus O(log s) AVL split/join, and every cut leaves at least ⌈m/4⌉ edges
on each side (lines 336-341). But `normalize` orders the arc table with a
comparison `std::sort` (`normalization.cpp:157`). A reset that removes chords
therefore costs O(M log M) rather than tex 339/351's O(M). The log factor comes from this
arc sort, not from tex 116's decomposition budget, which the implementation
does not use.

The down-phase reaches the same reset through
`RegionBoundaryGeometry::canonical_original_piece` (`region_boundary.cpp:229`).
`canonical_region_boundary` then contracts every piece a second time, to the
merge's γ, normalizing whenever that removes a chord
(`region_oracles.cpp:275-276, 284-285`). An order-preserving O(M) reset is
designed, but not implemented, in
[ORDER_PRESERVING_GRANULARITY_RESET_PLAN.md](ORDER_PRESERVING_GRANULARITY_RESET_PLAN.md).

**Time:** β = 1/5. Minimal padding keeps the curve below 2n vertices. Tex 316
pads only "if necessary"; minimal p is an implementation choice, asserted at
`chain.cpp:23-30`.

*Up-phase.* At merge grade λ the partition has at most two chains per grade
k < λ (tex 339; `up_phase.cpp:18-56`). Copying, contraction and compaction
cost O(Σ_k M_k), where M_k = O(2^(k-⌈βk⌉) + 1) by Lemma 2.3 (tex 126). That is
tex 339's own O(2^((1-β)λ) + λ). After contraction to γ = 2^⌈βλ⌉, Lemma 2.3
leaves O(2^(k-⌈βλ⌉) + 1) arcs per map, each sorted with a log factor of
O(k + 1). So the sort costs
`O(sum_{k<λ} (2^(k-βλ)+1)(k+1)) = O(λ·2^((1-β)λ) + λ²) = O(λ·2^((1-β)λ))`,
since λ ≤ 2^(4λ/5) for λ ≥ 1. With 2^(p-λ) chains at grade λ (tex 319,
tex 355), the total is `O(2^p · sum_{λ≥1} λ·2^(-βλ)) = O(n)`; the series is
about 52.

*Down-phase.* A round with parameter λ on the grade-l curve starts from a
2^⌈βλ⌉-granular map with O(2^(l-⌈βλ⌉) + 1) regions (Lemma 2.3). Each refined
region splits into a constant number of pieces of at most 2^⌈βλ⌉ edges
(tex 367). Each portion's merge grade μ is ⌈log₂ edges⌉ ≤ ⌈βλ⌉
(`up_phase.cpp:397-399`). Both resets of a piece cost O(μ·2^((1-β)μ)). One
round costs `O(2^l·λ·2^(-β²λ) + λ·2^((1-β)βλ)) ⊆ O(2^l·λ·2^(-λ/25))`, using
l ≥ λ. Parameters follow λ₀ = l, λ_{i+1} = ⌈βλᵢ⌉ < λᵢ (tex 379;
`down_phase.cpp:461, 466-468`). They are distinct, so all rounds total at most
`O(2^l · sum_{λ≥1} λ·2^(-λ/25)) = O(2^l)`, which is O(n); the series is about
1301.

*Granular chain levels.* To give every arc-cutter piece the h-granular map
tex 170(3) requires, the up-phase also stores each grade-μ chain's map reset to
2^k for k = ⌈βμ⌉+1 .. min(μ+1, K), where K = ⌈β⌈βp⌉⌉ is the largest level any
cutter requests (h(γ) = 2^⌈β⌈βλ⌉⌉ with λ ≤ p, tex 346). Each level is contracted
from the previous one and normalized with the same comparison sort when a chord
is removed (`up_phase.cpp:556-579`). By Lemma 2.3 the level at 2^k has
O(2^(μ-k) + 1) chords, so a chain costs at most O((μ+1)·2^(μ-⌈βμ⌉) + μ). With
(n-1)/2^μ chains in grade μ (tex 355), the total is at most
`O(n · sum_{μ≥0} ((μ+1)·2^(-⌈βμ⌉) + μ·2^(-μ))) = O(n)`, about 48n, and the
stored chords total at most about 8n. For p < 26, K = 1 and the only stored
levels are the chordless resets of grade-0 chains. This step is not a departure
from any paper instruction; it is listed here because it uses the same
O(M log M) normalization.

*Dominance.* Each portion's reset, O(λ·2^(4λ/5)), stays within Lemma 4.1's
O(λ² log λ·2^(74λ/75)) (tex 336), since 1 - β/3 + 4β²/3 = 74/75 > 4/5. It is
also below the first merge level's own budget at tex 348, whose
(m/2^(βλ))·log m factor covers sorting that merge's inputs. The paper's
per-grade sum (tex 355) and per-round sums (tex 368, tex 375) therefore apply
unchanged. Overall O(n) holds in both phases in the paper's arithmetic-operation
model. The local tex 339/351 bound is not met.

## 3. FM84 Algorithm 3: the post-removal step must never select a height extremum

**Paper:** after emitting a triangle, FM84 tex 432-435 saves
`save = prev(current)`, removes `current`, and continues at `next(first)` if
the removed vertex equals `first`, otherwise at `save`. The original
publication prints the same lines on p. 160 (PDF page 9), checked against the
scan. `first` is the argument Algorithm 2 passes to
`triangulate_monotone(first, last)` (tex 354-355, 367, 374, 379; p. 159). It is
a list head or diagonal endpoint, not an extremum. Algorithm 3 itself begins at
`current = next(start)` (tex 423), where `start` is the topmost vertex if the
monotone chain is on the right and the bottommost if it is on the left
(tex 420-421).

Correctness needs `current` to be a chain vertex. The ear-emptiness argument
(tex 448-452) places any contained vertex's height between those of
`prev(current)` and `next(current)`. The induction (tex 453-457) rests on
"we do not remove the topmost or bottommost vertex". Inputs are clockwise
(tex 182), with no collinear adjacent or horizontal edges (tex 183-185).
Angles ≤ Π count as convex (tex 447), tested by a cross product (tex 491-494).

**Established contradiction:** each printed branch can make `current` a height
extremum, whose ear need not be empty. After the bad triangle, the remaining
three-vertex cycle winds counterclockwise. Every cross-product test on it then
reports a reflex angle, so the `while` loop (tex 424) never terminates. The
printed procedure therefore fails on valid inputs. This is not a transcription
error or an equal-height ambiguity.

`tests/triangulation-tests.cpp` runs a step-capped simulator of the printed
rule. For each case below it asserts the emitted triangles, the three negative
side determinants placing vertex 3 strictly inside the bad triangle, the
overlap shown by doubled areas, and that all three orientations of the final
cycle are positive:

1. *Backtracking onto `start`* (`check_endpoint_backtracking`). Take
   `0: (0,8), 1: (6,6), 2: (4,4), 3: (1,2), 4: (0,0)`.
   - The doubled signed area is -44, so the polygon is clockwise and simple.
     All heights are distinct, there are no horizontal edges, and the vertex
     turns are -48, -16, -2, +4, -8.
   - The extrema 0 and 4 share the closing edge, and 0→1→2→3→4 strictly
     decreases in y, so the polygon is unimonotone (tex 334-337).
     `start = 0`, and the implementation's Algorithm 2 heads the single
     piece at 0, so `first = 0`.
   - Vertex 1 is convex and gives triangle (0,1,2). Since 1 ≠ `first`,
     `current = save = 0`. The angle at 0 is convex, and triangle (4,0,2)
     strictly contains vertex 3: the side determinants are -8, -20 and -4.
   - Doubled triangle area reaches 16 + 32 = 48, more than the polygon's 44.
     The cycle 2→3→4 has orientation +4.
   - Vertices 1, 2 and 4 are collinear, but no test or triangle uses that
     triple.
2. *Jumping forward onto the other extremum* (`check_forward_jump_to_extremum`).
   Take `0: (3,3), 1: (2,0), 2: (-2,8), 3: (0,5), 4: (1,4)`.
   - The doubled signed area is -14, and no three points are collinear. The
     chain 2→3→4→0→1 strictly decreases, so `start = 2` and the bottom
     extremum is 1. Algorithm 2 yields `first = 0`.
   - Vertices 3 and 4 are reflex, and vertex 0 gives triangle (4,0,1). The
     removed vertex equals `first`, so `current = next(first) = 1`, the bottom
     extremum.
   - Triangle (4,1,2) strictly contains vertex 3, with determinants -3, -4
     and -1. Doubled triangle area is 7 + 8 = 15, more than 14. The cycle
     2→3→4 has orientation +1.
   - No backtrack onto `start` occurs here, so guarding only that case is not
     enough.
3. *No choice of `first` helps* (`check_every_list_head`). Take the clockwise
   hexagon `0: (-2,1), 1: (-9,5), 2: (-10,6), 3: (-1,9), 4: (0,10), 5: (2,0)`.
   - The doubled signed area is -117, and no three points are collinear. The
     chain 5→0→1→2→3→4 strictly increases, so `start = 5`.
   - Under each of the six input rotations, Algorithm 2 makes the list head
     `first`. The printed rule then emits (4,5,2) when the head is vertex 0,
     and (4,5,1) otherwise.
   - Both triangles strictly contain vertex 3, with determinants -12, -90, -6
     and -12, -84, -4. Doubled triangle area reaches 123, more than 117. The
     remaining cycle 2→3→4 has orientation +6.

Each test also pins the corrected triangle sequence. For case 1 that is
(0,1,2), (0,2,3), (0,3,4). The independent geometry checks verify exact area,
triangle interiors, and edge incidence.

**Implemented correction:** `triangulate_unimonotone` never consults `first`.
It derives `start` from the piece's extrema
(`src/algorithm/triangulation/triangulation.cpp:79`): the bottom extremum
when `next(top)` is the bottom, i.e. the chain is on the left, and the top
extremum otherwise. Counterclockwise pieces are reoriented first
(`unimonotone.cpp:84-85`). It begins at `next(start)` (`triangulation.cpp:90`).
After each removal it continues at the saved predecessor unless that is
`start`, in which case it continues at the new `next(start)`
(`triangulation.cpp:104-109`). This replaces the printed test `current = first`
with `save = start`, and `next(first)` with `next(start)`.

The chain vertices strictly between `start` and `current` stay reflex. While
at least four vertices remain, tex 443-448 guarantees a convex chain vertex.
So `current` never reaches either extremum, every removed vertex is a chain
vertex, and tex 448-457 apply unchanged. Assertions keep both extrema until
m - 2 triangles leave a two-vertex list (`triangulation.cpp:92-93, 115-117`).
There is no alternative triangulation algorithm or failed-query recovery.

**Time:** a piece of m vertices has m - 2 deletions. Let r be the number of
remaining chain vertices strictly between `start` and `current`. It starts
at 0, rises by one on each forward step, falls by one on each backward step,
is reset to 0 by a deletion whose predecessor is `start`, and is 0 at exit.
So forward steps equal backward steps. The final deletion never steps
backward, so both are at most m - 3 (backward steps asserted at
`tests/support/triangulation_checks.h:108`). Convexity tests are then
(m - 2) + forward ≤ 2m - 5.
List setup and validation are O(m), and every triangle adds three adjacency
entries. Algorithm 2 inserts d ≤ n - 3 non-crossing diagonals, and each split
adds two boundary occurrences. Total piece length is therefore
n + 2d ≤ 3n - 6 (asserted at `unimonotone.cpp:162-166` and
`triangulation.cpp:119-122`). The paper states only O(n) for this step
(tex 467-468). Algorithm 3 and the complete conversion remain O(n).
