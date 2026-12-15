# PC-90003: independent audit of the unrestricted regular-heptagon bound

15 December 2026. Object: Lee Marshall, Zenodo 10.5281/zenodo.24451168, v1.0.1.
All release paths below are relative to the sole directory under `release/`.
Source line numbers count physical lines, including blank lines. Sections 1–7
cover the mathematical reduction and deposited implementation. Section 8 proves
the bounds used by the independent executable; §9 records its completed sweep.

**Finding: affirmative.** All 99 independent trees closed. I certified the 1,530 charts used by
the search, including their interfaces, with bounds on larger sets than needed.
There are important qualifications to reading the release literally: the old region
descriptions are not the executed regions; the exported summaries are not standalone
certificates; and a maximum selected by comparing overlapping balls need not be an
upper bound. The arguments below do not need any of those shortcuts.

## 1. Reproducibility and scope

**Prior Physics Commons audits.** D. Titov (issue #96) and D. Hernandez
(accepted solution #537, December 11, 2026) checked the global reduction,
discard rules and coverage, with 300 independent interval evaluations and
5,940 sampled sweep boxes. This audit extends the sampling to an exhaustive
clean-room C++17 sweep of all 99 roots using outward-rounded intervals (§§8–9).
It also certifies all 1,530 enabled charts with Arb (§3). The SHA-256 checks
cover the package, the release archive and all 209 archive members.

From the directory containing this report, without `-O`:

```sh
uv run --with python-flint==0.9.0 --with numpy==2.5.4 python -B verify_stage2.py
uv run --with numpy==2.5.4 python -B select_stage2.py
```

The first command is the verifier. It uses the independent `exact.py` for rational
and cyclotomic identities and the **read-only** reference-log routines of `replay.py`.
It does not import the deposited interval, geometry, transfer or chart programs. It
uses 160-bit Arb (local python-flint 0.9.0), binary64 inputs as exact dyadics and
exact rational checks. The second command is optional and *does* use release code,
only to identify sample paths. Neither starts a root sweep. The geometric and
rounding arguments here are mathematical proofs, not claims that Python formally
proves general theorems. The computational trust base includes the interpreter,
correct parsing of binary64 data, ordinary IEEE arithmetic, and Arb's enclosing
arithmetic including its nonsingular matrix inversion. No optimization result,
historical chart minimum or sampled table deficit is an axiom. The checks passed
locally with NumPy 2.5.4 and 2.5.5; the stated counts below are unchanged.

| Input | SHA-256 |
|---|---|
| ZIP | `53c19877f8daae7e3cf4a867b8b0af23e81732055a9e5b5c4e61578e9decd45c` |
| local `members.sha256` (209 members) | `c56a67e3e4e9ca8a64b17a7bd5047848a9e7a4613d0488bee696e44c7acf71ea` |
| `src/bnb2.py` | `9f4fb62823165b03a002d874285c43d3313c305f41bc8b739c3c07ae73bba9b4` |
| `src/rig.py` | `1ad0261beb059ca81f69fddca96199bfd8148dd808836fff676c6a825baecc9f` |
| `src/chart_excl.py` | `304d874316cdb78304cf9c078e34ca7f6c8f49a163df1f947273ae32084b284d` |
| `runs/charts_w030c.json` | `3237cf5447489b47a73584b16fde632ca76b510c3290214ae206351c7256f8f1` |

The verifier pins the full manifest, including all coefficients, grids, logs and
auxiliaries. Reference totals, **not new replay results**:

| Mode | Roots | Nodes | Splits | Terminal boxes | Chart |
|---|---:|---:|---:|---:|---:|
| main | 54 | 94,051,366 | 47,025,656 | 47,025,710 | 808,340 |
| long | 45 | 35,742,831 | 17,871,393 | 17,871,438 | 0 |

Reference selection: use fresh replacements for main 2, 5, 39f, 39g and long 7,
26, 44; main 5 is under `replay_a1`, the others under `rp1`. For main 38 sum the
two prefixes and six terminal shards. The 19,980 binary six-by-two boxes at the
second cut equal the multiset union of the six shard inputs, including multiplicity.
Do not add the alternative `shard38_*` partition. The README aggregate omits work
before restarts. A root tree obeys nodes = 2 splits + 1. Counts alone do not
prove a partition or numerical correctness. The independent trees use these
regions, not these counters or any saved frontier, as inputs.

## 2. Reduction to two closed local problems

### Normalization and symmetry (draft 24–268)

Take circumradius one, p = π/7, u = cos p, A = 7 sin(2p)/2,
δ = 2(−111+492u−356u²)/97, a = A/(2δ), H = 2√2 u. The relevant binary values satisfy
`0 < 1.5326754446782214 - a < 2e-16` and `2.548 < H < 2.5483247845270696`.
Here and below a decimal used by the program denotes its parsed binary value.
The cubic 8u³−4u²−4u+1 vanishes by the seventh-root identity and is increasing on
[.9,1]; Arb also locates cos p there. `exact.py` bisects this root and bounds
the square roots with integers. The upper target is denoted τ. It is **not** the
chart target.

A reflected regular heptagon is a rotation: reflection sends its vertex angles
to a common offset minus 2kp, and reindexing k by −k gives the same vertex set.
Thus individual copies need only one angle modulo 2p, even in an unrestricted
packing. For an oriented edge of angle φ use α = t_i−φ, β = t_j−φ. Reversal R
swaps the angles and adds p to both since −π ≡ p. Reflection followed by restoring
counterclockwise order acts by m = RS where S negates both. R and S commute
modulo 2p and square to identity. Therefore f = (1−R)(1−S)g in pullback notation
is odd under either and even under m. Area plus the three counterclockwise f's,
denoted b, is unchanged by cyclic permutation, rotation, translation and restored
reflection. Lengths and opposite angles give the same invariances for D and charges.
On [2u,4] the Chebyshev argument is in [−1,1]; the checked corrected coefficient
norm gives |f| ≤ 4∑|c| < .2436.

Choose *any* longest edge, put it at (0,0),(d,0), third point (x,y) above it.
If necessary reflect across its perpendicular bisector and swap endpoints. The
two endpoint angles are acute (even with ties), hence 0 ≤ x ≤ d/2 ≤ 2. With
other lengths l,r, one has y = lr/(2R) ≥ u² > .8 when R ≤ 2. Also y² ≤
d²−(d−x)² ≤ 3d²/4, so y ≤ 2√3 < 3.5. For nonobtuse triangles y² ≥ x(d−x) ≥ x²;
adding y² ≥ 4u²−x² gives y ≥ √2u > 1.2. The draft's `3.4641` is a rounded
display, not a valid upward rounding of 2√3. No strict ordering of lengths or
choice of chirality is built into the covering argument.

For the optional Lemma 1.2 take a separating normal n from i to j. The sum of
supports is at most the length. Each support is cos of distance to the nearest
vertex direction, that distance in [0,p]. The chord inequality for concave cos
forces each distance within κ ε of p if the length is < 2u+ε, κ = p/(1−u).
Then t_j−t_i ≡ p within 2κ ε. Summing the three cyclic differences is impossible
when 6κ ε < p; 6κ < 27.2. This sliver argument is unnecessary for the actual logs.

`modal_sweep.py:28–44`, `local_replay.py:4–21` and the logged regions, not the
historical paragraph at draft 170–176 or the README command, control the audit.
Main d starts at 1.8019377358048 < 2u, long d at 2.548; both end at 4. All three
angles are covered from −1e−12 through 0.8975979010266552 > 2p, with consecutive
closed t0 intervals meeting as identical floats. Main 39 is ten subintervals.
This resolves the orientation sliver without identifying different labeled triples.

### Saturation, triangulation and degeneracies (draft 270–417)

Order extensions of the packing by inclusion. A chain union is a packing since
each pair already occurs together. A maximal extension exists by Zorn and cannot
decrease covered area in any window. Inscribed open u-discs give separation 2u,
hence local finiteness and countability. Every open radius-2 disc meets the
extended center set: otherwise add a tile at its center; even unit discs tangent
there have disjoint interiors. This proves the required strict covering property.

Use either closed radius-L disks or centered squares of half-side L, at arbitrary
center. Both gauges are bounded by Euclidean distance. In the window enlarged by
20, the finite center set is not collinear (one can place a radius-2 open disc
away from any proposed line). Lift centers q to (q,|q|²). Lower supporting planes
of finite slope project to empty-circle polygons by completing the square; each
point is exposed by its tangent plane. The lower envelope over the convex hull
covers it with disjoint face interiors. Triangulate each cyclic polygon with its
own vertices. This also works for a single coplanar lifted face; collinear hull
points remain vertices. No three distinct points of one circle are collinear.
This supplies the finite empty-open-disc property without an infinite triangulation
or a general-position theorem.

If a triangle meets W(L+4) at x and its circumradius R ≥ 2, project x onto the
closed concentric disc of radius R−2. The projection is within 2 of x, and the
open 2-disc there lies in the open circumdisc and W(L+8), a contradiction. Thus
R < 2, edges and diameter < 4, and the whole circumdisc lies in W(L+8). For a
putative hull point q of this triangle use the open 2-disc centered at q+2.5n
on the exterior side of a supporting line. The correct window estimate includes
the trip from x to q: L+4+4+4.5 < L+20. The draft's shorter intermediate
containment is not needed. This proves interiority and two-sided incidence.

For a common chord, angles on opposite sides sum to at most π by the empty
disc property (equality on the same circle). Equivalently place the chord at
(±h,0); cotangent at (X,Y) is (X²+Y²−h²)/(2h|Y|). Substitution of the circle
equation gives nonnegative sum of cotangents, equivalent to the angle bound.
This covers nonconvex adjacent unions and arbitrary diagonals of cocircular faces.

### Transfers and averaging (draft 419–568)

Use the exact real bilinear D on the deposited node grid and zero below its first
radius. Shared edges interpolate the same two nodes. The first two rows and last
column vanish; 0 ≤ D < .23347. For an obtuse apex γ the opposite side satisfies
d² > l²+r² ≥ 8u², and is uniquely longest. Add D(d,cos γ) to this triangle and
subtract it from the neighbor. Use these signs, not the ambiguous language of
donation. A triangle with opposite angle α can be charged only if α < π/2 and
the other cosine lies in [−cos α,0). There is at most one such neighbor per edge;
the triangle's own obtuse long edge cannot be charged. Thus the sum C of the
corresponding closed-interval maxima bounds incoming deductions. Adjacent triangles
to any triangle meeting W(L) meet W(L+4); the restriction to this larger family
loses no relevant deduction. No recursion or termination assumption is required.

If d < H, the triangle is nonobtuse, neither adds nor loses D, and main gives
b ≥ a. If d ≥ H use long mode, **including nonobtuse triangles**, which gives
b + D_out − C ≥ τ. Right angles, d = H and the gap from H to the first grid
radius are included. The adjusted area is at least a in either case. Each interior
edge cancels the two f terms and any signed D transfer exactly. A boundary edge
costs at most .2436+.2335, regardless of the length of any chain.

For window scale s set L = s+5 and take all triangles contained in W(L). A tile
meeting W(s) has center in W(L−4). The full fan at each such center is included
by the diameter bound; summing angles yields at least 2N(L−4) triangles. No
Euler assumption about connectivity or holes is necessary. A boundary neighbor
meets W(L) but has a point outside it, so both edge ends are in the width-4
inner strip. Their disjoint u-discs fit between scales L−4−u and L+u. Writing
|W(t)| = k t², k = π or 4, their count is at most
`k (4+2u)(2L−4)/(πu²)`. Degrees relevant to the sum are ≤ (4+u)²/u²−1 < 29.
Consequently `2a N(L−4) ≤ k L² + O(L)` with absolute constants. Covered area
is at most A N(L−4); dividing by k s² gives δ + O(1/s) uniformly in the center.
This proves the limsup assertion even with moving disk centers, conditional only
on the local sweeps. No periodicity assumption enters.

## 3. Independent chart certificate

### Exact base point and first variation

Use the draft's order (fixed, translated, inverted) and its five contact tuples.
Let e_j = exp(ijp), P = (1+u,0), Q the solution of
`e_3·Q = 2u`, `e_5·(Q−P) = 2u`. The determinant is sin(2p) > 0. These are the
support lines of the two half-length points Q/2 and (Q−P)/2. This avoids symbolic
division by any fitted quantity. `exact.py` works in Q[X]/Φ14, with conjugation
X ↦ X⁻¹, multiplying centers by i sin(2p) to clear the denominator. It verifies
all five equalities, `δ det(P,Q) = A`, and the kernel direction
`v = (0,1,0,−sin(3p),cos(3p),0)`. The appended Jacobian has absolute determinant
> .1, so the kernel is precisely this line. Each contact vertex minimizes projection
on the indicated normal (integer angle residues checked). Together with equality
this proves nonoverlap, not merely incidence with a supporting line.

For completeness the lattice generated by P and (0,2Q_y), with upright copies
there and inverted copies at its translate by Q, has no missed pair: vertical
separations exceeding 2 are harmless, a same-row nearest pair is the translation
contact, and between adjacent rows only Q and Q−P and their horizontal-axis
reflections can be within 2. The verifier checks the strict coordinate bounds
used here. Both orientations are invariant under that reflection as sets. Its
two tiles per fundamental rectangle give A/det(P,Q) = δ. Attainment is not
needed for the upper bound. At the base the translation edge is S-fixed, the
two others R-fixed, so b(0) = a exactly.

`src/dl_exact.py:27–144` reduces polynomial numerators; the unfinished last
symbolic solve is unnecessary. `dl_exact_cert.py:47–191` isolates u and the
positive sine, checks quotient identities, denominator bases, the two-by-two
system, rank minor and tangential interiors. Its local run passed. The independent
field construction above does not infer equality from a small numerical residual.

`local_lemma_arb.py:33–103` supplies the reference state, contact functions and
rotated edge-angle series. `local_radius_arb.py:16–85` supplies the kernel with
second component one; the older artificial local objective is not the one used.
`f_arb.py:10–71`, `local_tube_arb.py:20–33` use the fitted objective with one
coefficient correction. Independently write the transfer as sine harmonics:
terms with zero or two sine factors vanish in g−gS. Twice a sine-cosine product
is the sum of the sine of the sum and the sine of the difference (sine frequency
first). Subtract the swapped frequencies with factor (−1)^(sum of harmonic
indices) for reversal. The radial polynomials are 1,x,2x²−1,4x³−3x with
x = (r−2−u)/(2−u). This is `harmonics` in the verifier, not series AD.

Compute the derivative along v with the original array, and divide its negative
by the derivative contribution of flat index 9 alone, subtracting the common
area derivative in the latter. The denominator excludes zero. The exact quotient
is about −1.16848537380663276276e−12, strictly between the two binary `HEPT_MU`
endpoints. Defining μ by that quotient gives exact stationarity, not approximate
stationarity. Only this one real function must be used by all triangles.

### Differential bounds, not a replay of exported summaries

For a contact let D be the center difference, n the owner normal, θ the other
vertex angle minus the normal angle. Then g = n·D + cos θ − u. For fixed velocity
with relative translation V, owner spin h and relative spin k,

`g'' = 2h n_perp·V − h² n·D − k² cos θ`.

For each oriented edge let r = |D|, φ = arg D. Then r' = D·V/r,
φ' = det(D,V)/r², r'' = r(φ')² and φ'' = −2r'φ'/r. A term P(r) sin ψ,
ψ = l(t_i−φ)+m(t_j−φ), has second derivative

`(P'' r'² + P' r'' − P ψ'²) sin ψ + (2P' r' ψ' + P ψ'') cos ψ`.

The verifier uses these identities, the corresponding first derivatives and
the determinant area derivatives. In the chart frame all edges stay away from
zero and the atan2 cut (base points right, other two have nonzero y). Let
Φ = (g,v·z), J = DΦ(c), M = J⁻¹, L = DΦ(z)M. Compute
`w = L^(−T) M^T ∇b`, `ξ = M L⁻¹ e6`. Curvature is
`D²b[ξ,ξ] − Σ w_i D²g_i[ξ,ξ]` for i = 1,…,5, by differentiating Φ twice.
This preconditioned solve avoids transporting an interval second velocity.
As a diagnostic, `check_derivatives` evaluates the uncollapsed four-term formula
by Arb series at a nonsymmetric configuration along two directions, and checks
the value, slope and quadratic coefficient against these analytic formulas to
absolute error < 1e−35. The proof of the identities is algebraic, not sampled.

`local_tube_arb.py:36–157` uses Newton only to propose centers, then series in
chart coordinates, with factor two on second coefficients. Its n=2 subcells
have nominal centers ±ρ/2 and inflated half-width. Float conversion of bounds,
the nominal s values, tiny-box estimates and `excess_lower` are not used in the
independent proof. `tube_glue_arb.py:19–69` and `tube_recheck_arb.py:25–97` ran
locally without reported failures, but rechecking rounded records is not a new
derivative computation. In particular `max(abs(x) for x in Jdz)` can select an
overlapping ball with the wrong upper endpoint. Float keys and a two-ULP rule
are not general remedies, particularly for near-zero entries. Here every norm
uses the maximum of **exact outward endpoints**, and each strict inequality is
tested on balls. The independent computations replace those inferences.

Only `ok`, `zc`, `rho`, `eta`, `Jlo`, `Jhi` and the sign used to group walks
are read for chart certification. One of 1,531 records is disabled (last negative
chart); no sweep test accepts it. All 1,530 enabled records passed these uniform
tests, where norms are induced infinity norms and R = 1.10ρ:

| Quantity | Certified bound |
|---|---:|
| ρ; η | binary 6e−5; .000058 < η < ρ |
| ‖g(c)‖∞; ‖J‖; ‖M‖ | < 1e−16; < 5; < 15 |
| ‖z‖∞ on ‖J(z−c)‖∞ ≤ R | < .03 |
| All 30 other half-plane values there | < −.14 |
| ‖L−I‖ there | < .07 |
| Contact components of w there | > .00001 |
| Contact-curve curvature expression there | > .001 |

`certify` covers the whole enlarged cube, bisecting in ζ = J(z−c) when a
derivative test is inconclusive, never rejecting a subcell for uncertainty.
Both children include the midpoint. The unconditional upper bounds on the whole
cube apply on every descendant. A second contraction proof uses the Hessian of
each g in ζ: for translation matrix B, owner spin row h and relative spin row k,
it is the symmetrization (sum, not average) of `h^T n_perp^T B` minus
`(n·D) h^T h + cos θ k^T k`. The maximum over contacts of the sum of absolute
entries times ρ(1+5e−10) bounds ‖L−I‖ on the original enlarged cube by integration
from ζ = 0. With this q the reach margin `(1−q)ρ − width − ‖g(c)‖∞` exceeds
1e−8 in every chart. Thus even the original scale has slack independent of the
rounding of the generator's nominal overlapping balls.

### Export, gluing and the widened Step 5 (draft 570–742)

`chart_excl.py:24–59` cyclically orders canonical points as (1,2,0), translates
by −P1 and rotates by −t1−4p. Thus the new two orientation perturbations are
t2−t1 and t0−t1−p modulo 2p. The independently constructed P,Q lie in the
actual float-widened reference intervals. `inside:60–83` uses means and einsum
only to skip candidates. Acceptance requires all five interval upper gaps ≤ η
and all six interval row products within their respective symmetric limits.

Take J' to be the **lower endpoint matrix**, not a rounded midpoint. It belongs
to the tested interval matrix. Direct inversion gives
`‖(J−J') J'⁻¹‖ < 1e−13`. Hence every accepted point lies within ρ(1+1e−13)
in true coordinates, and `|v·(z−c)| ≤ width := η + ρ 1e−12`. The nominal
s-window alone would not follow from the test. Use these wider closed windows
**everywhere**, including in constructing the curve and in Step 5. Since R =
1.10ρ, the checked `width + ‖g(c)‖∞ < (1−q)R` holds also with the direct q.

On the closed R-cube, ζ ↦ ζ−Φ(c+Mζ)+target is q-Lipschitz by integration and
maps the cube into itself for all these targets. Strict reach gives interior
solutions, injection follows from the same difference estimate, and the inverse
is smooth locally. For s in the widened window take target (0,s). To join
successive charts c,n use s* = v·n, not the float nominal parameter. Every one
of 1,529 links passes

`‖J_c(n−c)‖∞ + 2 ‖J_c M_n‖ ‖g(n)‖∞ < .95 ρ_c`,

`|v·(n−c)| < .92 width_c`, with window overlap > 1e−5.

Indeed the n-solution there moves by ≤ ‖g(n)‖/(1−q_n) in n-coordinates.
It lies in the c-cube and equals its solution by uniqueness. The two curves
solve z' = DΦ(z)⁻¹ e6 on the open nonsingular set; local uniqueness extends
identity over the intersection. Joining both walks to the zero center gives
one smooth curve Γ on an interval, even if nonconsecutive windows overlap.
The exact window endpoints cover at least [−.03017,.05011] (954 positive and
575 negative links). No extension beyond the last enabled chart is assumed.
Its b-value β has β'(0)=0 and β''>.001. Thus β(s) ≥ a+.0005 s².

For a nonoverlapping accepted point, a strictly negative g would put the other
vertex strictly inside all seven owner half-planes and imply interior overlap.
Thus 0 ≤ g ≤ η. The full path `(t g(z), v·z)` for 0 ≤ t ≤ 1 is within the
strict reach just proved. Its inverse starts at Γ(v·z), ends at z by injection,
and b increases at rate w·(g,0). Consequently

`b(z) ≥ a + .0005 (v·z)² + .00001 Σ g_i(z)`.

This also resolves a distinction between the literal E of the draft and the
slightly enlarged accepted set. If b < τ then |s| < 7e−7 and Σg < 2e−11.
Γ(s) belongs to the central chart, with central coordinate norm ≤ |s|/.93.
The off-curve path moves in z by ≤ 15 Σg/.93. Multiplication by the central
J costs < 5, so the endpoint lies strictly in the original central E as well.
Thus no low-value seam is hidden by export. All chart edges are short by the
base lengths < 2 and coordinate changes < .03 per component. Only main uses
charts; no long-mode debit is being ignored.

## 4. Arithmetic audit

### Machine model and elementary operations (`rig.py:10–69`)

The required model is finite binary64 input, round-to-nearest ties-to-even,
ordinary correctly rounded +, −, ×, ÷, sqrt, exact sign changes, comparisons,
indexing and min/max, and no unsafe reassociation. Put ε = 2⁻⁵³. For a computed
endpoint a the pad before the final rounding is `fl(|a|·4ε + 2⁻¹⁰⁰⁰)`.
For normal-scale products the power-of-two scaling is exact. At very small
scales the absolute term dominates even errors of size 2⁻¹⁰⁷⁴. The pad is at
least `(1−ε)4ε|a|` in the normal regime. Rounding a ± pad costs at most
ε(|a|+pad) plus half a subnormal unit. This leaves more than 2ε|a| of directed
motion in the normal regime, versus at most ε|a|/(1−ε) for the preceding
rounding. At the bottom of the range the absolute floor suffices independently.
In particular the bound does not require the inaccurate header description
that every operation uses `nextafter`.

Addition and subtraction use the appropriate ordered ends; multiplication takes
the hull of four endpoint products or both products for a scalar of either sign.
Squaring inserts zero on crossing. Reciprocal is decreasing on each component;
the whole-line fallback for a zero crossing is not used for an active denominator.
Sqrt intersects the argument with the nonnegative half-line. Magnitudes and hulls
are selections. `PI` is widened after doubling an adjacent-float enclosure of π/2.
The extra error of the binary constants 1/7 and 2/7 cannot simply be assumed away:
the verifier checks the **actual resulting endpoints** for p and 2p, also the
u neighbors, lowered squared separation threshold, and widened P,Q coordinates.

The ufunc expressions are separate eager calls with materialized intermediate
arrays; the proof does not permit a fast-math compiler to remove pads or fuse
through them. Fused multiply-add in a heuristic dot product is immaterial. No
BLAS reduction supplies a certified lower bound. Elementary misrounding beyond
this model or a broken numerical library is not ruled out by a matching node
count. No assertion about the remote process's floating environment is made here.

### Transcendentals (`rig.py:72–140`)

All certification trigonometric arguments are below 1000 in magnitude: raw
orientations are below 1, edge arguments below 4, the transfer multiplies shifted
differences by 7 and generates its second harmonic algebraically; vertex/normal
indices never exceed 6/13, and chart angles use a fixed rotation. The nearest
integer k to the computed x/(π/2) has |k| ≤ 638. Even a changed tie is harmless:
the exact residual belongs to the computed interval and its endpoints have
modulus < π/4 + 1e−10 < .8 (division, constant and interval subtraction errors
are each below 1e−11). Remainder modulo 4 of these small integers is exact.
The four sine/cosine sign permutations agree with addition of kπ/2.

The even Horner forms include terms through degrees 23 and 22 for sine and
cosine. The alternating remainders are at most |r|²⁵/25! and |r|²⁴/24!.
`arithmetic()` reconstructs every factorial by the same sequence of rounded
multiplications and compares the padded reciprocals with exact fractions, also
for the odd reciprocals of atan. Thus it does not assume that all factorials
are exactly representable. Sine is evaluated by cosine of a shifted interval
in `rsin`. Endpoint cosines plus extrema at integral and half-integral periods
suffice. For the extrema tests a quotient has magnitude < 161; the absolute
error from the stored π, the optional subtraction and division is < 2e−13
(bound each relative error by ε and include subtraction in absolute units).
The 1e−12 outward offset dominates this and its own rounding. False positives
only widen; width ≥ 6.2 returns the full range. Intersecting with [−1,1] is safe.

For t ≥ 0, reciprocal reduction at 1 followed by two applications of
`tan(θ/2) = tan θ /(1+sqrt(1+tan² θ))` yields v ≤ tan(π/16) < .199,
with computed magnitude < .2. Through degree 27 the alternating error is
≤ |v|²⁹/29. Reconstruction multiplies by four, then subtracts from π/2 in the
reciprocal case. The initial `where` substitutes 1 on lanes not being inverted.

**No sub-ULP accuracy assumption on NumPy power is necessary.** Even replacing
the three computed nonnegative remainder magnitudes by zero is safe. For each
exact reduced input the omitted sine or atan tail divided by |input|, or the
absolute cosine tail, is < ε/1000 by the rational checks. On the stated ranges
the truncated odd polynomials have magnitude ≥ |input|/2, the cosine polynomial
≥ 1/2, by their first two terms. The error is therefore < .002ε times the
polynomial magnitude (zero input is exact). Before the last `dn`/`up`, Horner
already encloses the polynomial. Subtracting or adding a nonnegative computed
remainder cannot move a rounded endpoint inward relative to the previous float.
If the endpoint is already beyond the exact function nothing is needed; otherwise
its magnitude is at least (1−.002ε) times that polynomial magnitude. The final
outward motion alone covers the tail. This handles power underflow and avoids
using a guessed `pow` ULP bound. Only finite nonnegative magnitudes on [0,.8]
are needed, not a specific libm. The separate `**2` in the separation threshold
is a fixed scalar square checked against the isolated algebraic root.

### Domains, clipping and differentiation (`bnb2.py:21–149`)

The interval AD types initialize coordinate seeds, zero Hessians and constants;
addition, negation and constant scaling preserve all entries. The product adds
both gradient cross terms, including twice the diagonal term. Unary propagation
is `f'' g_i g_j + f' H_ij`. The derivative pairs are (−sin,−cos), (cos,−sin),
(−r⁻²,2r⁻³), (1/(2√r),−1/(4r^(3/2))) and
(1/(1+r²),−2r/(1+r²)²). Only the upper triangle is stored. The coefficient
array is C-order 4×5×5: index 9 is (0,1,4). The corrected interval is used even
if the uncorrected coefficient would have been skipped. The Chebyshev recurrence
and angle doubling use the previous cosine (`C[-2]` after append), not the new one.
The three angles are 0, π/2+atan((d−x)/y), −π/2−atan(x/y). These give the correct
counterclockwise edges 01,12,20. The area term is dy/2.

The generic description of `ratan` is too strong for the main root. Clipping
negative d−x is **not** an interval implementation of atan on that entire box.
What is needed is every feasible point and the segment to the actual float
center. For a feasible point x ≤ d/2. If x has not split, its midpoint is 1 < d_lo.
Otherwise its width is ≤ 1 and its center is ≤ d_hi/2 + .5, whereas the d center
is at least d_hi/2 + 1.8019/2 up to < 1e−14 rounding. Thus d−x is positive at
both ends and along the segment. Also x ≥ 0 and y > 0 there. The clipped value
and the ordinary analytic derivative formulas enclose exactly the required
restrictions, including x=0. A box without a feasible point needs no estimate.

No hidden singular radius arises from using general interval multiplication
instead of square: in main, even the dependency loss in `(x−d)*(x−d)` costs at
most 4(2−1.8019) plus rounding, leaving > .64 after adding y² ≥ 1.44. In long
mode d−x ≥ .548, y ≥ .8. Other squares in the cosine denominator use `sq` and
every side has either a y separation ≥ .8 or a d separation ≥ 1.8. The transfer
denominator is 4−2u > 2. No root interval approaches overflow: side lengths < 6,
the atan input magnitude < 6, all inverse radii < 2, and tangent-half denominators
≥ 1 before negligible widening. For example one can bound value, gradient and
Hessian magnitudes together by using 4AB for the product of jets bounded by A,B
≥ 1. Directly from the coordinate formulas radius jets are < 10⁴, angle jets
< 10⁵, their scaled first sin/cos jets < 10¹³, doubled jets < 10²⁸ and the degree
three radial jets < 10¹⁹. Even combining two doubled jets, the radial jet and
1,200 terms stays below 10⁸⁵. Dual projections involve gradients of contact
functions with bounded unit trigonometric factors and a denominator ≥ 1e−30;
more sharply, each projection subtracts a nonnegative orthogonal component or
zero (the floor can only shorten it), so the residual norm does not grow except
by rounding. No long product of inverse floors occurs.

## 5. Pruning audit (`src/bnb2.py`)

**151–194: necessary geometry.** Strict upper/lower comparisons exclude only a
too-short side, a side longer than d, 2x>d, an apex with negative dot product
in main, or `l²r² > 16 y²` (R > 2). Equality survives. For overlap, the
difference polygon of two convex polygons has edge normals from the first and
the negatives of those from the second: an exposed face of a Minkowski sum is
the sum of exposed faces. Outside or on its boundary at least one supporting
edge inequality fails strictly or is equal. Thus for nonoverlap some owner
normal has min(other projection) − max(owner projection) ≥ 0. Both owners and
all seven edges are tested. Taking min of uppers and max of lowers gives a safe
sign test. The last unpadded floating subtraction cannot turn a nonnegative
difference negative. A tie or a rounded zero keeps the axis.

**196–229: natural, mean-value and Taylor bounds.** The center is the binary
mean, inside each interval by monotonicity. `half_w` takes both distances with
upward padding; it does not assume exact symmetry. If h denotes these bounds,
the first test takes the better of the interval lower value and the center
lower value minus Σh_i sup|∂_i b|. The second uses center gradient and subtracts
Σ_{i<j} h_i h_j sup|H_ij|, adding only ½ min(0,inf H_ii) h_i² for each diagonal.
This is Taylor's integral bound on the segment above. Outward products precede
the signed sums. Scaling by ½ is exact except at the subnormal floor, covered
by the subsequent pads (h < 2). No off-diagonal factor is missing.

**242–352: long-mode budget.** `ObtTable` is the inactive step-table path.
`HEPT_OBT4` selects `ObtTable4` with D5 files. The 30×21 float array and 29×20
cells, endpoints and strict mesh widths > .049 are checked directly. Each cell
restriction is affine in each variable separately, so its rectangle extrema
occur at corners. `_rect` visits every intersected closed cell, including
zero-width intersections, and clips the endpoints. Inactive vector lanes
do not contribute. `dhat_ub` maximizes over radii intersected with the grid and
cosines [max(−1,−ca_hi),0]. The discarded radii below the grid contribute only
zero. `d_lb` minimizes over the obtuse part; a radius straddling the bottom
includes a zero row, and no valid intersection returns zero. An admissible
radius never exceeds 4. The three `_cos_at` arguments really are the apex,
left endpoint and right endpoint respectively. If the apex is certainly negative
subtract the outgoing lower bound, if nonnegative add the possible long-edge
charge, otherwise maximize the two. Both branches include the charges on **both**
other sides. At zero cosine the long-edge charge and outgoing value vanish.

Here is an absolute error budget for the unpadded intermediate floats. Selected
endpoints and grid nodes are binary data. For a clipped barycentric parameter,
two subtractions and division give error < 5ε: the exact quotient is in [0,1],
the denominator exceeds .049, and absolute subnormal errors divided by .049
are negligible. Clipping is nonexpansive. On the unit square each partial of
the interpolant has modulus < .234 (differences of convex averages), so this
costs < 3ε. For fixed computed parameters the four nonnegative products and
three additions have relative error bounded by `(1+ε)^7−1` along each path,
plus < 32 subnormal units absolute. Even 32ε absolute suffices in total.
The ±1e−12 pads exceed 128ε. Summing two short charges and adding or subtracting
one further term costs < 4ε absolute since every magnitude is below 1.
If at least one padded upper survives or a strictly positive padded lower is
subtracted, the unused pad dominates these errors. If the lower was clipped to
zero it is safe by nonnegativity; with no other active terms the zero sum is
exact. `up(target + up(extra))` handles the final addition. This argument does
not rely on relative accuracy after cancellation. Historical table fitting
and interpolation across missing historical input files are irrelevant.

**354–413 and 469–534: two dual tests.** In `lb_dual`, exactly one surviving
owner normal forces separation there on every feasible point. Therefore *every*
other vertex has nonnegative signed distance relative to the owner's support u.
The center minimizer can be wrong without affecting validity. `h_A` builds both
owner cases and selects consistent values, gradients and Hessians. In `lb_dual2`
the float filter chooses an edge and vertex only; `_slab_ok` tests the six
other edges modulo seven with strict interval upper signs. A negative remaining
gap would put a vertex in the owner's interior, hence some interior of the other
tile there too. This proves h ≥ 0 without a unique axis. The `of` argument to
the slab test is scalar on this path. Inactive lanes receive multiplier zero.
Any finite nonnegative multipliers held fixed over the box give
`b ≥ b − Σ λ h` on feasible points. Neither optimality of the projection nor
validity of the constraints on the Taylor segment is required. The subtracted
smooth functions themselves are defined there. The maximum of the two lower
bounds is safe. Heuristic `np.sin`, `np.cos`, modal choices and the 0.03 filter
never alone certify a discard.

**415–472, 536–571: tree accounting.** The stack is popped by disjoint slices.
The same masks select targets, gaps, center jets and full Hessians after each
test. Charts apply only to main. A node not discarded and not stuck is replaced
by two closed children sharing exactly the same computed interior midpoint;
the largest width is ≥ 1e−7 when split. Shared boundaries duplicate points but
never remove them. A stopped job or a nonempty stuck count is not a proof.
An external checkpoint can replace the entire stack, which is why the fresh
root replay must not consume checkpoint inputs. The driver paths and reference
selection are distinguished in §1.

## 6. Independent leaf probes

There is no deposited per-leaf trace. `select_stage2.py` follows predetermined
point paths, batches their ancestors and reports the first closing predicate
in program order; descendants after the first close are not evidence. It does
not claim a global minimum slack or identical vector lane ordering to a cloud run.
`verify_stage2.py` separately reconstructs the closed boxes by path bits, using
the same binary split convention. It uses the analytic harmonic derivatives,
interval separation using exact owner support, and if needed subdivides again.
For the slab sample it establishes all auxiliary half-planes, chooses nonnegative
dyadic multipliers, and bounds the resulting function by first derivatives alone.
For the long sample it bounds the outgoing rectangle directly with Arb corners
and verifies that neither short side reaches the grid. Results locally:

| Root | Depth | Selected test | Independent result |
|---|---:|---|---|
| main 39h | 95 | chart at the double lattice | inside exact central window and cube |
| main 39h | 94 | forced-axis dual, float margin about 3.12e−7 | 4 subboxes |
| main 39h | 89 | slab dual, float margin about 6.65e−7 | direct constrained mean-value bound |
| main 39h | 86 | infeasible | separation impossible |
| main 39h | 69 | first | 1 box |
| main 39h | 63 | forced-axis dual | 86 subboxes |
| main 39h | 34 | second | 4 subboxes |
| long 17 | 24 | dual, adjusted target about 1.46041 | 2 subboxes |

The subbox counts include verified overlap removals. These are deliberately
different proofs of the selected conclusions, not comparisons of printed lower
bounds. They do not constitute a second 129,794,197-node enumeration.

## 7. Auxiliary source inventory and limits

The verifier parses all 52 deposited Python sources and checks the active local
import boundary. The proof-use audit separates a generator's hypotheses from the
properties of its output. File stems below refer to `src/*.py`.

| Group | Files | Role and disposition |
|---|---|---|
| Sweep | `rig`, `bnb2`, `chart_excl` | Active numerical decisions, §§3–5. |
| Exact geometry | `dl_exact`, `dl_exact_cert` | Independent replacement and local certificate check, §3. |
| Chart construction | `local_lemma_arb`, `local_radius_arb`, `f_arb`, `local_tube_arb` | State, kernel, transfer, Newton proposals, series bounds and export. Replaced by full-cube proof. |
| Export checks | `tube_glue_arb`, `tube_recheck_arb` | Re-executed, not trusted for extrema or input bounds. |
| Drivers | `modal_sweep`, `local_replay`, `modal_obt` | First two specify the final regions; last is an older long-mode driver. No cloud orchestration is needed to prove a single bound. |
| Geometry exploration | `hept`, `vec`, `explore_dl`, `dl_edges`, `local_dl`, `local_dl2`, `auglag_float` | Float geometry, contacts, finite differences and local fits, not the exact basis of the chart proof. |
| Candidate search | `min_tri`, `min_dimer`, `min_star`, `balanced_dimer`, `localmin_open` | Optimization and diagnostics, not exhaustive covers. |
| Transfer search | `lp_transfer`, `lp_transfer2`, `lp_transfer3`, `lp_transfer4`, `lp_transfer_sym`, `validate_f`, `validate_f3` | Sampled constraints and validation do not establish the theorem. The 100 final dyadics define a witness checked independently of its fit. |
| Pilot intervals | `iv_pilot`, `bnb_main` | Earlier non-production interval routines, not imported by the active solver. |
| Deficit exploration | `obtuse_study`, `obtuse_const`, `obtuse_pair`, `obtuse_pair_f`, `obtuse_chain_f`, `obtuse_star_f`, `obt_margin_probe` | Searches for charges/obstructions, not used as universal inequalities. |
| Tables | `obtuse_table`, `obtuse_table2`, `obtuse_check_D3`, `cell_deficit`, `build_D4`, `build_D5` | Sampling, filtering and padding propose nodes. `build_D5` still labels some text D4 and needs absent earlier tables. No regeneration from those estimates is required or claimed. |
| Diagnostics | `open_analyse_D4`, `open_analyse_D4b`, `stuck_analyse`, `stuck_analyse2` | Analysis of saved boxes, not pruning or completion tests. |

The run shell scripts `runs/k38_shards.sh` and `runs/replay_a1.sh` are historical
launchers, not a proof of coverage. No reliance is placed on the older pilot
arithmetic, empirical minimizers, the correctness of every unused experimental
claim, or the author's audit prose. In particular a missing exploratory input
does not make a final witness undefined. The release README, NOTES and two audit
reports are historical context; the actual arrays and active predicates define
the certificate. This is not a certification of those experimental programs for
other purposes.

## 8. Independent C++ proof

This is a new search using the mathematical witness of §§2–3. It neither runs
the Python sweep nor translates its interval AD or its transcendental routines.
In particular, §§4–5 describe the deposit, not floating-point assumptions needed
by the new proof. No split or pruning decision comes from a historical log.

### Data and machine model

`verify_prover.py` reconstructs `inputs.bin` and compares every byte. Layout is
that of `Data` in `prover.cpp`, little-endian binary64, including the interleaved
lower and upper endpoints of each of the six coordinates after each 16-byte
zero-padded root identifier. The program requires the exact file length. Check
the manifest before running: this is trusted certificate input, not a parser for
untrusted data. Chart centers, lower Jacobians, η, grid coordinates, D values,
root endpoints and τ are the **exact dyadics** defining the tests. The verifier
proves that τ bounds a above, that the grid starts above H and that the long
domain starts below H. Neither H nor δ is rounded to decide a branch. Arb
encloses p, u, Q, the radial scale, all harmonic coefficients including the
exact correction, the circle table and series coefficients. Conversion takes
outward neighbors and checks strict containment (exact zeros are kept).
Combine opposite frequencies by sin(−x)=−sin(x); this leaves ten harmonics.
The same `terms` are used in the chart proof and to form this input.

The reference build is GCC 11.4.0 on x86-64 Linux with the flags in `Makefile`.
Each worker sets FE_UPWARD and checks MXCSR rounding bits and that DAZ and FTZ
are clear. Assertions are required. Scalar SSE2 `addsd`, `mulsd`, `divsd` and
`sqrtsd` explicitly perform the elementary operations, without contraction or
an assumed error bound on a math library. Negating an upward operation on the
negative result gives a downward one, e.g. −up((−x)y). The sign cases of
multiplication select extreme endpoint products, square inserts zero on crossing,
and reciprocal reverses positive endpoints. For sqrt of a strictly positive
argument the predecessor of the upward result is a lower bound. Denominators
are strictly positive: y ≥ .8, d ≥ 1.8, radial scale denominator > 1, and mesh
widths > .049. No dot product used for certification is evaluated by BLAS.

Only small finite scalars occur: coordinates have modulus ≤ 4, lengths < 6,
inverse lengths bounded outward by 1.26, angular frequencies ≤ 28, radial arguments have modulus
< 4, coefficient magnitudes < 1, and every accepted weight is finite in [0,100].
Even bounding each polynomial and its first two derivatives by 1000, and
each geometric speed by 100, the derivative sums and losses are far below
10²⁰. The table uses parameters within rounding distance of [0,1]. The exact
unit phases at centers are evaluated with narrow intervals (no repeated powering
beyond 14); even replacing each initial component by [−2,2] in those products
leaves ample exponent range. Gradual underflow preserves directed containment.

For sin and cos, choose any integer k by a floating estimate. Subtract kπ/32
using the enclosure for p times the exact dyadic 7k/32. At the binary midpoint
of this residual interval the checked absolute argument is < .051. Horner uses
degrees 9 and 10; both alternating tails are at most .051¹¹/11! < the binary
1e−21. Rotate by the Arb pair for k modulo 64. The error vector from truncation
has norm at most the sum of the two tails; even twice .051¹¹/11! is below
1e−21. Enlarge each rotated component by this allowance and the greater of
the two outward distances to the residual endpoints (unit Lipschitz constant).
This works even if the chosen k is not nearest. Later `spread` applications
likewise use a certified phase variation and intersect with [−1,1]. No atan
is needed: raising (dx−i dy)/r to the seventh power supplies the inverse edge
rotation for the harmonics. Hence there is no branch cut or clipping issue.

### Tests on a closed box

Use the length, apex dot product, symmetry and circumradius conditions of §5.
The owner normals have arguments tᵢ+(2e+1)p. For edge e and opposite vertex j
the gap is n·D + cos(t_other−t_owner+(2j−2e−1)p) − u. Cycling j−e through
all residues gives the same seven cosine values on every edge of an owner.
`separate` computes each at the center, expands by both angular half-widths,
and takes the minimum of their upper bounds. The independently widened normal
projection plus this minimum must reach u on a separating axis. Testing both
owners yields 14 possibilities. None means overlap; exactly one forces every
vertex constraint there. A chosen center vertex need not be extremal.

For a slab, fix that vertex and rotate the relative phase by −2kp when the
owner edge advances by k. On each of the other six edges the upper gap must
be strictly negative. This forces the remaining gap to be nonnegative by §5.
The .03 filter merely drops constraints. These tests are applied to the whole
box, not just its feasible center. For a long root `budget` uses the bilinear
rectangle argument in §5, this time with all corner interpolations outward.
The two endpoint cosines are x/l and (d−x)/r; the apex cosine is the apex dot
product divided by lr. Only a certainly negative apex can cause a subtraction.
If its sign is ambiguous, discarding any possible credit and adding the possible
debit is conservative. D vanishes below the grid. A minimum crossing its start
is replaced by zero. All radius ranges may be intersected with d ≤ 4 for feasible
points. Main compares directly to τ except on a certified chart.

For each variable hᵢ is the upward maximum distance from the computed center to
either endpoint. On a segment from this center parameterized over [0,1], write
V for the displacement of an edge vector D=(X,Y), and Hx,Hy for componentwise
bounds on V obtained by adding the appropriate hᵢ. Then

    |r'| ≤ (sup|X| Hx + sup|Y| Hy)/inf r,
    |φ'| ≤ (sup|X| Hy + sup|Y| Hx)/inf r².

For a term P(r) sin ψ put f=(l,m,−l−m), ψ=f·(tᵢ,tⱼ,φ), with l,m signed
integer frequencies. The sum of absolute frequencies times the last three
speed bounds encloses the phase change. `first` uses either the natural value
or the center lower value minus Σ hᵢ sup|∂ᵢ b|. The Cartesian edge gradient
is the sum of the radial derivative times D/r and the φ derivative times
(−Y,X)/r², with opposite signs on the two endpoints. The angle derivatives
are the first two components of f times P cos ψ.

`second` uses Taylor with the center gradient. In velocities (r',tᵢ',tⱼ',φ')
the matrix of the second derivative along the segment has blocks

    [ P'' sin ψ         P' cos ψ fᵀ ]
    [ P' cos ψ f     −P sin ψ f fᵀ ].

Add r P' sin ψ to the φφ entry and subtract f₃ P cos ψ/r from **each**
of the symmetric rφ entries, by r''=rφ'² and φ''=−2r'φ'/r. The program
sums these interval matrices per edge before bounding the quadratic form.
For nonnegative speed bounds w, charge max(0,−inf Mᵢᵢ) wᵢ²/2 per diagonal
and sup|Mᵢⱼ| wᵢ wⱼ per unordered off-diagonal pair. Integration against 1−t
justifies these factors even though radial and angular speeds vary. Area costs
an additional h_d h_y/2. This derivation uses no assumption about independent
attainability of the speed bounds or feasibility of the segment.

For a constraint g, the formula for g'' in §3 gives the upper Taylor loss

    h_owner (Hx sup|sin n_angle| + Hy sup|cos n_angle|)
      + [max(0,−inf n·D) h_owner² + (h_owner+h_other)²]/2,

where owner and other subscripts refer to angular coordinates. For b−Σλg,
subtract the weighted center values and gradients as intervals, and add the
weighted upper losses to the lower loss for b. `dual` uses forced constraints;
`slab` additionally allows the six-edge tests. Iterative projection only proposes
nonnegative dyadic weights. Their quality affects speed, never validity. The
final test is independent of all heuristic dot products. At feasible points
b ≥ b−Σλg; a certified lower bound reaching the budget suffices.

`chart` uses exactly the frame in §3, with arbitrary integral periods removed
from the two angles. Candidate lookup is heuristic. All six J' rows must lie
within ±η (so the first five are even within ±ρ), and all five full interval
gaps have upper endpoint ≤ η. The widened-window proof applies, including for
ties and boundary points. A chart proves b ≥ a directly, not necessarily b ≥ τ.

### Enumeration and trust boundary

Every unresolved node must have a strictly interior binary cut. Its two closed
children share this bit-identical cut and otherwise retain their parent bounds.
If the largest half-width falls below 1e−10 without closure or a cut fails,
the program prints the box in hexadecimal and aborts; it never counts it as a
leaf. Each OpenMP task owns a child by value. Only per-worker counters are
mutated in the enumeration, apart from the atomic throttle for task creation.
An implicit parallel-region barrier completes all descendants before reporting.
Thus `open=0` follows from exhaustion rather than an estimate of the queue.
Every row additionally checks nodes = 2 splits + 1. Roots are processed from
scratch, without checkpoint, timeout, random split or external scheduler.
Counts are summaries, not proof certificates by themselves. Re-execution is
required to reproduce the exhaustive part; hardware, compiler, runtime and the
arithmetic model remain in the trust base. This is not a proof-assistant kernel
verification.

## 9. Closure and comparison

The independent eight-thread sweep used the same executable for the preliminary
benchmarks, diagnostics and final enumeration. Source SHA-256:
`5d8d72e04d4eca0158dd7e4ba1b7d42133641ff5909dba04f8c7ae39e6400184`;
input `60820f721dc6f464290560386d99310194e857a9823d98f323499bfc2b526b82`;
reference executable `25fb03f4230d847afa64488d19e169dc2b83107ce63c685a21253cfa32c53c91`.
The executable is not distributed. Its hash is build-specific. The preliminary
runs on main 6, long 31 and main 38 took 0.523169, 0.688394 and 1.898798 seconds
and gave the same counters as their final rows. The complete CSV is the record
of the subsequent run, not a splice of benchmarks.

| Counter | Main | Long | Total |
|---|---:|---:|---:|
| Roots | 54 | 45 | 99 |
| Nodes | 30,868,438 | 26,877,725 | 57,746,163 |
| Splits | 15,434,192 | 13,438,840 | 28,873,032 |
| Infeasible | 6,402,570 | 7,265,519 | 13,668,089 |
| First | 1,470,816 | 2,139,145 | 3,609,961 |
| Second | 1,030,191 | 1,446,621 | 2,476,812 |
| Dual | 3,021,740 | 1,452,141 | 4,473,881 |
| Slab | 2,982,116 | 1,135,459 | 4,117,575 |
| Chart | 526,813 | 0 | 526,813 |
| Open / stuck | 0 / 0 | 0 / 0 | 0 / 0 |
| Sum of row times (s) | 68.435058 | 57.277986 | 125.713044 |

The following are terminal boxes (splits + 1), not visits. Both computations
close the same named regions. The reference column is from the deposit, not a
claim to have finished a separate rerun of its code.

| Region | Deposited | Independent |
|---|---:|---:|
| main 0 | 264,302 | 167,753 |
| main 6 | 233,424 | 120,353 |
| main 18 | 547,420 | 191,088 |
| main 38 | 11,075,783 | 430,291 |
| main 39g | 4,215,383 | 2,489,961 |
| main 39h | 4,831,869 | 3,233,577 |
| main 44 | 258,859 | 165,933 |
| long 0 | 470,482 | 400,697 |
| long 17 | 422,303 | 296,691 |
| long 31 | 223,443 | 146,409 |
| long 44 | 427,664 | 358,426 |

Counts need not agree: the center rounding, harmonic combination, derivatives,
constraint selection, projection, chart test and order of tests differ. In
particular the new dual search may use several slab constraints together.
The acceptance criterion is closure, not closeness of totals.

`--primitives` was checked on 100,100 deterministic cases, including subnormal
operands, sign changes, very narrow intervals, powers of two and points near
trigonometric extrema and reduction boundaries. Arb precision was raised for
widely separated exponents. `--samples` takes the first 2,500 leaves per
nonchart rule in each of main 6 and main 38, 5,001 in long 31, and 10,001 chart
leaves in main 39h, in serial lower-child-first order. For each of these 60,006
boxes the Arb checker proves the indicated conclusion over the whole box,
subdividing when necessary (77,392 terminal subboxes). It uses separate atan
angle formulas, uncombined harmonics, full half-plane checks, direct chart
products and bilinear corners; for dual decisions it checks the recorded
dyadic weights and the hypotheses of each active constraint. It does not
assume the C++ lower bounds or compare only at representative points.

For the eight probes in §6, `--boxes` reports complete preorder subtrees, with
44, 1, 387, 2, 1, 1, 1 and 1 leaves respectively. The checker verifies the path
inputs, every parent-child partition and each terminal conclusion, in addition
to the separate proofs in §6. C++ split three probe roots. Arb split only the
long 17 leaf (439 subboxes for 438 leaves). All closed. The proof
of coverage is the full interval run with §§2–3 and 8, not extrapolation from
the diagnostic samples. Combining the resulting upper bound with the explicit
packing of §3 proves equality for unrestricted packings.
