# ECGrav test suite

Automated regression tests for the ECGrav paclet, derived from the manual
checks in `BuildingAndInstallingPaclets.nb`.

## Layout

| File | Contents |
| --- | --- |
| `TestPrelude.wl` | Loads the package **from source**, defines shared fixtures, float-comparison helpers, a message-argument collector and the correlation-time oracle. |
| `PureComplexes.wlt` | 216 tests: complex constructions, observables, dimensions, geometric predicates, structural checks on the random-complex generators, and the complex-space MCMC driver with its two preparatory stages. |
| `MCSims.wlt` | 140 tests: exact assertions for Hamiltonians / data & free-energy helpers, internal-consistency and smoke tests for the stochastic MC drivers, ground-state search, Wang–Landau and the tempering/schedule drivers. |

## Running

Via the Wolfram MCP `TestReport` tool, or from a kernel:

```wl
Needs["MUnit`"];
TestReport["/Users/012759760/Desktop/Research/ECGravMathematicaPackage/Paclet/ECGrav/Tests"]
```

Expected: **356 tests, 356 passing** (339 took 157 s on CI at 1.19.0; the MC smoke tests and the unlabeled-sampler uniformity check dominate).

## Design notes

**Tests load from source, not from the installed paclet.** `TestPrelude.wl`
does `Get[.../Kernel/ECGrav.wl]` so the suite always exercises the current
working tree. Running the notebook instead tests whatever paclet is installed,
which can silently lag behind the source until `PacletBuild` is re-run.

**Paths are absolute.** Under `TestReport`, `$InputFileName` does not point at
the `.wlt` being run, so relative-path resolution is unreliable. Each file
prefers a `$InputFileName`-derived path only when it actually resolves, and
otherwise falls back to the absolute root in `TestPrelude.wl`. If the repo
moves, update `$ECGravRoot` there.

**`LaunchKernels[]` in the prelude.** Much of MCSims runs on `ParallelTable`,
and `LowEnergyStates` divides by `$KernelCount`, so it fails outright when no
parallel kernels exist. The notebook always calls `LaunchKernels[]` before use;
the prelude mirrors that.

**Float comparisons** use `SameTest -> floatEq` (1e-6) or `looseEq` (1e-3)
rather than exact equality.

**Three classes of test.** Hamiltonians and data-analysis helpers are pure
functions of their inputs, so exact values are asserted. The Monte Carlo
drivers are stochastic, so they are smoke-tested: the result is well-formed,
and the diagnostic-plot functions still emit their plots (this guards the
plot-restoration fix — these are the tests that would have caught the plots
being stripped).

Where a driver is stochastic but its output is *self-referential*, a third
option beats a smoke test: assert **internal consistency**. `GraphMultiHistogram`
and `GraphParallelTempering` are not seed-reproducible — two runs under the same
`SeedRandom` give different numbers — so no value can be pinned. But every
replica records both a graph and that graph's energy, so recomputing the
Hamiltonian from the recorded graph must reproduce the recorded energy, and the
recorded ground-state energy must be the energy of the recorded ground states.
Those hold for any correct run and fail on malformed output, which a shape check
does not. See `mcReplicasConsistentQ` and `groundStatesConsistentQ` in the
prelude, used by `GraphMultiHistogram-invariants` and
`GraphParallelTempering-invariants`.

One trap worth knowing: `minEstates` is legitimately empty when nothing beats the
`minEToBeat` threshold, and the ground-state check then passes vacuously. The
invariant test passes a reachable threshold (`0.0`, not the `-100.0` used by the
`Part::take` smoke test) precisely so the check has something to compare.

That vacuity hid a real bug, so both invariant tests now demand a non-empty
`minEstates` **and** assert the property internal consistency cannot see:
the reported minimum must be at or below every energy the run wrote into its own
chart. Consistency only says the recorded energy matches the recorded states; it
says nothing about whether better states were visited and dropped, which is
exactly what was happening. When a driver's own output records the series it
measured, compare the summary against the series — not just against itself.

**Do not assert float identity with `==`, `===`, or `floatEq`.** On machine reals all
three are tolerant: `==` and `===` forgive about 65 ulps (`0.1+0.2 === 0.3` is
True), and `floatEq` is 10^-6. Association key lookup is tolerant too, so
`<|0.1+0.2 -> x|>[[Key[0.3]]]` finds the entry. When a test needs to know that a
number is *exactly* the one a function computed — as
`GraphSweepReplica-canonical-energies` does, since the values it rejects differ
from the right answer by 10^-16 — use `Order[a, b] == 0`, which is bitwise.
The corollary for the package itself: `==` and `<` share that tolerance and never
both hold, so they are a consistent three-way comparison and drift of a few ulps
is invisible — *except near zero*, where a relative tolerance has nothing to
scale. Energy comparisons around `0.` are where to look.

The two regression tests for that bug show a way around non-reproducibility that
is stronger than either pinning or a smoke test: **make the chain deterministic by
physics rather than by seed.** K4 is the exact ground state of `h[-1.,0.]` and
every move out of it costs `+4`, so at beta 10 the acceptance weight is `Exp[-40]`
and the chain provably cannot leave in the number of steps taken. The expected
energy is then a hand-computed constant, and the test neither pins an RNG stream
nor settles for a shape check. Freezing a chain this way works wherever a fixture's
energy gap can be computed by hand.

**Stochastic is not the same as unreproducible.** The whole complex-space MCMC family —
`RandomPureSimplicialComplexMCMC` and its two stages — contains no `ParallelTable` in any of
its ten definitions, so two runs under the same `SeedRandom` agree exactly and results *can*
be pinned: `eqlT`, `converged`, `corrT` and `corrTValues` are all asserted as values. Check
for parallelism before falling back to a smoke test.

**Asserting messages.** `messageArguments["Sym::tag", expr]` (prelude) returns the filled-in
arguments of every matching message, not just the fact that one fired. It is built on
`Internal`HandlerBlock`, which sees messages *before* `Quiet` and before the `General::stop`
repeat limit — so the call under test can be wrapped in `Quiet`, keeping the run's output
clean, while the test still sees all of them, including the fourth and later copies of the
same message. `Check` and `$MessageList` give you neither the arguments nor the copies past
the limit. Every message assertion is paired with a negative control that the message does
*not* fire on the healthy path.

**Oracles.** Where possible, expected values are independent of the
implementation: known surface topology (`EulerChi[tetrahedron] == 2`,
`EulerChi[torus] == 0`, octahedron Betti numbers `{1, 0, 1}`, f-vector
`{6, 12, 8}`, orientability of the seven surfaces) and values stated in the
notebook (`NumVertexLabeledPureComplexes[3, 3] == 2649`, automorphism order 24). The
remainder are characterization tests that lock in current behaviour.

## Fixed bugs (found while building the suite, now regression-tested)

- **`Branchedness[facetList]` used to leak a `Null`** (e.g.
  `-1/4 + (-3/2 + Null)^2`) because a facet list was misinterpreted as an
  adjacency matrix. It now routes facet lists through `GraphFromCliques`, with
  the adjacency-matrix overloads guarded (mirroring `RmsPurity`). Guarded by
  `Branchedness-*` tests in `PureComplexes.wlt`.
- **`LowEnergyStates` divided by `$KernelCount`** and failed with `Power::infy`
  if called before `LaunchKernels[]`. Now uses `Max[$KernelCount, 1]`. The
  `LowEnergyStates-energies-no-kernels` test calls `CloseKernels[]` first to
  exercise the `$KernelCount == 0` path directly.
- **`CombinatorialSphereQ` conflated spheres with closed manifolds** — it returned
  `True` for a torus, Klein bottle, and projective plane. Split into
  `ClosedCombinatorialManifoldQ` (the closed-manifold test the old code actually
  implemented) and a corrected `CombinatorialSphereQ` (closed manifold **and** the Euler
  characteristic of a sphere, χ = 1 + (−1)^d; exact for surfaces). Guarded by
  `CombinatorialSphereQ-surfaces` and `ClosedCombinatorialManifoldQ-surfaces`.
- **`ExactExpectationValue` emitted a stray `Part::partd`** while probing its observable
  overload. The numeric-observable pattern test now uses `MatrixQ[obsValues, NumericQ]`.
  The `ExactExpectationValue-AvgDeg-highbeta` test now declares **no** expected messages,
  so it fails if the message reappears.
- **`GraphParallelTempering` / `GraphMultiHistogram` emitted `Part::take`** when a
  replica's accepted-swap count reached `NN`; the beta-history trim now clamps to the
  buffer length. A `Mod[_, 0]` progress-print glitch on short runs (`Floor[NN/5] → 0`)
  was fixed at the same time. Guarded by `GraphParallelTempering-smoke-no-Part-take`,
  which asserts a clean, message-free run at the triggering boundary (`NN == swapAccept`).
- **Automorphism orders came from Wolfram's `GroupOrder`**, which in version 15.0.1 returns too small
  an order for some large groups, without a message and depending on the vertex labels. They are now
  products of orbit sizes. Guarded by `vAut-large-groups` and `fAut-large-groups`, whose labelings
  are ones that 1.19.1 gets wrong, and by `PairOrbitSize-ratio-*` for the unlabeled graph moves.
- **`CvOverT` returned C_v, not C_v/T**, up to 1.19.2: β² times the variance of the energy instead of β³. So
  `GraphCEITempSchedule` made equal steps of the mean energy, not of the entropy. `CvOverT-single-beta` could not see
  it, because it repeated the formula of the code. Now guarded by the entropy, which comes from other functions:
  `CvOverT-is-the-slope-of-the-entropy`, `CvOverT-two-levels-gain-log-2` and
  `GraphCEITempSchedule-equal-steps-of-the-entropy`.

## Known gaps / suspected bugs

**Message strings must be built with `<>`, never as one literal spanning source lines.** A
literal that wraps carries the newlines and tabs into the message text, so when the `` `1` ``
slots are filled the result renders as misaligned columns rather than a sentence. All seven
that had slots and wrapped are fixed. Checked by parsing `Messages[…]` for every public symbol:
251 message strings, 117 `::usage` (where wrapping is conventional and harmless) and 134 not, of
which 18 carry slots and **0 now carry embedded whitespace**.

Worth knowing if you re-run that check: `Messages[sym]` returns rules whose left side is a
literal `HoldPattern[…]`, so a pattern like `HoldPattern[MessageName[_, t_]] :> v_` matches
*nothing* — `HoldPattern` is transparent in pattern position and you need
`Verbatim[HoldPattern][…]`. Two earlier versions of this scan reported a clean bill of health
while inspecting nothing at all. Assert a non-zero count of messages parsed before trusting the
result.

**The parallel settings never reached subkernels** — fixed, and worth recording because of how
it hid. `SyncParallelSettings` pushed `$ECGravMaxEquilibriationSweeps` (and later
`$ECGravMaxCorrelationSweeps`) with `DistributeDefinitions`, which silently skips every symbol
whose context has been registered with `ParallelNeeds` — and the drivers' callers always
register `ECGrav`. It returned `{}`, shipped nothing, and the helper then recorded success, so
all ten `ParallelTable` sites that reach an equilibriator went on reading the subkernels' own
defaults and a user raising the budget saw no effect. It now pushes by assignment through
`ParallelEvaluate`, with the values inlined via `With` because `ParallelEvaluate` holds.

Two things kept this invisible for a release. The original check measured `General::newsym`
counts, which shows *package definitions arriving* — a different mechanism. And the obvious
assertion, `ParallelEvaluate[sym]`, inlines the master's value at send time and passes whether
or not anything arrived. `SyncParallelSettings-reaches-subkernels` therefore asserts
through `OwnValues` on the subkernel, and carries the `DistributeDefinitions` call as a
negative control. Note it loads the subkernels from source first: `ParallelNeeds["ECGrav`"]`
alone resolves to the *installed* paclet, so a test written the obvious way checks whatever was
last built rather than the working tree.

The three suspected-wrong-behaviour bugs previously flagged here have been fixed at the source
(see above) and are regression-tested. What follows came out of an audit of the equilibriation
criterion. Most of what it found has since been fixed; this records what was wrong, so the
reasoning behind the current shape is on the record, and what is still open.

All four equilibriators (`GraphEquilibriate` ×2 on three tracks, the two complex-space ones on
four) share one criterion: for each watched scalar build
`sqMeanEMat[[i,j]] = (mean of track i's newest inWinLength values − mean of track j's oldest
inWinLength)²`, and stop when its mean, `sqMeanPairwiseDiff`, falls below a threshold.

**Fixed — the threshold was off by the effective sample size.** It used to be `meanLateVar`,
the variance of the *individual* energies, against a left-hand side that is a squared
difference of 30-point *means*. The criterion therefore reduced to a test of whether the
autocorrelation time is short: for equilibrated tracks the ratio it computed is `2·tau_int/15`,
measured across AR(1) tracks at `rho` 0 to 0.95 and matching that prediction, with the 50%
crossing at `tau_int ≈ 7.5` for both three and four tracks. At the `corrT` of 2 these chains
show, it passed with a 14× margin. The cost was power: two of four tracks displaced by 1σ were
declared converged 99% of the time, 50% detection needing ≈1.35σ. On the real chain,
`Partition[Range[20],2]` at `labelingChoise 2` correctly failed its first check at a 1.59σ
cross-track gap, then passed at sweep 430 with 1.04σ still outstanding, against 0.45σ once
genuinely mixed.

The threshold is now `expectedSqDiff`, twice the variance of a window mean, estimated from the
scatter of the non-overlapping window means inside each track. Its pass rate on equilibriated
tracks is flat in the autocorrelation at ≈50% per check. The residual gap on that same system
drops to **0.47σ** for ten extra sweeps. See the CHANGELOG for the reproducibility note.

**Also fixed since.** The metastability escape `Tr[sqMeanEMat] < 1e-5` read only the diagonal
— each track's own drift — so four tracks each frozen at a *different* energy gave a trace of
exactly 0 and passed however far apart they sat (demonstrated at energies 1, 4, 9, 16; jitter
of 1e-4 still leaves the trace at 1e-9). It has been removed, and with it the `1e-5` / `1e-6`
disagreement between overloads. Its legitimate job — a chain whose observables genuinely never
move — is now the explicit `::nosignal` outcome.

The criterion is also no longer applied every sweep. Consecutive checks shared all but one of
their points, so it was re-read hundreds of times over the same data and stopped at the first
favourable fluctuation; it now runs once per `inWinLength` sweeps.

Still open:

- `Abs` on `sqMeanPairwiseDiff` is redundant — it is a mean of squares.
- `eqlT` still does double duty — it is the burn-in estimate *and* the basis for the
  correlation-time run length — but the run is now capped at `$ECGravMaxCorrelationSweeps`
  (default 1000), so the coupling can no longer scale without bound, and a run that turns out
  short for what it measured says so through `::shortrun`. What is still not done is setting
  the run length from the measurement need directly: the standard rule is
  `numsweeps >= 20*tau`, discovered adaptively. That would usually run *shorter* than 1000 at
  the `corrT` of 2-4 these chains show.

`expectedSqDiff`'s predecessor was *not* the noisy part, contrary to the note this section used
to carry: its level varied by only 9–19% across checks on real runs, and consecutive checks
share 29 of their 30 points, so the median step was 2%. The scale error dominated it entirely.

Verified sound, so as not to leave these in doubt: the ring buffer is written at index 1 and
`RotateRight`ed each sweep, so at the first check (sweep 401) it holds the last 400 energies
with no initial zeros left, index 1 newest; `Entable[[i]][[1;;30]]` really is the recent window
and `[[371;;400]]` the old one. Both windows are 30 long. The criterion is scale-free in the
energy unit.

## The complex-space MCMC family

`RandomPureSimplicialComplexMCMC` promises independent uniform draws, and that promise rests
entirely on its two preparatory stages. The driver and both stages are covered in
`PureComplexes.wlt`, each in both its free-vertex and its fixed-vertex overload.

**Equilibriation.** `outWinLength = 400` and `inWinLength = 100`, so a converged run reports
`eqlT = numsweeps - 300`, and the test is evaluated once per `inWinLength` sweeps rather than
every sweep. A system that passes at the first check therefore reports `eqlT = 101`, and each
further check adds 100 — do not read a repeated 101 as a stuck value. Pinned values across the
suite run 101 to 201.

Two scalars are watched, the energy and the vertex (or edge) count, and a scalar that never
varied gets no vote. If none of them varied there is no evidence either way, and `::nosignal`
says so rather than reporting convergence silently.

**Correlation time.** The measurement run is
`Ceiling[Min[$ECGravCorrelationRunMultiplier*eqlT, $ECGravMaxCorrelationSweeps]]`, the
multiplier defaulting to 5. Both halves matter, because equilibriation time and measurement time are different quantities — how
long the chain took to forget where it started, against how long it takes to forget where it
was a sweep ago — and only the second governs how long you have to watch. Deriving the run from
`eqlT` alone meant widening the equilibriation window added a constant to `eqlT` and multiplied
this run along with it, which is where a 0.9 s driver call became 16 s.

The multiplier is the half that binds on short runs — below `eqlT` 200 at the default cap, the
multiple is the smaller of the two and raising the cap alone does nothing — so it is the knob a
user with a short run actually needs. It appears twice per routine, once setting the run and once
as slot 3 of `::shortrun`; the `-run-length-multiplier` tests on both sides check the message
argument as well as the count, because the two moving apart makes the message misreport the
setting it is telling you to raise.

One trap when writing tests against it: `lastLag = numsweeps - 10`, so at the default `5*eqlT` an
`eqlT` below 3 leaves no lag range at all and every reported value collapses to the floor of 2.
The short-run probe passes `eqlT -> 4` for exactly 20 sweeps; do not lower it. A fractional
multiplier is allowed and the run length is rounded up, which is what keeps `numsweeps - 10` an
`Integer` — `LazyCorrelationTime` takes `lastLag_Integer` and would otherwise sit unevaluated.

Failure is forced deterministically by setting `$ECGravMaxEquilibriationSweeps` **below 400**:
the convergence criterion is inside `If[numsweeps > outWinLength, …]`, so it never runs and
non-convergence does not depend on the draw. `eqlT` is then the lower bound
`Max[budget - 400 + 30, 1]`; budgets of 100 and 380 exercise the clamped and unclamped
branches. A *realistic* non-convergence — one where the criterion runs, fails, and puts real
numbers rather than `Indeterminate` into the `::noconv` diagnostics — needs a large system
whose replicas start far apart, and there is no reliable recipe for one. The recipe that worked
until the free-vertex sweep's move changed, `Partition[Range[20], 2]` with `labelingChoise -> 2`
and a budget of 402 (~19 s), now converges about three times out of four: the chain forgets its
start too quickly.

**The free-vertex move.** A step replaces a random facet by one that reuses *j* of the remaining
vertices, *j* uniform on 0…*p*, and its acceptance carries a Hastings factor. Three tests guard it:
`-leaves-the-extreme-starts` (the first move, a facet drawn uniformly from all *pM* labels, could
not leave the driver's own fewest-vertices start at *p* = 5, *M* = 20),
`-mean-vertex-count-matches-exact-counts` (a chain that lost the factor would still run and
equilibriate, on the wrong distribution) and `-one-facet-returns`. The first and the last fail on
the 1.19.0 sweep, and the first two fail when the factor is deleted; both were run.

**Correlation time.** The reported values are checked against `mcmcCorrT` in the prelude, an
independent implementation of the documented integration rule. The driver measures its
observables internally, so the test recovers them: one of the supplied operators records the
complex it is handed — the same post-sweep complex the driver measures in that iteration —
and the energy and the vertex/edge count are deterministic functions of that complex, rebuilt
with the sweep's own arithmetic so the reconstruction is bit-for-bit.

Two things make that test non-vacuous. Real MCMC observables at small `(p, M)` decorrelate
within a handful of lags, so every value sits on the floor of 2 and an oracle comparison
proves almost nothing; a second operator that just counts sweeps supplies a monotone ramp
whose autocorrelation never turns over, which drives the lag loop to its end and produces a
value well off the floor. And the same oracle on shuffled series must give a *different*
answer, so the agreement is not an artifact of everything defaulting to 2.

**The end of the lag range needs a short run to be visible at all.** The integral runs to
`lastLag = numsweeps - 10`, includes its terminating non-positive term, and stops one lag
short when the autocorrelation never turns over — conventions carried over from the
pre-`f454c39` tabulated form. For a ramp the normalized autocorrelation at lag `t` is
`((N-t)/N)^2`, so over 310 sweeps the last ten lags come to about 0.02 in total and *no*
change to the lag budget can move `Ceiling`: the long-run test above is blind to it, and a
`lastLag -> numsweeps-20` mutation slips through it untouched. Over 20 sweeps those same ten
lags are half the integral, and both conventions become first-order.

That is what `-short-run-lag-range` is for. At `eqlT -> 2` the linear sweep counter reports 7
where `lastLag = numsweeps-20` reports 2, and a quadratic counter reports 6 where dropping
the one-lag-short convention reports 7 — the only place either is observable in the output.
Both mutations were run and both now fail the test. Note the probes have to be synthetic:
a real observable turns over within a handful of lags and never reaches the end of the range.

**The driver.** Four definitions: from a seed complex, free-vertex and fixed-vertex, and two
continuation overloads that take a previous run's association and skip straight to sampling.
Each returns `{measurements, data}`, a measurement row being
`{sweep index, energy, vertex or edge count, operator values…, complex}`.

The rows are checked for **internal consistency** rather than pinned: recomputing the energy,
the count and the operators from each row's own complex must give back that row's numbers
(`mcmcMeasurementsConsistentQ`, which recomputes through the package's own sweep at `NN = 0` —
no steps run, so what comes back is derived from the complex it was handed). A stale state or
an operator column out of step fails there where a shape check would not; a corrupted copy is
the negative control on the predicate.

Three behaviours needed a probe rather than an assertion on a healthy run:

- **The abort on unequilibriated chains** passes a call-counting operator. It has to stay at
  zero — `$Failed` on its own does not distinguish aborting from sampling and then giving up.
- **The continuation really skips both stages**, shown by the diagnostic plot: equilibriation
  is the only stage that `Print`s one, so the full pipeline emits at least one and the
  continuation must emit none.
- **`corrT` is the spacing between samples**, not just a reported number. Feeding the
  continuation `corrT -> 0` makes the sweep run no steps and freezes the chain, so every
  sample must come back identical to the state it started from; `corrT -> 6` is the control
  that the same call moves when allowed to. Zero is a probe, not a value the stages produce.

## Coverage

74 of the package's 117 public symbols are exercised by the suite. Recently added:

- **Free-energy / reweighting helpers** — `EmpCorrelationTime`, `DSpecificHeat`,
  `NegativeBetaTimesFreeEnergy`, `CvOverT`, `ExtrapolatedExpectationValue`,
  `ComputeMinusBetaTimesFreeEnergy`, as deterministic oracles. The reweighting family is
  tested at the **single measured beta**, where the free-energy factor cancels and each
  reduces to a closed form (−βF equals the supplied value, the extrapolated observable
  equals its sample mean, Cv/T equals β³(⟨E²⟩−⟨E⟩²), the self-consistent free energy is 0). `CvOverT` is
  also compared with the slope of the entropy at temperatures that were not measured.
- **`GraphCEITempSchedule`** — all four forms, on graphs with 4 vertices: the temperatures are at equal steps of the
  entropy of the samples that the call returns.
- **Ground-state search** — `GradDescent` (deterministic: returns a valid adjacency matrix
  and never increases the energy), `SGradDescent` and `SimulatedAnnealing` (seeded smoke).
- **Random-complex generators** — structural checks on
  `RandomFacetLabeledPureSimplicialComplex`, `RandomUnlabeledPseudoManifold`, and
  `RandomPureSimplicialComplexMCMCSweep` (the output is a well-formed pure complex of the
  requested shape, whatever the draw).
- **Uniform samplers** — all three are covered, both branches. An earlier note excluded them
  for a "~30 s one-time parallel-distribution cost"; that cost was a **bug**, not an inherent
  price — the subkernels never received the counting functions, so every parallel sample came
  back malformed. Fixed in 1.5.0, and the parallel branch is now asserted directly by forcing
  the thresholds down. `RandomUniformUnlabeledPureSimplicialComplex` additionally has exact
  identity checks on its Burnside weights and profile marginals, which is what pins its
  uniformity; a wrong weight would still emit plausible complexes.
- **The complex-space MCMC family** — `RandomPureSimplicialComplexMCMCEquilibriate` and
  `RandomPureSimplicialComplexMCMCCorrelationTime` with pinned values, the `::noconv` /
  `::stuck` / `::alldefault` paths and their negative controls, and the correlation-time
  oracle; then `RandomPureSimplicialComplexMCMC` itself, all four definitions, by internal
  consistency of its measurement rows plus probes for the abort, the continuation and the
  sample spacing. See the section above.

Deliberately **still untested**, each for a concrete reason:

- **`GraphCTLSchedule`** — a check of its schedule needs long runs, since it does MC + reweighting at every
  schedule point.
- **Non-reproducible parallel functions** (`ErrorBootstrap`, the graph MC drivers) — no
  `SeedRandom` reproducibility, so no stable assertion on values. Note this is not the same
  as untestable: where the output cross-checks itself, assert that instead (see the
  internal-consistency tests above).
- **Uniformity of the MCMC draws** — that the family samples uniformly is settled by exact
  enumeration (whole state space, orbit sizes against the per-class weights, detailed balance
  on the transition matrix in exact arithmetic), not by the suite. A goodness-of-fit test on
  the drawn samples would be both slow and weak here, since consecutive draws are correlated
  by construction; the suite checks that the machinery runs and reports honestly, and the
  distribution argument lives outside it. The one exception is a check of the mean vertex count
  on the free-vertex chain, which would catch a lost Hastings factor.
