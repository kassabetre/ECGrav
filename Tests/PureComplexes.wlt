(* ::Package:: *)

(* Regression tests for the PureComplexes-domain public functions
   (simplicial-complex combinatorics, graph observables, dimensions,
   geometric predicates). Expected values were verified against the current
   source; many are independent oracles (known surface topology, notebook
   author's stated outputs). Run with the Wolfram TestReport tool. *)

With[{local = If[StringQ[$InputFileName] && $InputFileName =!= "",
        FileNameJoin[{DirectoryName[$InputFileName], "TestPrelude.wl"}], ""]},
    Get[If[local =!= "" && FileExistsQ[local], local,
        "/Users/012759760/Desktop/Research/ECGravMathematicaPackage/Paclet/ECGrav/Tests/TestPrelude.wl"]]];

(* ---------- Basic constructions ---------- *)

VerificationTest[
    ECGrav`FacetIncidenceMatrix[fst1],
    {{1, 1, 1, 0, 0, 0, 0}, {0, 0, 0, 1, 1, 1, 0}, {0, 1, 0, 1, 0, 0, 1}},
    TestID -> "FacetIncidenceMatrix-fst1"
];

VerificationTest[
    ECGrav`FacetAdjacencyMatrix[fst1],
    {{3, 0, 1}, {0, 3, 1}, {1, 1, 3}},
    TestID -> "FacetAdjacencyMatrix-fst1"
];

VerificationTest[
    ECGrav`CliquesFromFacetIncidence[ECGrav`FacetIncidenceMatrix[fst1]],
    fst1,
    TestID -> "CliquesFromFacetIncidence-roundtrip"
];

VerificationTest[
    ECGrav`FacetLabeledVertexListFromComplex[fst1],
    {{1, 3}, {2, 3}, {1}, {1}, {2}, {2}, {3}},
    TestID -> "FacetLabeledVertexListFromComplex-fst1"
];

VerificationTest[ECGrav`PureComplexQ[fst1], True,  TestID -> "PureComplexQ-pure"];
VerificationTest[ECGrav`PureComplexQ[{{1, 2, 3}, {4, 5}}], False, TestID -> "PureComplexQ-mixed"];
VerificationTest[ECGrav`FacetOrder[fst1], 3, TestID -> "FacetOrder-fst1"];
VerificationTest[ECGrav`CliqueOrder[ECGrav`GraphFromCliques[fst1]], 3, TestID -> "CliqueOrder-fst1"];

(* ---------- Euler characteristic (known topology) ---------- *)

VerificationTest[ECGrav`EulerChi[tetrahedron], 2, TestID -> "EulerChi-tetrahedron-S2"];
VerificationTest[ECGrav`EulerChi[octahedron], 2, TestID -> "EulerChi-octahedron-S2"];
VerificationTest[ECGrav`EulerChi[torus], 0, TestID -> "EulerChi-torus"];
VerificationTest[ECGrav`EulerChi[kleinbottle], 0, TestID -> "EulerChi-kleinbottle"];
VerificationTest[ECGrav`EulerChi[Table[0, {5}, {5}]], 5, TestID -> "EulerChi-5-isolated-vertices"];

(* The empty complex has no simplices, so its alternating sum is 0 -- and it must come back as
   a number, silently, not as $Failed with ::argerr. Both List overloads gate on Depth == 3 and
   Depth[{}] is 2, so {} used to reach the catch-all even though the adjacency helper's own
   n == 0 branch already returned 0.

   This is not a hypothetical shape. {} is what the link of an edge slices to when its two
   endpoints share no neighbour: any callback that computes a change under toggling edge (i,j)
   evaluates am[[sphInt, sphInt]], and on a sparse graph a large fraction of pairs have an
   empty link. The second assertion is that concrete route, on a graph whose vertices 1 and 2
   share nothing; before the fix it returned -1 + $Failed and poisoned every Metropolis step
   built on it. *)
VerificationTest[
    Module[{noCommonNbr = {{0,0,1,0},{0,0,0,1},{1,0,0,0},{0,1,0,0}}, link, toggled},
        link = noCommonNbr[[{}, {}]];
        toggled = noCommonNbr;
        toggled[[1,2]] = toggled[[2,1]] = 1;
        {ECGrav`EulerChi[{}],
         link === {},
         ECGrav`EulerChi[link],
         (* the link-of-an-edge identity the empty case has to satisfy: toggling an edge
            changes chi by chi(link) - 1, which for an empty link is -1 *)
         ECGrav`EulerChi[link] - 1 === ECGrav`EulerChi[toggled] - ECGrav`EulerChi[noCommonNbr]}],
    {0, True, 0, True},
    TestID -> "EulerChi-empty-complex-is-0"
];

(* ---------- Counting / combinatorics ---------- *)

(* NumVertexLabeledPureComplexes[p,q,n] counts q-element sets of p-subsets of [n] whose union is all of
   [n]. The values below were checked by direct enumeration of exactly that
   (Select[Subsets[Subsets[Range[n],{p}],{q}], Union@@#===Range[n]&]), so they are oracles
   independent of the recursion. NumVertexLabeledPureComplexes[4,3,12]=5775 is independently 12!/(4!^3 3!),
   the number of ways to partition 12 labelled vertices into 3 blocks of 4. *)

VerificationTest[ECGrav`NumVertexLabeledPureComplexes[3, 3], 2649, TestID -> "NumVertexLabeledPureComplexes-3-3"];
VerificationTest[ECGrav`NumVertexLabeledPureComplexes[3, 3, 7], 945, TestID -> "NumVertexLabeledPureComplexes-3-3-7"];
VerificationTest[ECGrav`NumVertexLabeledPureComplexes[3, 3, 9], 280, TestID -> "NumVertexLabeledPureComplexes-3-3-9"];
VerificationTest[ECGrav`NumVertexLabeledPureComplexes[2, 4, 6], 330, TestID -> "NumVertexLabeledPureComplexes-2-4-6"];
VerificationTest[ECGrav`NumVertexLabeledPureComplexes[3, 4, 8], 72380, TestID -> "NumVertexLabeledPureComplexes-3-4-8"];
VerificationTest[ECGrav`NumVertexLabeledPureComplexes[2, 4], 900, TestID -> "NumVertexLabeledPureComplexes-2-4"];
VerificationTest[ECGrav`NumVertexLabeledPureComplexes[3, 4], 441061, TestID -> "NumVertexLabeledPureComplexes-3-4"];

(* n outside p <= n <= p q is answered without building a row; both ends must give 0. *)
VerificationTest[ECGrav`NumVertexLabeledPureComplexes[3, 2, 2], 0, TestID -> "NumVertexLabeledPureComplexes-n-below-p"];
VerificationTest[ECGrav`NumVertexLabeledPureComplexes[3, 2, 7], 0, TestID -> "NumVertexLabeledPureComplexes-n-above-pq"];

(* q<=0: the empty complex covers no vertices, so N(p,0,n) is 1 at n==0 and 0 otherwise, and
   summing it over n gives 1. Negative q counts nothing. These returned Indeterminate (3-arg)
   and an unevaluated Total[Table[..]] (2-arg) before. *)
VerificationTest[ECGrav`NumVertexLabeledPureComplexes[3, 0, 0], 1, TestID -> "NumVertexLabeledPureComplexes-q0-n0"];
VerificationTest[ECGrav`NumVertexLabeledPureComplexes[3, 0, 5], 0, TestID -> "NumVertexLabeledPureComplexes-q0-n-nonzero"];
VerificationTest[ECGrav`NumVertexLabeledPureComplexes[3, -1, 5], 0, TestID -> "NumVertexLabeledPureComplexes-q-negative"];
VerificationTest[ECGrav`NumVertexLabeledPureComplexes[3, 0], 1, TestID -> "NumVertexLabeledPureComplexes-2arg-q0"];
VerificationTest[ECGrav`NumVertexLabeledPureComplexes[2, -1], 0, TestID -> "NumVertexLabeledPureComplexes-2arg-q-negative"];

(* Degenerate purity: no n in p..p q carries enough distinct p-subsets, so the sum is empty. *)
VerificationTest[ECGrav`NumVertexLabeledPureComplexes[0, 3], 0, TestID -> "NumVertexLabeledPureComplexes-2arg-p0"];

(* The 2-arg overload must agree with summing the 3-arg form over every vertex count. *)
VerificationTest[
    ECGrav`NumVertexLabeledPureComplexes[3, 5],
    Total[Table[ECGrav`NumVertexLabeledPureComplexes[3, 5, n], {n, 0, 15}]],
    TestID -> "NumVertexLabeledPureComplexes-2arg-equals-row-total"
];

(* Rows are cached per (p,q) behind a high-water mark, so a descending sweep of q must return
   the same values as an ascending one. *)
VerificationTest[
    Table[ECGrav`NumVertexLabeledPureComplexes[4, q, 12], {q, 9, 1, -1}],
    Reverse[{0, 0, 5775, 57345750, 29179710945, 5551975972620, 627962951769615,
        51166525553400015, 3312982055194610645}],
    TestID -> "NumVertexLabeledPureComplexes-descending-q"
];

(* Rows are filled by an explicit bottom-up loop, so recursion depth no longer grows with q;
   the earlier recursive form died on TerminatedEvaluation[RecursionLimit] before q=700.
   p=1 keeps the entries tiny: q singleton facets cover exactly q vertices. *)
VerificationTest[ECGrav`NumVertexLabeledPureComplexes[1, 800, 800], 1, TestID -> "NumVertexLabeledPureComplexes-deep-q"];

(* The cache cap and its reset are private by design -- they tune an implementation detail, not
   the mathematics -- so the tests below have to name them in ECGrav`Private`. That is
   deliberate, hence the suppression; it is scoped to this block so a genuine private-context
   slip elsewhere in the file still shows up. *)
(* :!CodeAnalysis::BeginBlock:: *)
(* :!CodeAnalysis::Disable::PrivateContextSymbol:: *)

(* Rows are cached only up to ECGrav`Private`$NumPCMaxCachedQ; past it the tail is advanced
   transiently and discarded. Where that boundary falls must not change any value, so pin the
   same row against literals with the cap below, straddling, and far above the q range. The
   cache is deliberately NOT cleared between these, so a stale high-water mark left by one cap
   would surface in the next. *)
With[{expected = {0, 0, 0, 0, 8408400, 12234151930, 3513295545760, 465021334918140,
        38280314838325560, 2271754355448413836, 105805316724776028360,
        4080228574475590322786}},
    VerificationTest[
        Block[{ECGrav`Private`$NumPCMaxCachedQ = 4},
            Table[ECGrav`NumVertexLabeledPureComplexes[3, q, 14], {q, 1, 12}]],
        expected,
        TestID -> "NumVertexLabeledPureComplexes-cap-below-range"
    ];
    VerificationTest[
        Block[{ECGrav`Private`$NumPCMaxCachedQ = 7},
            Table[ECGrav`NumVertexLabeledPureComplexes[3, q, 14], {q, 12, 1, -1}]],
        Reverse[expected],
        TestID -> "NumVertexLabeledPureComplexes-cap-straddling-descending"
    ];
    VerificationTest[
        Block[{ECGrav`Private`$NumPCMaxCachedQ = 10000},
            Table[ECGrav`NumVertexLabeledPureComplexes[3, q, 14], {q, 1, 12}]],
        expected,
        TestID -> "NumVertexLabeledPureComplexes-cap-above-range"
    ];
];

(* A cap of 0 switches caching off altogether and must still give the same answer. *)
VerificationTest[
    Block[{ECGrav`Private`$NumPCMaxCachedQ = 0}, ECGrav`NumVertexLabeledPureComplexes[3, 8, 14]],
    465021334918140,
    TestID -> "NumVertexLabeledPureComplexes-caching-disabled"
];

(* NumPCClearCache[] reclaims the rows and returns the bytes freed; nothing else holds a row,
   so the next call must rebuild to the same values. *)
VerificationTest[
    (ECGrav`NumVertexLabeledPureComplexes[4, 60, 120]; ECGrav`Private`NumPCClearCache[] > 0),
    True,
    TestID -> "NumVertexLabeledPureComplexes-clear-cache-reclaims"
];
VerificationTest[
    (ECGrav`Private`NumPCClearCache[]; ECGrav`Private`NumPCClearCache[]),
    0,
    TestID -> "NumVertexLabeledPureComplexes-clear-cache-idempotent"
];
VerificationTest[
    (ECGrav`Private`NumPCClearCache[];
     {ECGrav`NumVertexLabeledPureComplexes[3, 4, 8], ECGrav`NumVertexLabeledPureComplexes[3, 3]}),
    {72380, 2649},
    TestID -> "NumVertexLabeledPureComplexes-correct-after-clear"
];

(* :!CodeAnalysis::EndBlock:: *)

(* ---- NumPureComplexes: former name, kept as an alias ---- *)

(* The rename to NumVertexLabeledPureComplexes did not touch the argument order, so the alias
   must agree with the new name everywhere, not merely on well-formed input. *)
VerificationTest[
    Module[{grid3, grid2},
        grid3 = Flatten[Table[{p, M, n}, {p, -1, 4}, {M, -1, 6}, {n, -1, 14}], 2];
        grid2 = Flatten[Table[{p, M}, {p, -1, 4}, {M, -1, 6}], 1];
        {Length[grid3], Length[grid2],
         AllTrue[grid3, Quiet[ECGrav`NumPureComplexes @@ #] === Quiet[ECGrav`NumVertexLabeledPureComplexes @@ #] &],
         AllTrue[grid2, Quiet[ECGrav`NumPureComplexes @@ #] === Quiet[ECGrav`NumVertexLabeledPureComplexes @@ #] &],
         ECGrav`NumPureComplexes[3, 3, 7]}],
    {768, 48, True, True, 945},
    TestID -> "NumPureComplexes-alias-agrees"
];

(* ---- NumFacetLabeledPureComplexes ---- *)

(* M labelled, pairwise distinct p-subsets of an n-set covering it, counted up to permutation of
   the unlabelled vertices. Values below are the separating-tableaux counts from the author's
   Facet-labeled-count.nb, independently reproduced here by direct enumeration of exactly that
   description (all M-tuples of distinct p-subsets covering [n], canonicalised over the n!
   relabellings). Note the argument order: (purity, facet order, vertex count), matching
   NumVertexLabeledPureComplexes, so these are the notebook's sF[p,n,M] with the last two swapped. *)
VerificationTest[
    ECGrav`NumFacetLabeledPureComplexes @@@
        {{2, 3, 4}, {2, 3, 5}, {3, 3, 5}, {3, 3, 6}, {2, 4, 4}, {2, 4, 5},
         {3, 4, 6}, {3, 4, 7}, {2, 5, 5}, {3, 5, 5}, {3, 5, 6}},
    {4, 3, 7, 10, 15, 29, 154, 207, 222, 252, 2472},
    TestID -> "NumFacetLabeledPureComplexes-known-values"
];

(* In-suite independent oracle: enumerate and canonicalise, rather than trusting the recursion. *)
VerificationTest[
    Module[{brute},
        brute = Function[{p, M, n},
            Module[{subs = Subsets[Range[n], {p}], tuples, canon},
                tuples = Select[Catenate[Permutations[#, {M}] & /@ Subsets[subs, {M}]],
                    Union @@ # === Range[n] &];
                canon = Function[t, First[Sort[Table[Sort /@ (t /. Thread[Range[n] -> perm]),
                    {perm, Permutations[Range[n]]}]]]];
                Length[Union[canon /@ tuples]]]];
        (brute @@@ #) === (ECGrav`NumFacetLabeledPureComplexes @@@ #) &@
            {{2, 3, 4}, {3, 3, 5}, {2, 4, 4}, {3, 2, 6}, {1, 3, 3}}],
    True,
    TestID -> "NumFacetLabeledPureComplexes-brute-force"
];

(* Merging equal columns of an incidence tableau gives B(p,n,M) = Sum_k StirlingS2[M,k] F(p,n,k),
   tying the separating count to the count of ALL (p,n,M) tableaux. Checking that identity against
   independently brute-forced B values exercises the whole derivation, not just the endpoints. *)
VerificationTest[
    Module[{allTab},
        allTab = Function[{p, n, M},
            Module[{rows = Rest[Subsets[Range[M]]]},
                Length[Select[Subsets[Range[Length[rows] + n - 1], {n}],
                    With[{ms = # - Range[0, n - 1]},
                        AllTrue[Range[M], Function[lab,
                            Count[rows[[ms]], r_ /; MemberQ[r, lab]] === p]]] &]]]];
        AllTrue[{{2, 4, 3}, {3, 5, 3}, {2, 4, 4}, {3, 6, 3}}, Function[s,
            With[{p = s[[1]], n = s[[2]], M = s[[3]]},
                allTab[p, n, M] ===
                    Sum[StirlingS2[M, k]*ECGrav`NumFacetLabeledPureComplexes[p, k, n], {k, 1, M}]]]]],
    True,
    TestID -> "NumFacetLabeledPureComplexes-stirling-identity"
];

(* The padded companion of the identity above, and the only exercise of NumFLPCTSum's weight hook
   with #^M. With that weight the cycle-type sum counts Bt(p,M,n): tableaux with every label in
   exactly p rows, empty rows ALLOWED, columns arbitrary. The shipped path never asks for it, so
   pin it three ways -- an independent brute force drawing rows from ALL of Subsets[Range[M]], the
   empty row included; the hook itself; and the padded Stirling identity
   Bt(p,M,n) = Sum_k StirlingS2[M,k] A(p,k,n), with A the separating padded count the shipped
   table gives. Drawing the brute force from Rest[Subsets[...]] instead, as the covering test above
   does, matches none of these six cases, so the empty row really is what is being tested. *)
VerificationTest[
    Module[{paddedTab, btHook, aTable},
        paddedTab = Function[{p, M, n},
            Module[{rows = Subsets[Range[M]]},
                Length[Select[Subsets[Range[Length[rows] + n - 1], {n}],
                    With[{ms = # - Range[0, n - 1]},
                        AllTrue[Range[M], Function[lab,
                            Count[rows[[ms]], r_ /; MemberQ[r, lab]] === p]]] &]]]];
        btHook = Function[{p, M, n},
            ECGrav`Private`NumFLPCTSum[p, n, #^M &,
                ECGrav`Private`NumFLPCLongCycleTable[p, n], Table[k!, {k, 0, n}],
                Table[Count[nu, k], {nu, IntegerPartitions[p]}, {k, 1, p}]]/n!];
        aTable = Function[{p, k, n},
            ECGrav`Private`NumFLPCTFromTable[ECGrav`Private`NumFLPCWeightTable[p, n], k]/n!];
        Map[Function[s, With[{p = s[[1]], M = s[[2]], n = s[[3]]},
            {paddedTab[p, M, n], btHook[p, M, n],
             Sum[StirlingS2[M, k]*aTable[p, k, n], {k, 1, M}]}]],
            {{2, 2, 4}, {3, 2, 5}, {2, 3, 4}, {2, 3, 5}, {2, 4, 5}, {3, 3, 6}}]],
    {{3, 3, 3}, {3, 3, 3}, {12, 12, 12}, {15, 15, 15}, {107, 107, 107}, {28, 28, 28}},
    TestID -> "NumFacetLabeledPureComplexes-padded-stirling-identity"
];

(* Cost is essentially independent of M, which enters only as an exponent; this 93-digit value
   is the notebook's sF[3,10,50] and returns in milliseconds. *)
VerificationTest[
    ECGrav`NumFacetLabeledPureComplexes[3, 50, 10],
    153895449539108833097171275367657047043654150073334211607720849958357461588026327040000000000,
    TestID -> "NumFacetLabeledPureComplexes-large-M"
];

(* Zero outside p <= n <= p M, zero when there are too few distinct p-subsets to supply M facets,
   and M = 0 is the empty complex, as for NumVertexLabeledPureComplexes. *)
VerificationTest[
    ECGrav`NumFacetLabeledPureComplexes @@@
        {{3, 0, 0}, {3, 0, 5}, {3, -1, 5}, {3, 4, 2}, {3, 4, 100}, {3, 4, 3}, {-1, 3, 4}},
    {1, 0, 0, 0, 0, 0, 0},
    TestID -> "NumFacetLabeledPureComplexes-degenerate"
];

(* The two-argument form sums the three-argument one over the vertex count. It is computed as
   A(p M) from one cycle-type table, by telescoping, so this pins that identity -- p = 0 and
   M = 0 included. *)
VerificationTest[
    Table[{ECGrav`NumFacetLabeledPureComplexes[p, M],
           Total[Table[ECGrav`NumFacetLabeledPureComplexes[p, M, n], {n, 0, p*M}]]},
        {p, 0, 4}, {M, 0, 5}],
    Table[{#, #} &@Total[Table[ECGrav`NumFacetLabeledPureComplexes[p, M, n], {n, 0, p*M}]],
        {p, 0, 4}, {M, 0, 5}],
    TestID -> "NumFacetLabeledPureComplexes-2arg-equals-sum"
];

VerificationTest[
    Quiet[{ECGrav`NumFacetLabeledPureComplexes[1.5, 2],
           ECGrav`NumFacetLabeledPureComplexes[1, 2, 3, 4]}],
    {$Failed, $Failed},
    TestID -> "NumFacetLabeledPureComplexes-argerr"
];

(* ---- NumUnlabeledPureComplexes ---- *)

(* M pairwise distinct p-subsets of an n-set covering it, up to relabelling the vertices AND
   permuting the facets -- the isomorphism classes. Values below are the UNLABELED column of the
   brute-force oracle table, produced by explicitly enumerating the covering M-sets and grouping
   them into S_n orbits; the same enumeration reproduced the vertex- and facet-labeled counts in
   the two tests above, which is what ties the three together. *)
VerificationTest[
    ECGrav`NumUnlabeledPureComplexes @@@
        {{2, 2, 3}, {2, 3, 4}, {2, 3, 5}, {2, 4, 4}, {2, 4, 5}, {2, 4, 6}, {2, 5, 4},
         {2, 5, 5}, {2, 5, 6}, {2, 6, 4}, {2, 6, 5}, {2, 6, 6},
         {3, 2, 6}, {3, 3, 5}, {3, 3, 6}, {3, 4, 5}, {3, 4, 6}, {3, 4, 7},
         {4, 2, 6}, {4, 3, 6}, {1, 3, 3}, {1, 4, 4}},
    {1, 2, 1, 2, 4, 3, 1, 5, 9, 1, 5, 15, 1, 3, 3, 5, 15, 17, 1, 4, 1, 1},
    TestID -> "NumUnlabeledPureComplexes-known-values"
];

(* In-suite independent oracle: enumerate the covering M-sets and canonicalise each over the n!
   relabellings, rather than trusting the cycle-index derivation. *)
VerificationTest[
    Module[{brute},
        brute = Function[{p, M, n},
            Module[{subs = Subsets[Range[n], {p}], sets, perms},
                sets = Select[Subsets[subs, {M}], Union @@ # === Range[n] &];
                perms = Permutations[Range[n]];
                Length[Union[Table[
                    First[Sort[Table[Sort[Map[Sort[pi[[#]]] &, s]], {pi, perms}]]],
                    {s, sets}]]]]];
        (brute @@@ #) === (ECGrav`NumUnlabeledPureComplexes @@@ #) &@
            {{2, 3, 4}, {2, 4, 5}, {3, 3, 5}, {3, 4, 5}, {2, 5, 5}, {3, 2, 6}, {1, 3, 3}}],
    True,
    TestID -> "NumUnlabeledPureComplexes-brute-force"
];

(* The second oracle of UnlabeledCount.md section 8.1, and the sibling of the one above. The
   objects are X/(S_n x S_M) and that double quotient can be taken in either order: the brute
   force above takes it as (X/S_M)/S_n, forming SETS of facets and then canonicalising over the
   n! vertex relabellings, while this takes (X/S_n)/S_M. Each set is turned into its incidence
   tableau -- one row per vertex, listing the facets containing it -- which is already S_n-
   invariant because the rows are a multiset, so the only quotient left is S_M acting INSIDE the
   rows. Minimise the size-then-lex sorted tableau over all tau in S_M and count distinct values.
   Different group, and no orbit-stabiliser arithmetic at all: no automorphism group, no |Stab|,
   no |H|, no index, where the brute force above needs n! canonicalisations and the known-values
   table behind it needs n!/|Stab| and M!/|H|. *)
VerificationTest[
    Module[{oracle},
        oracle = Function[{p, M, n},
            Module[{subs = Subsets[Range[n], {p}], sets, taus, rows, canon},
                sets = Select[Subsets[subs, {M}], Union @@ # === Range[n] &];
                taus = Permutations[Range[M]];
                rows = Function[s, Table[Select[Range[M], MemberQ[s[[#]], v] &], {v, n}]];
                canon = Function[s, First[Sort[Table[
                    SortBy[Sort /@ (rows[s] /. Thread[Range[M] -> tau]), {-Length[#] &, # &}],
                    {tau, taus}]]]];
                Length[Union[canon /@ sets]]]];
        (oracle @@@ #) === (ECGrav`NumUnlabeledPureComplexes @@@ #) &@
            {{2, 3, 4}, {2, 4, 5}, {3, 3, 5}, {3, 4, 5}, {3, 3, 6}, {4, 3, 6}, {1, 3, 3}}],
    True,
    TestID -> "NumUnlabeledPureComplexes-joint-canonical-form"
];

(* Negative control for the test above: the minimisation over S_M is load-bearing, not a
   flourish. Sorting the rows once and reading off the result without ranging over tau looks
   like a canonical form and is not one -- the row order is computed lexicographically FROM the
   facet numbers, so it is not tau-equivariant, and relabelling the facets reorders the rows.
   The identity-only variant must therefore OVERCOUNT: 4 against U=2 at (2,3,4), 25 against 4 at
   (2,4,5), 34 against 5 at (3,4,5). Pinning that keeps anyone from "simplifying" the oracle
   into the broken form and still seeing it pass. See the callout in section 8.1. *)
VerificationTest[
    Module[{noTau},
        noTau = Function[{p, M, n},
            Module[{subs = Subsets[Range[n], {p}], sets, rows},
                sets = Select[Subsets[subs, {M}], Union @@ # === Range[n] &];
                rows = Function[s, Table[Select[Range[M], MemberQ[s[[#]], v] &], {v, n}]];
                Length[Union[Function[s,
                    SortBy[rows[s], {-Length[#] &, # &}]] /@ sets]]]];
        {noTau @@@ #, ECGrav`NumUnlabeledPureComplexes @@@ #} &@
            {{2, 3, 4}, {2, 4, 5}, {3, 4, 5}}],
    {{4, 25, 34}, {2, 4, 5}},
    TestID -> "NumUnlabeledPureComplexes-joint-canonical-form-tau-needed"
];

(* The third oracle, of UnlabeledCount.md section 8.2: canonical labelling of the vertex-facet
   incidence graph. Where the oracle above minimises over all M! facet relabellings, this hands
   the whole quotient to CanonicalGraph, applied to the graph ComplexAutomorphismIncidenceGraph
   builds for the automorphism-group order -- vertices and facets as nodes, with a rigid triangle
   hung off every facet node so that no isomorphism can exchange a vertex node and a facet node.
   Two complexes are then isomorphic exactly when their graphs are, so the sorted edge list of the
   canonical graph is a complete invariant, at a cost per complex that does not grow with M.
   The test pins more than the count. Per point it returns {U, #keys, #joint forms, #(key, form)
   pairs, merges}: the key and the joint canonical form above must induce the SAME partition of
   the covering M-sets -- as many pairs as keys and as forms -- and the partition must merge
   (fewer classes than sets), so a key that separated everything or merged everything cannot
   pass. The points are the oracle's above, less the single-complex (1,3,3) where nothing can
   merge, plus (2,5,6), where the block-vector signature of section 7.2 first fails. *)
VerificationTest[
    Module[{key, form, row},
        key = Function[f, Sort[Sort /@ (List @@@ EdgeList[CanonicalGraph[
            ECGrav`Private`ComplexAutomorphismIncidenceGraph[f]]])]];
        form = Function[{s, M, n, taus},
            Module[{rows = Table[Select[Range[M], MemberQ[s[[#]], v] &], {v, n}]},
                First[Sort[Table[
                    SortBy[Sort /@ (rows /. Thread[Range[M] -> tau]), {-Length[#] &, # &}],
                    {tau, taus}]]]]];
        row = Function[{p, M, n},
            Module[{sets, taus, ks, fs},
                sets = Select[Subsets[Subsets[Range[n], {p}], {M}], Union @@ # === Range[n] &];
                taus = Permutations[Range[M]];
                ks = key /@ sets;
                fs = form[#, M, n, taus] & /@ sets;
                {ECGrav`NumUnlabeledPureComplexes[p, M, n], Length[Union[ks]], Length[Union[fs]],
                    Length[Union[Transpose[{ks, fs}]]], Length[sets] > Length[Union[ks]]}]];
        row @@@ {{2, 3, 4}, {2, 4, 5}, {3, 3, 5}, {3, 4, 5}, {3, 3, 6}, {4, 3, 6}, {2, 5, 6}}],
    {{2, 2, 2, 2, True}, {4, 4, 4, 4, True}, {3, 3, 3, 3, True}, {5, 5, 5, 5, True},
     {3, 3, 3, 3, True}, {4, 4, 4, 4, True}, {9, 9, 9, 9, True}},
    TestID -> "NumUnlabeledPureComplexes-canonical-graph"
];

(* The derivation, not just its endpoints. Burnside over S_n says the class count is the average
   over sigma of the number of sigma-invariant covering M-sets; here those fixed sets are counted
   by explicit enumeration instead of through the orbit polynomial Product (1+z^d)^n_d and the
   isolated-vertex differencing, so a wrong orbit-size count would show up even where the totals
   happen to agree. *)
VerificationTest[
    Module[{burnside},
        burnside = Function[{p, M, n},
            Module[{subs = Subsets[Range[n], {p}], sets, perms, act},
                sets = Select[Subsets[subs, {M}], Union @@ # === Range[n] &];
                perms = Permutations[Range[n]];
                act = Function[{s, pi}, Sort[Map[Sort[pi[[#]]] &, s]]];
                Total[Table[Count[sets, s_ /; act[s, pi] === s], {pi, perms}]]/n!]];
        (burnside @@@ #) === (ECGrav`NumUnlabeledPureComplexes @@@ #) &@
            {{2, 3, 4}, {2, 4, 5}, {3, 3, 5}, {3, 4, 5}, {2, 5, 5}}],
    True,
    TestID -> "NumUnlabeledPureComplexes-burnside-identity"
];

(* The Newton recurrence that produces |Fix(sigma)|, pinned at its own level rather than only
   through the totals. For every cycle type of S_n it must agree with a direct count of the
   M-element sets of p-subsets that a permutation of that type leaves invariant. This is the
   level the totals are averaged from, and a wrong l(k) there still yields plausible-looking
   totals, so it is checked separately. The first returned value is the number of (case, cycle
   type) pairs actually compared, so the test cannot pass by comparing nothing. *)
VerificationTest[
    Module[{permOfType, bruteFix, cases, pairs = 0},
        permOfType = Function[lambda,
            Module[{off = 0, res = {}},
                Do[res = Join[res, RotateLeft[Range[off + 1, off + k]]]; off += k, {k, lambda}];
                res]];
        bruteFix = Function[{lambda, p, M},
            Module[{n = Total[lambda], pi, subs},
                pi = permOfType[lambda];
                subs = Subsets[Range[n], {p}];
                Count[Subsets[subs, {M}], s_ /; Sort[Map[Sort[pi[[#]]] &, s]] === s]]];
        cases = Select[Flatten[Table[{p, M, n}, {p, 1, 3}, {M, 0, 4}, {n, 1, 6}], 2],
            Binomial[Binomial[#[[3]], #[[1]]], #[[2]]] <= 6000 &];
        {Length[cases],
         AllTrue[cases, Function[c,
            With[{p = c[[1]], M = c[[2]], n = c[[3]]},
                AllTrue[IntegerPartitions[n], Function[lambda,
                    pairs++;
                    ECGrav`Private`NumULPCFixSets[Tally[lambda], p, M] ===
                        bruteFix[lambda, p, M]]]]]],
         pairs}],
    {90, True, 435},
    TestID -> "NumUnlabeledPureComplexes-fix-recurrence"
];

(* External cross-check at p = 2, where these are the unlabelled graphs on n nodes with no
   isolated vertex. Unlabelled graphs on n nodes number 1, 1, 2, 4, 11, 34, 156, 1044, and every
   such graph is one with no isolated vertex on j <= n nodes, so differencing that sequence gives
   the no-isolated-vertex counts -- which must be the sum over M of the count here. This is an
   oracle from outside the package entirely. *)
VerificationTest[
    Module[{gAll = {1, 1, 2, 4, 11, 34, 156, 1044}},
        Table[Total[Table[ECGrav`NumUnlabeledPureComplexes[2, M, n], {M, 0, Binomial[n, 2]}]],
            {n, 0, 7}] ===
        Table[gAll[[n + 1]] - If[n >= 1, gAll[[n]], 0], {n, 0, 7}]],
    True,
    TestID -> "NumUnlabeledPureComplexes-unlabeled-graphs"
];

(* Each isomorphism class carries at least one vertex-labeled and at least one facet-labeled
   complex, and distinct classes carry disjoint sets of them, so the unlabeled count can never
   exceed either. Cheap, and it catches a count that is right on the table but wrong off it. *)
VerificationTest[
    Module[{grid = Flatten[Table[{p, M, n}, {p, 1, 4}, {M, 0, 6}, {n, 0, 10}], 2]},
        {Count[grid, s_ /; (ECGrav`NumUnlabeledPureComplexes @@ s) > 0],
         AllTrue[grid, ECGrav`NumUnlabeledPureComplexes @@ # <=
             Min[ECGrav`NumVertexLabeledPureComplexes @@ #,
                 ECGrav`NumFacetLabeledPureComplexes @@ #] &]}],
    {93, True},
    TestID -> "NumUnlabeledPureComplexes-dominated-by-labelled"
];

(* Same degenerate conventions as the two labelled counts, which is checked here by comparing
   against them rather than by restating the values. n = 100 is in the list on purpose: the
   guards have to reject it before the cycle-type sum is entered, since reaching
   IntegerPartitions[100] would not return. *)
VerificationTest[
    Module[{deg = {{3, 0, 0}, {3, 0, 5}, {3, -1, 5}, {3, 4, 2}, {3, 4, 100}, {3, 4, 3},
                   {-1, 3, 4}, {0, 1, 0}, {0, 1, 1}, {0, 2, 0}, {0, 0, 0}, {2, 1, 2},
                   {2, 3, -1}, {2, 1, 3}}},
        {ECGrav`NumUnlabeledPureComplexes @@@ deg,
         AllTrue[deg, ECGrav`NumUnlabeledPureComplexes @@ # ===
             ECGrav`NumFacetLabeledPureComplexes @@ # ===
             ECGrav`NumVertexLabeledPureComplexes @@ # &]}],
    {{1, 0, 0, 0, 0, 0, 0, 1, 0, 0, 1, 1, 0, 0}, True},
    TestID -> "NumUnlabeledPureComplexes-degenerate"
];

(* The two-argument form telescopes the differencing instead of summing, so this checks the
   telescoping as well as the convention. *)
VerificationTest[
    Table[{ECGrav`NumUnlabeledPureComplexes[p, M],
           Total[Table[ECGrav`NumUnlabeledPureComplexes[p, M, n], {n, 0, p*M}]]},
        {p, 1, 3}, {M, 0, 5}],
    Table[{#, #} &@Total[Table[ECGrav`NumUnlabeledPureComplexes[p, M, n], {n, 0, p*M}]],
        {p, 1, 3}, {M, 0, 5}],
    TestID -> "NumUnlabeledPureComplexes-2arg-equals-sum"
];

(* The memoised cycle-type sums go behind the shared cache, so clearing must reclaim them and
   leave the values unchanged. *)
VerificationTest[
    Module[{before = ECGrav`NumUnlabeledPureComplexes[3, 6, 12], reclaimed},
        reclaimed = ECGrav`Private`NumPCClearCache[];
        {before, reclaimed > 0, ECGrav`NumUnlabeledPureComplexes[3, 6, 12] === before}],
    {241, True, True},
    TestID -> "NumUnlabeledPureComplexes-clear-cache"
];

VerificationTest[
    Quiet[{ECGrav`NumUnlabeledPureComplexes[1.5, 2],
           ECGrav`NumUnlabeledPureComplexes[1, 2, 3, 4]}],
    {$Failed, $Failed},
    TestID -> "NumUnlabeledPureComplexes-argerr"
];

VerificationTest[ECGrav`RankComb[{0, 1, 2}, 5], 0, TestID -> "RankComb-first"];
VerificationTest[
    ECGrav`UnrankComb[ECGrav`RankComb[{0, 1, 2}, 5], 5, 3],
    {0, 1, 2},
    TestID -> "RankComb-UnrankComb-roundtrip"
];

(* ---------- Isomorphism / automorphism ---------- *)

VerificationTest[
    ECGrav`IsomorphicSimplicialComplexQ[{{1, 2, 3}, {3, 5, 6}, {3, 5, 7}}, {{4, 9, 10}}],
    False,
    TestID -> "IsomorphicSimplicialComplexQ-different"
];
VerificationTest[ECGrav`SimplicialComplexAutomorphismGroupOrder[fst1], 8,  TestID -> "AutomorphismOrder-fst1"];
VerificationTest[ECGrav`SimplicialComplexAutomorphismGroupOrder[fst2], 24, TestID -> "AutomorphismOrder-fst2"];

(* ---------- Purity / connectivity observables ---------- *)

VerificationTest[ECGrav`RmsPurity[fst1], 0, TestID -> "RmsPurity-pure-is-0"];
(* fst1 is connected -- {2,4,7} shares vertex 2 with {1,2,3} and vertex 4 with
   {4,5,6} -- so all 7 vertices lie in one component. This test used to pass the
   facet list directly and got 1 by coincidence: fst1 is 3x3, so it was read as a
   weighted adjacency matrix that happened also to be connected. It now goes
   through the 1-skeleton, which is what the quantity is defined on. *)
VerificationTest[ECGrav`FractionInLargestComponent[ECGrav`GraphFromCliques[fst1]], 1,
    TestID -> "FractionInLargestComponent-fst1"];
VerificationTest[ECGrav`FacetDeg[fst1, 2], 2, TestID -> "FacetDeg-fst1"];
VerificationTest[ECGrav`HyperDeg[fst1, {2, 4}], 1, TestID -> "HyperDeg-fst1-edge"];
VerificationTest[ECGrav`Branchedness[octaG], 0, TestID -> "Branchedness-octahedron-graph"];

(* Facet-list input must match the clique-graph form and must not leak a Null
   into the result (regression for the AdjacencyGraph-misinterpretation bug). *)
VerificationTest[
    ECGrav`Branchedness[octahedron],
    ECGrav`Branchedness[octaG],
    TestID -> "Branchedness-octahedron-facetlist-matches-graph"
];
VerificationTest[FreeQ[ECGrav`Branchedness[fst1], Null], True, TestID -> "Branchedness-facetlist-no-Null-leak"];
VerificationTest[ECGrav`Branchedness[fst1], 0, TestID -> "Branchedness-fst1-facetlist"];
(* Adjacency-matrix input must still route to the graph computation. *)
VerificationTest[ECGrav`Branchedness[K4], 0, TestID -> "Branchedness-K4-adjacency-matrix"];

(* ---------- Spheres, balls, links, stars ---------- *)

VerificationTest[
    Sort[VertexList[ECGrav`Sph[octaG, 1]]],
    {2, 3, 4, 5},
    TestID -> "Sph-octahedron-vertex1"
];
VerificationTest[
    Sort[Sort /@ ECGrav`Lnk[octahedron, {1}]],
    {{2, 3}, {2, 4}, {3, 5}, {4, 5}},
    TestID -> "Lnk-octahedron-vertex1"
];

(* ---------- Dimensions, holes, f-vector, volume ---------- *)

VerificationTest[ECGrav`AvgKDim[octaG], 2, TestID -> "AvgKDim-octahedron"];
VerificationTest[ECGrav`CountHoles[octaG], {1, 0, 1}, TestID -> "CountHoles-octahedron-Betti-S2"];
VerificationTest[ECGrav`FVector[octahedron], {6, 12, 8}, TestID -> "FVector-octahedron"];
VerificationTest[ECGrav`GVolume[octaG, 1, 1], 4, TestID -> "GVolume-octahedron"];
VerificationTest[ECGrav`Deg[K4, 1], 3, TestID -> "Deg-K4-vertex1"];
VerificationTest[ECGrav`AvgDeg[CompleteGraph[4]], 3, TestID -> "AvgDeg-K4"];

(* ---------- Geometric predicates on surfaces (independent oracles) ---------- *)

VerificationTest[
    ECGrav`OrientableCombinatorialManifoldQ /@ surfaces,
    {False, False, False, False, True, True, True},
    TestID -> "OrientableCombinatorialManifoldQ-surfaces"
];
VerificationTest[
    ECGrav`CombinatorialManifoldQ /@ {tetrahedron, octahedron, torus},
    {True, True, True},
    TestID -> "CombinatorialManifoldQ-surfaces"
];
VerificationTest[ECGrav`CombinatorialSphereQ[tetrahedron], True, TestID -> "CombinatorialSphereQ-tetrahedron"];
VerificationTest[ECGrav`CombinatorialSphereQ[octahedron], True, TestID -> "CombinatorialSphereQ-octahedron"];

(* CombinatorialSphereQ tests genuine sphere-ness: of the seven surfaces, only the two
   2-spheres (tetrahedron, octahedron) qualify. The closed non-spheres (Klein bottle,
   projective plane, torus) and the two bounded Mobius strips are all False. This is the
   regression for the old CombinatorialSphereQ[torus] == True bug (the old code tested
   closed-manifold-ness, now split out into ClosedCombinatorialManifoldQ below). *)
VerificationTest[
    ECGrav`CombinatorialSphereQ /@ surfaces,
    {False, False, False, False, False, True, True},
    TestID -> "CombinatorialSphereQ-surfaces"
];
VerificationTest[ECGrav`CombinatorialSphereQ[torus], False, TestID -> "CombinatorialSphereQ-torus-not-sphere"];

(* ClosedCombinatorialManifoldQ tests combinatorial-manifold-without-boundary-ness (the
   behaviour the old CombinatorialSphereQ actually implemented): the five closed surfaces
   are True; the two Mobius strips, which have boundary, are False. *)
VerificationTest[
    ECGrav`ClosedCombinatorialManifoldQ /@ surfaces,
    {False, False, True, True, True, True, True},
    TestID -> "ClosedCombinatorialManifoldQ-surfaces"
];
VerificationTest[ECGrav`ClosedCombinatorialManifoldQ[torus], True, TestID -> "ClosedCombinatorialManifoldQ-torus-is-closed-manifold"];
VerificationTest[ECGrav`ClosedCombinatorialManifoldQ[{{1, 2, 3}}], False, TestID -> "ClosedCombinatorialManifoldQ-single-simplex-has-boundary"];

VerificationTest[ECGrav`DSphereQ[octaG], True, TestID -> "DSphereQ-octahedron"];

(* DSphereQ now tests genuine sphere-ness of the graph's clique complex: the octahedron graph
   is a 2-sphere (True), but the torus graph's clique complex is a closed manifold that is not
   a sphere, so it is False. ClosedDGraphQ is the closed-combinatorial-manifold test the old
   DSphereQ actually implemented (torus -> True). A K4 is a solid tetrahedron (a 3-ball), which
   has boundary, so ClosedDGraphQ is False for it (whereas DGraphQ, allowing boundary, is True). *)
VerificationTest[ECGrav`DSphereQ[torusG], False, TestID -> "DSphereQ-torus-not-sphere"];
VerificationTest[ECGrav`ClosedDGraphQ[octaG], True, TestID -> "ClosedDGraphQ-octahedron-sphere"];
VerificationTest[ECGrav`ClosedDGraphQ[torusG], True, TestID -> "ClosedDGraphQ-torus-is-closed-manifold"];
VerificationTest[ECGrav`ClosedDGraphQ[tetraG], False, TestID -> "ClosedDGraphQ-K4-has-boundary"];

VerificationTest[ECGrav`DGraphQ[tetraG], True, TestID -> "DGraphQ-tetrahedron"];

(* ---------- Random complex generators (structural invariants) ---------- *)

(* Each generator must return a well-formed pure simplicial complex of the requested shape,
   whatever the random draw. Seeded only so a failure reproduces; the assertions themselves
   are seed-independent structural invariants.
   NB: the three uniform samplers used to be kept out of the suite on the grounds that a first
   call in a fresh kernel cost about 30 s of parallel distribution. That cost was the bug: their
   ParallelTable branches distributed only ECGrav`Private`, so the subkernels could not evaluate
   NumVertexLabeledPureComplexes and the whole draw came back unevaluated. With that fixed, a first parallel
   call is 0.12 s once TestPrelude has launched the kernels and the serial path costs nothing
   special, so all three are covered here. *)

(* ---- RandomVertexLabeledPureSimplicialComplex ---- *)

(* A sample is q distinct sorted p-subsets whose union is exactly [n]. {2,6,4} is included
   because it is the degenerate end: six edges on four vertices is the whole of K4, so every
   facet after the fourth brings no new vertex and goes through the repeat-rejection branch. *)
VerificationTest[
    Module[{specs}, SeedRandom[310];
        specs = {{2, 3, 4}, {3, 4, 8}, {2, 5, 7}, {4, 3, 9}, {1, 5, 5}, {2, 6, 4}};
        AllTrue[specs, Function[sp,
            Module[{p = sp[[1]], q = sp[[2]], n = sp[[3]], s},
                s = ECGrav`RandomVertexLabeledPureSimplicialComplex[sp, 300];
                Length[s] === 300 && AllTrue[s, Function[c,
                    Length[c] === q && Length[DeleteDuplicates[c]] === q &&
                    AllTrue[c, Function[f, Length[f] === p && f === Sort[f]]] &&
                    Union @@ c === Range[n]]]]]]],
    True,
    TestID -> "RandomVertexLabeledPureSimplicialComplex-structure"
];

(* The parallel threshold is private -- it tunes an implementation detail, not the mathematics --
   so the two tests that pin a branch have to name it. Deliberate, hence the suppression, scoped
   so a genuine private-context slip elsewhere still shows up. *)
(* :!CodeAnalysis::BeginBlock:: *)
(* :!CodeAnalysis::Disable::PrivateContextSymbol:: *)

(* Above ECGrav`Private`$RandomComplexParallelThreshold the draw goes to ParallelTable. That
   branch used to distribute only ECGrav`Private`, so the subkernels had no NumVertexLabeledPureComplexes,
   the composition weights never evaluated, and every sample came back as facet lists with
   unevaluated RandomSample[...] expressions inside -- silently, and only above the threshold.
   The threshold is forced low here so this keeps exercising the parallel path whatever the
   shipped default becomes, and $KernelCount is asserted so that a kernel-less environment
   fails loudly instead of quietly running the serial path and passing for the wrong reason. *)
VerificationTest[
    Block[{ECGrav`Private`$RandomComplexParallelThreshold = 100},
        Module[{s}, SeedRandom[311];
            s = ECGrav`RandomVertexLabeledPureSimplicialComplex[{3, 2, 6}, 3000];
            {$KernelCount > 0, Length[s], AllTrue[s, Function[c,
                Length[c] === 2 && Length[DeleteDuplicates[c]] === 2 &&
                AllTrue[c, Function[f, Length[f] === 3 && AllTrue[f, IntegerQ]]] &&
                Union @@ c === Range[6]]]}]],
    {True, 3000, True},
    TestID -> "RandomVertexLabeledPureSimplicialComplex-parallel-branch"
];

(* The generator is meant to be UNIFORM over vertex-labeled pure complexes -- that is what the
   NumVertexLabeledPureComplexes-weighted composition draw buys. Enumerate the 16 complexes at p=2,q=3,n=4
   and chi-square the sample against uniform. BlockRandom keeps the seeding from disturbing the
   rest of the suite; the threshold is loose, so this fails only on a genuinely wrong
   distribution, and Total[counts] guards against a keying slip making it vacuous. Pinned to the
   serial path: 6400 samples is over the parallel threshold, and parallel draws split the random
   stream by kernel count, which would make the outcome differ from machine to machine rather
   than being fixed by the seed. The parallel branch's distribution is checked out of suite. *)
VerificationTest[
    BlockRandom[SeedRandom[312];
      Block[{ECGrav`Private`$RandomComplexParallelThreshold = Infinity},
        Module[{space, sample, counts, chi2},
            space = Sort /@ Select[Subsets[Subsets[Range[4], {2}], {3}],
                Union @@ # === Range[4] &];
            sample = ECGrav`RandomVertexLabeledPureSimplicialComplex[{2, 3, 4}, 6400];
            counts = Lookup[Counts[Sort /@ sample], space, 0];
            chi2 = Total[(counts - 400)^2]/400.;
            {Length[space], Total[counts],
             SurvivalFunction[ChiSquareDistribution[Length[space] - 1], chi2] > 0.001}]]],
    {16, 6400, True},
    TestID -> "RandomVertexLabeledPureSimplicialComplex-uniform"
];

(* :!CodeAnalysis::EndBlock:: *)

(* ---- the two rejection samplers built on top of it ---- *)

(* Both draw from RandomPureComplexFacets and accept with a weight that re-targets the
   distribution, so their output must still be well-formed complexes of the requested shape. *)
VerificationTest[
    Module[{gens, specs}, SeedRandom[320];
        gens = {ECGrav`RandomUniformUnlabeledPureSimplicialComplex,
                ECGrav`RandomUniformFacetLabeledPureSimplicialComplex};
        specs = {{2, 3, 4}, {2, 4, 5}, {3, 3, 5}};
        AllTrue[Tuples[{gens, specs}], Function[gs,
            Module[{g = gs[[1]], sp = gs[[2]], p, q, n, s},
                {p, q, n} = sp;
                s = g[sp, 20];
                Length[s] === 20 && AllTrue[s, Function[c,
                    Length[c] === q && Length[DeleteDuplicates[c]] === q &&
                    AllTrue[c, Function[f, Length[f] === p && f === Sort[f]]] &&
                    Union @@ c === Range[n]]]]]]],
    True,
    TestID -> "RandomUniformSamplers-structure"
];

(* Above numSamples = 20 both switch to ParallelTable. Both used to distribute only
   ECGrav`Private`, leaving the subkernels without NumVertexLabeledPureComplexes, so 100% of samples came
   back as facet lists holding unevaluated RandomSample[...] -- and unlike the vertex-labeled
   generator, whose threshold was 10^4, these fired at 21 samples. $KernelCount is asserted so a
   kernel-less environment fails loudly rather than passing on the serial path. *)
(* :!CodeAnalysis::BeginBlock:: *)
(* :!CodeAnalysis::Disable::PrivateContextSymbol:: *)
(* Both thresholds must be lowered, not just one: since 1.6.0 the unlabeled generator reads its
   own $RandomUnlabeledParallelThreshold (500, measured -- its memo tables are rebuilt per
   subkernel, so parallel pays much later than for the facet-labeled one). Forcing only the
   facet-labeled threshold would leave the unlabeled sampler on the serial path at 25 samples and
   this test would quietly stop exercising the branch it names. *)
VerificationTest[
    Block[{ECGrav`Private`$RandomFacetLabeledParallelThreshold = 10,
           ECGrav`Private`$RandomUnlabeledParallelThreshold = 10},
        Module[{u, f}, SeedRandom[321];
            u = ECGrav`RandomUniformUnlabeledPureSimplicialComplex[{2, 3, 4}, 25];
            f = ECGrav`RandomUniformFacetLabeledPureSimplicialComplex[{2, 3, 4}, 25];
            {$KernelCount > 0,
             AllTrue[Join[u, f], Function[c,
                Length[c] === 3 && Length[DeleteDuplicates[c]] === 3 &&
                AllTrue[c, Function[e, Length[e] === 2 && AllTrue[e, IntegerQ]]] &&
                Union @@ c === Range[4]]]}]],
    {True, True},
    TestID -> "RandomUniformSamplers-parallel-branch"
];
(* :!CodeAnalysis::EndBlock:: *)

(* The point of the unlabeled sampler is uniformity over ISOMORPHISM classes, not over labeled
   complexes. At p=2,q=3,n=4 there are 16 labeled complexes but only two classes -- the path,
   with 12 labellings, and the star, with 4 -- so a uniform labeled draw would split them 75/25,
   and it takes the automorphism structure to bring them to 50/50. Drawn 20 at a time to stay on
   the serial branch, which keeps the seed reproducible. 400 samples is deliberately modest: the
   failure this guards against lands at 75/25 and gives chi-square about 100 on one degree of
   freedom, so it is caught with room to spare while keeping the draw fast. *)
VerificationTest[
    BlockRandom[SeedRandom[322];
        Module[{canon, sample, counts, chi2},
            canon = Function[c, First[Sort[Table[Sort[Sort /@ (c /. Thread[Range[4] -> perm])],
                {perm, Permutations[Range[4]]}]]]];
            sample = Join @@ Table[
                ECGrav`RandomUniformUnlabeledPureSimplicialComplex[{2, 3, 4}, 20], {20}];
            counts = Lookup[Counts[canon /@ sample],
                {{{1, 2}, {1, 3}, {1, 4}}, {{1, 2}, {1, 3}, {2, 4}}}, 0];
            chi2 = Total[(counts - 200)^2]/200.;
            {Total[counts], SurvivalFunction[ChiSquareDistribution[1], chi2] > 0.001}]],
    {400, True},
    TestID -> "RandomUniformUnlabeledPureSimplicialComplex-uniform-over-classes"
];

(* ---- RandomUniformUnlabeledPureSimplicialComplex: Burnside pair sampling ---- *)

(* :!CodeAnalysis::BeginBlock:: *)
(* :!CodeAnalysis::Disable::PrivateContextSymbol:: *)

(* The identity the whole scheme rests on: the step-1 cycle-type weights must sum to
   n! NumUnlabeledPureComplexes[p,M,n] EXACTLY. A wrong cycle-type weight still emits
   perfectly plausible complexes -- the distribution is simply not uniform -- so the failure
   would be silent in any test that only inspects output. Check the identity itself. *)
VerificationTest[
    AllTrue[Flatten[Table[{p, M, n}, {p, 1, 3}, {M, 1, 5}, {n, 1, 8}], 2], Function[s,
        Total[ECGrav`Private`RandULPCTypeWeights[s[[1]], s[[2]], s[[3]]][[2]]] ===
            s[[3]]!*ECGrav`NumUnlabeledPureComplexes @@ s]],
    True,
    TestID -> "RandomUniformUnlabeledPureSimplicialComplex-weight-identity"
];

(* Step 3 draws the size profile -- how many orbits of each size the set uses -- from its own
   marginal. Those marginals must sum back to the per-cycle-type covering count, or the profile
   is drawn from the wrong distribution while every sample still looks valid. *)
VerificationTest[
    AllTrue[Flatten[Table[{p, M, n}, {p, 1, 3}, {M, 1, 4}, {n, 1, 6}], 2], Function[s,
        AllTrue[IntegerPartitions[s[[3]]], Function[lam,
            Total[ECGrav`Private`RandULPCCCov[lam, s[[1]], s[[2]], #] & /@
                  ECGrav`Private`RandULPCProfiles[lam, s[[1]], s[[2]]]] ===
            ECGrav`Private`RandULPCFixCov[lam, s[[1]], s[[2]]]]]]],
    True,
    TestID -> "RandomUniformUnlabeledPureSimplicialComplex-profile-marginals"
];

(* At the identity cycle type the covering sets a permutation fixes ARE the vertex-labeled
   complexes, which pins the covering count against a function computed a completely different
   way. *)
VerificationTest[
    AllTrue[Flatten[Table[{p, M, n}, {p, 1, 3}, {M, 1, 5}, {n, 1, 7}], 2], Function[s,
        ECGrav`Private`RandULPCFixCov[ConstantArray[1, s[[3]]], s[[1]], s[[2]]] ===
            ECGrav`NumVertexLabeledPureComplexes @@ s]],
    True,
    TestID -> "RandomUniformUnlabeledPureSimplicialComplex-fixcov-at-identity"
];

(* Step 4 groups candidate orbits on (size, lengths of the uncovered cycles they meet) and keeps
   that key as a packed code per orbit, updated in place as cycles are covered rather than
   recomputed. The codes must decode to the length multiset of supp(O) intersect uncovered after
   any covering sequence, or the draw weighs groups with the wrong completion counts and still
   emits valid-looking complexes. Checked over every cycle type with n <= 7. *)
VerificationTest[
    AllTrue[Flatten[Table[{p, lam}, {p, 1, 3}, {n, 1, 7}, {lam, IntegerPartitions[n]}], 2],
        Function[pl, Module[
            {p = pl[[1]], lam = pl[[2]], orbs, dArr, codes, cycRadix, containing, lens, uncov,
             decode, ok},
            orbs = ECGrav`Private`RandULPCOrbits[lam, p];
            {dArr, codes, cycRadix, containing} = ECGrav`Private`RandULPCOrbitTable[lam, p];
            lens = Sort[DeleteDuplicates[lam]];
            uncov = ConstantArray[True, Length[lam]];
            decode = Function[i, Reverse[IntegerDigits[codes[[i]], p + 1, Length[lens]]]];
            ok = dArr === orbs[[All, 1]];
            Do[
                ok = ok && AllTrue[Range[Length[orbs]], Function[i,
                    decode[i] === (Count[lam[[Select[orbs[[i, 2]], uncov[[#]] &]]], #] & /@ lens)]];
                If[uncov[[c]],
                    uncov[[c]] = False;
                    codes[[containing[[c]]]] -= cycRadix[[c]]]
            , {c, RotateLeft[Range[Length[lam]], Quotient[Length[lam], 2]]}];
            ok]]],
    True,
    TestID -> "RandULPCOrbitTable-codes-track-uncovered"
];

(* RandULPCOrbits collects each orbit by walking sigma from the first unseen subset, and stops when
   the walk returns there. Every orbit must be that walk -- consecutive members related by sigma,
   closing up -- the orbits must partition the p-subsets, and each must start at its earliest
   subset with the orbits in that order: RandULPCOrbitTable and every seeded run read this order.
   Checked over every cycle type with n <= 8. *)
VerificationTest[
    AllTrue[Flatten[Table[{p, lam}, {p, 1, 4}, {n, 1, 8}, {lam, IntegerPartitions[n]}], 2],
        Function[pl, Module[
            {p = pl[[1]], lam = pl[[2]], orbs, pi, cyc, subs, idx, step},
            orbs = ECGrav`Private`RandULPCOrbits[lam, p];
            pi = Catenate[MapThread[RotateLeft[Range[#1 + 1, #1 + #2]] &,
                {Most[Accumulate[Prepend[lam, 0]]], lam}]];
            cyc = Catenate[MapIndexed[ConstantArray[First[#2], #1] &, lam]];
            subs = Subsets[Range[Total[lam]], {p}];
            idx = First /@ PositionIndex[subs];
            step = Sort[pi[[#]]] &;
            Sort[Catenate[orbs[[All, 3]]]] === subs &&
            AllTrue[orbs, Function[o,
                o[[1]] === Length[o[[3]]] &&
                o[[2]] === Union[cyc[[o[[3, 1]]]]] &&
                step /@ o[[3]] === RotateLeft[o[[3]]] &&
                idx[o[[3, 1]]] === Min[idx /@ o[[3]]]]] &&
            OrderedQ[idx /@ orbs[[All, 3, 1]]]]]],
    True,
    TestID -> "RandULPCOrbits-walks-partition-subsets"
];

(* The draw is exact because the completion counts satisfy, at every partial selection,
   Sum over unchosen orbits O of K(state after O) = (orbits still to pick) x K(state) -- each
   completion is counted once per choice of its next orbit. Checked orbit by orbit, from each
   orbit's own support, along random draws over every cycle type and profile of several sets.
   A draw takes exactly Sum_d a_d steps whatever it picks, so the step count is fixed: 191. *)
VerificationTest[
    BlockRandom[SeedRandom[4242];
        Module[{bad = 0, steps = 0},
            Do[Module[{p = s[[1]], M = s[[2]], n = s[[3]]},
                Do[Do[Module[{orbs, lens, mv, uv, uncov, sizes, aVec, sIdx, alpha, used, kAfter,
                        K, ws, cand, pick},
                    orbs = ECGrav`Private`RandULPCOrbits[lam, p];
                    lens = Sort[DeleteDuplicates[lam]];
                    mv = Count[lam, #] & /@ lens; uv = mv;
                    uncov = ConstantArray[True, Length[lam]];
                    sizes = Sort[Keys[a]]; aVec = a /@ sizes;
                    sIdx = Association[Thread[sizes -> Range[Length[sizes]]]];
                    alpha = 0*aVec; used = {};
                    K = ECGrav`Private`RandULPCComps[p, sizes, aVec, #1, lens, mv, #2] &;
                    kAfter = Function[i, If[!KeyExistsQ[sIdx, orbs[[i, 1]]] ||
                            alpha[[sIdx[orbs[[i, 1]]]]] >= a[orbs[[i, 1]]], 0,
                        K[MapAt[# + 1 &, alpha, sIdx[orbs[[i, 1]]]],
                          uv - (Count[lam[[Select[orbs[[i, 2]], uncov[[#]] &]]], #] & /@ lens)]]];
                    Do[
                        cand = Complement[Range[Length[orbs]], used];
                        ws = kAfter /@ cand;
                        steps++;
                        If[Total[ws] =!= (Total[aVec] - j + 1)*K[alpha, uv], bad++];
                        pick = RandomChoice[ws -> cand];
                        AppendTo[used, pick];
                        alpha = MapAt[# + 1 &, alpha, sIdx[orbs[[pick, 1]]]];
                        Do[uncov[[c]] = False; uv[[First[FirstPosition[lens, lam[[c]]]]]] -= 1,
                            {c, Select[orbs[[pick, 2]], uncov[[#]] &]}]
                    , {j, Total[aVec]}]],
                    {a, Select[ECGrav`Private`RandULPCProfiles[lam, p, M],
                        ECGrav`Private`RandULPCCCov[lam, p, M, #] > 0 &]}],
                {lam, Select[IntegerPartitions[n], ECGrav`Private`RandULPCFixCov[#, p, M] > 0 &]}]],
            {s, {{2, 3, 4}, {2, 4, 5}, {3, 4, 6}, {2, 6, 6}, {3, 3, 5}, {2, 5, 8}}}];
            {bad, steps}]],
    {0, 191},
    TestID -> "RandomUniformUnlabeledPureSimplicialComplex-step-identity"
];
(* :!CodeAnalysis::EndBlock:: *)

(* Every sample must be M pairwise distinct p-subsets covering [n] -- including at n = p M,
   where the facets must nearly partition the vertex set. That regime is the reason covering is
   imposed during the draw rather than by rejecting afterwards: rejection's expected trial count
   is A(p,M,n)/U(p,M,n), which is 11 at {2,4,8} and 66 at {3,4,12} and keeps climbing. *)
VerificationTest[
    BlockRandom[SeedRandom[9091];
        Module[{ok, sets},
            ok = Function[{p, M, n, s},
                Length[s] === M && Length[Union[s]] === M && Union @@ s === Range[n] &&
                AllTrue[s, Length[#] === p &]];
            sets = {{2, 3, 4}, {3, 4, 6}, {2, 6, 6}, {4, 3, 6}, {2, 5, 8}, {3, 4, 10},
                    {2, 4, 8}, {3, 4, 12}, {2, 6, 10}};
            {Length[sets],
             AllTrue[sets, Function[s,
                AllTrue[ECGrav`RandomUniformUnlabeledPureSimplicialComplex[s, 30],
                    ok[s[[1]], s[[2]], s[[3]], #] &]]]}]],
    {9, True},
    TestID -> "RandomUniformUnlabeledPureSimplicialComplex-valid-samples"
];

(* Uniformity over the enumerated isomorphism classes, at a size where a non-uniform draw would
   show. Drawn in one call on the serial branch so the seed is reproducible. *)
VerificationTest[
    BlockRandom[SeedRandom[5150];
        Module[{p = 3, M = 4, n = 6, canon, cls, counts, chi2, k = 900},
            canon = Function[c, First[Sort[Table[Sort[Sort /@ (c /. Thread[Range[n] -> perm])],
                {perm, Permutations[Range[n]]}]]]];
            cls = Union[canon /@ Select[Subsets[Subsets[Range[n], {p}], {M}],
                Union @@ # === Range[n] &]];
            counts = Lookup[Counts[canon /@
                ECGrav`RandomUniformUnlabeledPureSimplicialComplex[{p, M, n}, k]], cls, 0];
            chi2 = Total[(counts - k/Length[cls])^2]/(k/Length[cls]);
            {Length[cls], Total[counts], FreeQ[counts, 0],
             SurvivalFunction[ChiSquareDistribution[Length[cls] - 1], chi2] > 0.001}]],
    {15, 900, True, True},
    TestID -> "RandomUniformUnlabeledPureSimplicialComplex-uniform-15-classes"
];

(* With the vertex count free it must be drawn from NumUnlabeledPureComplexes, not from the
   vertex-labeled counts -- that was the old body's bug, papered over by rejection. *)
VerificationTest[
    BlockRandom[SeedRandom[6161];
        Module[{p = 2, M = 4, k = 1500, ns, want, got},
            ns = Length[Union @@ #] & /@
                ECGrav`RandomUniformUnlabeledPureSimplicialComplex[{p, M}, k];
            want = N[#/Total[#]] &@
                Table[ECGrav`NumUnlabeledPureComplexes[p, M, n], {n, p, p*M}];
            got = N[Table[Count[ns, n], {n, p, p*M}]/k];
            Max[Abs[want - got]] < 0.05]],
    True,
    TestID -> "RandomUniformUnlabeledPureSimplicialComplex-vertex-count-marginal"
];

(* RandomUniformFacetLabeledPureSimplicialComplex no longer rejects. It samples a fixed pair
   (sigma, x) of the S_n action instead: every orbit contributes exactly n! such pairs whatever
   its size, so dropping sigma leaves the orbit uniform. The whole scheme rests on the Burnside
   weights summing to n! NumFacetLabeledPureComplexes[p,M,n] -- if the cycle-type weights were
   wrong the draw would still look plausible, so check the identity itself, exactly, rather than
   only its consequences. *)
(* :!CodeAnalysis::BeginBlock:: *)
(* :!CodeAnalysis::Disable::PrivateContextSymbol:: *)
VerificationTest[
    AllTrue[{{2, 3, 4}, {2, 3, 5}, {3, 3, 5}, {2, 4, 4}, {2, 4, 5}, {3, 3, 6},
             {2, 4, 6}, {3, 4, 7}, {3, 4, 9}, {2, 5, 8}}, Function[s,
        With[{p = s[[1]], M = s[[2]], n = s[[3]]},
            Total[ECGrav`Private`RandFLPCTypeWeights[p, M, n][[3]]] ===
                n!*ECGrav`NumFacetLabeledPureComplexes[p, M, n]]]],
    True,
    TestID -> "RandomUniformFacetLabeled-burnside-weights"
];

(* The draw groups candidates by completion key instead of weighing them one at a time, which
   rests on two pieces of bookkeeping in RandFLPCCandTable: the packed table must list exactly
   the admissible facets, and the codes -- updated in place as blocks are covered rather than
   recomputed -- must still decode to nu(S intersect uncovered), so that nu(uncovered) minus the
   decoded key is nu(uncovered \ S), however many facets have been laid down.
   Get either wrong and the sampler still returns perfectly plausible complexes, drawn from the
   wrong distribution, so check the two identities against the definitions they replace over
   every cycle type that can occur. *)
VerificationTest[
    AllTrue[Flatten[Table[{p, t}, {p, 2, 4}, {n, 2, 11}, {t, IntegerPartitions[n, All, Range[p]]}], 2],
        Function[pt, Module[
            {p = pt[[1]], sizes = pt[[2]], nb, cands, codes, radix, containing, uncov, nuUncov, ok, S},
            nb = Length[sizes];
            {cands, codes, radix, containing} = ECGrav`Private`RandFLPCCandTable[sizes, p];
            ok = Sort[cands] === Sort[Select[Subsets[Range[nb], {1, p}], Total[sizes[[#]]] == p &]];
            uncov = ConstantArray[1, nb];
            nuUncov = Count[sizes, #] & /@ Range[p];
            Do[
                ok = ok && AllTrue[Range[Length[cands]], Function[i,
                    nuUncov - Reverse[IntegerDigits[codes[[i]], p + 1, p]] ===
                        (Count[sizes[[Complement[Flatten[Position[uncov, 1]], cands[[i]]]]], #] & /@ Range[p])]];
                S = cands[[Mod[step, Length[cands], 1]]];
                Do[uncov[[b]] = 0; nuUncov[[sizes[[b]]]] -= 1;
                   codes[[containing[[b]]]] -= radix[[sizes[[b]]]], {b, Pick[S, uncov[[S]], 1]}]
            , {step, 1, Min[6, Length[cands]]}];
            ok]]],
    True,
    TestID -> "RandFLPCCandTable-keys-track-uncovered"
];

(* Uniformity over the facet-labeled classes, the property the sampler exists to have. Enumerate
   the classes by canonicalising over the n! relabellings and chi-square the draw. Pinned to the
   serial branch so the seed fixes the outcome; the parallel branch splits the stream by kernel
   count, which would vary by machine. *)
VerificationTest[
    BlockRandom[SeedRandom[330];
      Block[{ECGrav`Private`$RandomFacetLabeledParallelThreshold = Infinity},
        Module[{p = 3, M = 3, n = 5, numClasses, canon, smp, counts, chi2},
            numClasses = ECGrav`NumFacetLabeledPureComplexes[p, M, n];
            canon = Function[c, First[Sort[Table[Sort /@ (c /. Thread[Range[n] -> perm]),
                {perm, Permutations[Range[n]]}]]]];
            smp = ECGrav`RandomUniformFacetLabeledPureSimplicialComplex[{p, M, n}, 1400];
            counts = Lookup[Counts[canon /@ smp], Union[canon /@ smp], 0];
            chi2 = Total[(counts - 1400/numClasses)^2]/(1400/numClasses);
            {numClasses, Length[counts], Total[counts],
             SurvivalFunction[ChiSquareDistribution[numClasses - 1], N[chi2]] > 0.001}]]],
    {7, 7, 1400, True},
    TestID -> "RandomUniformFacetLabeled-uniform-over-classes"
];

(* With the vertex count free, it is now drawn from NumFacetLabeledPureComplexes directly rather
   than from the vertex-labeled counts with rejection repairing the difference, so the marginal
   must follow those counts. *)
VerificationTest[
    BlockRandom[SeedRandom[331];
      Block[{ECGrav`Private`$RandomFacetLabeledParallelThreshold = Infinity},
        Module[{p = 2, M = 4, smp, ns, support, expected, obs, chi2},
            support = Select[Range[p, p*M], ECGrav`NumFacetLabeledPureComplexes[p, M, #] > 0 &];
            smp = ECGrav`RandomUniformFacetLabeledPureSimplicialComplex[{p, M}, 4000];
            ns = Max[Max /@ #] & /@ smp;
            obs = Lookup[Counts[ns], support, 0];
            expected = N[4000*#/Total[#]] &@ (ECGrav`NumFacetLabeledPureComplexes[p, M, #] & /@ support);
            chi2 = Total[(obs - expected)^2/expected];
            {Total[obs],
             SurvivalFunction[ChiSquareDistribution[Length[support] - 1], N[chi2]] > 0.001}]]],
    {4000, True},
    TestID -> "RandomUniformFacetLabeled-vertex-count-marginal"
];

(* The free-n weights come from the counter's row form, memoised. They must equal the scalar
   counts entry by entry, zeros below Min{n : Binomial[n,p] >= M} included, and
   NumPCClearCache must reach the memo. *)
VerificationTest[
    Module[{rows},
        ECGrav`Private`NumPCClearCache[];
        rows = Table[
            ECGrav`Private`RandFLPCVertexWeights[p, M] ===
              Table[ECGrav`NumFacetLabeledPureComplexes[p, M, n], {n, p, p*M}],
            {p, 1, 4}, {M, 1, 6}];
        {Union[Flatten[rows]],
         Take[ECGrav`Private`RandFLPCVertexWeights[3, 5], 2],
         Length[DownValues[ECGrav`Private`RandFLPCVertexWeights]] > 1,
         ECGrav`Private`NumPCClearCache[] > 0,
         Length[DownValues[ECGrav`Private`RandFLPCVertexWeights]]}],
    {{True}, {0, 0}, True, True, 1},
    TestID -> "RandomUniformFacetLabeled-vertex-weights-row"
];
(* :!CodeAnalysis::EndBlock:: *)

(* Same empty-sample-space guards as the vertex-labeled generator. *)
VerificationTest[
    Quiet[Join[
        ECGrav`RandomUniformUnlabeledPureSimplicialComplex[#, 2] & /@
            {{3, 4, 100}, {2, 3, 7}, {3, 4, 3}, {0, 3, 4}, {0, 3}},
        ECGrav`RandomUniformFacetLabeledPureSimplicialComplex[#, 2] & /@
            {{3, 4, 100}, {2, 3, 7}, {3, 4, 3}, {0, 3, 4}, {3, 0}},
        {ECGrav`RandomUniformUnlabeledPureSimplicialComplex[{2, 3, 4}, -1],
         ECGrav`RandomUniformFacetLabeledPureSimplicialComplex[{2, 3, 4}, -1]}]],
    ConstantArray[$Failed, 12],
    TestID -> "RandomUniformSamplers-empty-space"
];

(* An empty sample space must fail loudly. Every composition weight carries a
   NumVertexLabeledPureComplexes factor, so on an empty space they are all zero and the draw cannot proceed;
   the old code let that unevaluated result flow on and returned malformed "complexes". *)
VerificationTest[
    Quiet[ECGrav`RandomVertexLabeledPureSimplicialComplex[#, 2] & /@
        {{3, 4, 100}, {2, 3, 7}, {3, 4, 3}, {3, 4, 2}, {3, 4, 0}, {3, 4, -3},
         {0, 3, 4}, {3, 0, 5}, {3, -2, 5}, {0, 3}, {3, 0}}],
    ConstantArray[$Failed, 11],
    TestID -> "RandomVertexLabeledPureSimplicialComplex-empty-space"
];

(* The one-complex overloads must propagate that $Failed rather than First[] into it. *)
VerificationTest[
    Quiet[{ECGrav`RandomVertexLabeledPureSimplicialComplex[{2, 4, 3}],
           ECGrav`RandomVertexLabeledPureSimplicialComplex[{0, 3}],
           ECGrav`RandomVertexLabeledPureSimplicialComplex[{2, 3, 4}, -5],
           ECGrav`RandomVertexLabeledPureSimplicialComplex[{2, 3, 4}, 0]}],
    {$Failed, $Failed, $Failed, {}},
    TestID -> "RandomVertexLabeledPureSimplicialComplex-degenerate-args"
];

(* Compositions are always feasible: each prefix of j facets covering v_j vertices must have
   Binomial[v_j,p] >= j distinct p-subsets to draw from. The generator used to re-draw the whole
   composition while this failed; that loop was dead, because a k is only ever drawn with
   positive weight and a positive weight already implies the condition. This pins that down. *)
VerificationTest[
    Module[{s, comps}, SeedRandom[313];
        s = ECGrav`RandomVertexLabeledPureSimplicialComplex[{2, 6, 8}, 500];
        comps = Function[c, Module[{seen = {}},
            Table[With[{k = Length[Complement[f, seen]]}, seen = Union[seen, f]; k], {f, c}]]] /@ s;
        AllTrue[comps, Function[cp,
            Total[cp] === 8 && AllTrue[Range[2, 6], Binomial[Total[Take[cp, #]], 2] >= # &]]]],
    True,
    TestID -> "RandomVertexLabeledPureSimplicialComplex-composition-feasible"
];

VerificationTest[
    Module[{c}, SeedRandom[301];
        c = ECGrav`RandomFacetLabeledPureSimplicialComplex[{3, 4}];
        {ECGrav`PureComplexQ[c], Length[c], AllTrue[c, Length[#] == 3 &]}],
    {True, 4, True},
    TestID -> "RandomFacetLabeledPureSimplicialComplex-shape"
];

(* RandomUnlabeledPseudoManifold returns {complex, pastingSites}; its complex (part 1) is pure. *)
VerificationTest[
    Module[{r}, SeedRandom[304];
        r = ECGrav`RandomUnlabeledPseudoManifold[{3, 4}];
        {ECGrav`PureComplexQ[r[[1]]], Length[r[[1]]]}],
    {True, 4},
    TestID -> "RandomUnlabeledPseudoManifold-shape"
];

(* One MCMC sweep returns an association describing the current complex / weight / energy. *)
VerificationTest[
    Module[{r}, SeedRandom[305];
        r = ECGrav`RandomPureSimplicialComplexMCMCSweep[
            ECGrav`RandomFacetLabeledPureSimplicialComplex[{3, 4}], 0, 5];
        {Head[r], KeyExistsQ[r, "complex"], ECGrav`PureComplexQ[r["complex"]]}],
    {Association, True, True},
    TestID -> "RandomPureSimplicialComplexMCMCSweep-smoke"
];

(* The free-vertex chain must be able to leave both ends of the vertex count. At p = 5, M = 20
   the fewest-vertices complex, 20 of the 21 facets on 7 vertices, is where equilibriation starts
   one of its own replicas. The sweep's first move drew each new facet uniformly from all p M
   labels, and took 198125 sweeps on average to leave it under the unlabeled weighting, so the
   driver could not equilibrate at this size; it took 717024 to leave M disjoint facets. The
   present move leaves either in less than a sweep, for every labeling. *)
VerificationTest[
    Module[{dense = Most[Subsets[Range[7], {5}]], disjoint = Partition[Range[100], 5], nAfter},
        nAfter[c_, lab_] := Length[Union @@
            ECGrav`RandomPureSimplicialComplexMCMCSweep[c, lab, 5]["complex"]];
        SeedRandom[306];
        {Length[dense], Length[Union @@ dense],
         Table[nAfter[dense, lab] > 7, {lab, 0, 2}],
         Table[nAfter[disjoint, lab] < 100, {lab, 0, 2}]}],
    {20, 7, {True, True, True}, {True, True, True}},
    TestID -> "RandomPureSimplicialComplexMCMCSweep-leaves-the-extreme-starts"
];

(* The move is not symmetric, so its acceptance carries a Hastings factor. A chain that lost the
   factor would still run, still return pure complexes and still equilibriate, on the wrong
   distribution, and no other test here would notice. So compare the mean vertex count with the
   exact counts, for every labeling. The tolerance is at least five standard errors; without the
   factor the means are off by 1.2, 0.8 and 1.8. *)
VerificationTest[
    Module[{ns = Range[4, 8], counts, sweeps = {1500, 1500, 1000}, meanN},
        counts = {ECGrav`NumVertexLabeledPureComplexes, ECGrav`NumFacetLabeledPureComplexes,
            ECGrav`NumUnlabeledPureComplexes};
        meanN[lab_] := Module[{r = <|"complex" -> {{1, 2}, {2, 3}, {3, 4}, {4, 5}}|>},
            N[Mean[Table[
                r = ECGrav`RandomPureSimplicialComplexMCMCSweep[r["complex"], lab, 1];
                r["vertexCount"], {sweeps[[lab + 1]]}]]]];
        SeedRandom[307];
        Table[With[{c = counts[[lab + 1]][2, 4, #] & /@ ns},
            Abs[meanN[lab] - N[c . ns/Total[c]]] < 0.3], {lab, 0, 2}]],
    {True, True, True},
    TestID -> "RandomPureSimplicialComplexMCMCSweep-mean-vertex-count-matches-exact-counts"
];

(* With one facet there is nothing else to propose, and the complex must come back as it is. The
   sweep used to search for a second facet on the same p labels and never returned. *)
VerificationTest[
    TimeConstrained[
        ECGrav`RandomPureSimplicialComplexMCMCSweep[{{1, 2, 3}}, #, 2]["complex"], 30] & /@
            {0, 1, 2},
    {{{1, 2, 3}}, {{1, 2, 3}}, {{1, 2, 3}}},
    TestID -> "RandomPureSimplicialComplexMCMCSweep-one-facet-returns"
];

(* ---- the MCMC driver's two stages: equilibriation and correlation time ---- *)

(* Unlike the graph MC drivers, these two are fully serial -- no ParallelTable anywhere in
   their six definitions -- so two runs under the same SeedRandom agree exactly and values
   can be pinned rather than only checked for internal consistency.

   Both stages Print a diagnostic plot, so the calls are wrapped in Block[{Print = Null &}]
   except where the plot itself is the thing under test. Note that this does NOT suppress
   PrintTemporary, which both use for progress; those vanish on their own. *)

(* Equilibriation reports where it stopped and whether it got there. outWinLength = 400 and
   inWinLength = 30, so a converged run reports eqlT = numsweeps - 370; small systems pass the
   criterion at the very first check, the sweep after the 400-long window fills, which pins
   eqlT to 31. The chain must also have moved off the seed. *)
VerificationTest[
    Module[{r}, SeedRandom[401];
        r = Block[{Print = Null &},
            ECGrav`RandomPureSimplicialComplexMCMCEquilibriate[mcmcSeed24, 0]];
        {Keys[r], r["converged"], r["eqlT"],
         ECGrav`PureComplexQ[r["state"]["complex"]],
         Sort[Length /@ r["state"]["complex"]],
         SubsetQ[Range[8], Union @@ r["state"]["complex"]],
         r["state"]["vertexCount"] === Length[Union @@ r["state"]["complex"]],
         r["state"]["complex"] =!= Sort[Sort /@ mcmcSeed24]}],
    {{"eqlT", "converged", "state"}, True, 101, True, {2, 2, 2, 2}, True, True, True},
    TestID -> "RandomPureSimplicialComplexMCMCEquilibriate-converges"
];

(* ... and still emits its energy-vs-sweep diagnostic plot. The eqlT is 101, convergence at
   the first check; it was 201 under this seed until the high-vertex replica started from a
   linear chain of facets instead of M disjoint facets, which changes the seeded trajectory. *)
VerificationTest[
    Module[{n, res}, SeedRandom[406];
        {n, res} = emittedGraphicsAndResult[
            ECGrav`RandomPureSimplicialComplexMCMCEquilibriate[mcmcSeed24, 1]];
        {n >= 1, res["converged"], res["eqlT"]}],
    {True, True, 101},
    TestID -> "RandomPureSimplicialComplexMCMCEquilibriate-emits-plot"
];

(* Exhausting the sweep budget must be reported, not silently returned as a number that a
   successful run could also have produced. A budget below the 400-sweep comparison window
   never reaches the convergence criterion, so this failure is deterministic rather than a
   race with the chain. The reported eqlT is the honest lower bound
   maxNumSweeps - outWinLength + inWinLength, clamped to stay positive; 100 sweeps exercises
   the clamp and 380 the unclamped branch. ::noconv must carry the budget it was given, the
   observable that agreed least well, and the eqlT it is about to return. *)
VerificationTest[
    Module[{r, msgs},
        msgs = messageArguments["RandomPureSimplicialComplexMCMCEquilibriate::noconv",
            Quiet@Block[{ECGrav`$ECGravMaxEquilibriationSweeps = 100}, SeedRandom[407];
                r = Block[{Print = Null &},
                    ECGrav`RandomPureSimplicialComplexMCMCEquilibriate[mcmcSeed24, 0]]]];
        {r["eqlT"], r["converged"], Length[msgs], msgs[[1, {1, 2, 5}]]}],
    {1, False, 1, {100, "the monitored observables", 1}},
    TestID -> "RandomPureSimplicialComplexMCMCEquilibriate-budget-exhausted-clamped"
];

VerificationTest[
    Module[{r, msgs},
        msgs = messageArguments["RandomPureSimplicialComplexMCMCEquilibriate::noconv",
            Quiet@Block[{ECGrav`$ECGravMaxEquilibriationSweeps = 380}, SeedRandom[408];
                r = Block[{Print = Null &},
                    ECGrav`RandomPureSimplicialComplexMCMCEquilibriate[mcmcSeed24, 0]]]];
        {r["eqlT"], r["converged"], Length[msgs], msgs[[1, {1, 5}]]}],
    {80, False, 1, {380, 80}},
    TestID -> "RandomPureSimplicialComplexMCMCEquilibriate-budget-exhausted-lower-bound"
];

(* Negative control for the two tests above: a converged run must NOT issue ::noconv. Both
   of those run under Quiet, where MUnit's own unexpected-message check cannot see anything,
   so without this they would pass just as well against a function that always reported
   failure -- and against a messageArguments that never returned an empty list. *)
VerificationTest[
    (SeedRandom[401];
     messageArguments["RandomPureSimplicialComplexMCMCEquilibriate::noconv",
        Quiet@Block[{Print = Null &},
            ECGrav`RandomPureSimplicialComplexMCMCEquilibriate[mcmcSeed24, 0]]]),
    {},
    TestID -> "RandomPureSimplicialComplexMCMCEquilibriate-converged-run-is-quiet"
];

(* The three-argument overload runs a different chain: it permutes vertices between two
   facets, so the support never moves. The returned complex must therefore still cover
   exactly the seed's vertex set, and the tracked observable is the edge count rather than
   the vertex count. *)
VerificationTest[
    Module[{r}, SeedRandom[409];
        r = Block[{Print = Null &},
            ECGrav`RandomPureSimplicialComplexMCMCEquilibriate[mcmcSeed34, True, 1]];
        {r["converged"], r["eqlT"], Keys[r["state"]],
         Union @@ r["state"]["complex"],
         ECGrav`PureComplexQ[r["state"]["complex"]],
         Sort[Length /@ r["state"]["complex"]],
         r["state"]["edgeCount"] ===
            Length[Union @@ (Subsets[#, {2}] & /@ r["state"]["complex"])],
         r["state"]["complex"] =!= Sort[Sort /@ mcmcSeed34]}],
    {True, 101, {"complex", "edgeCount", "weight", "energy"}, Range[7], True, {3, 3, 3, 3},
     True, True},
    TestID -> "RandomPureSimplicialComplexMCMCEquilibriate-fixed-vertex-support"
];

(* Two scalars are watched, not one, and a scalar that never varied gets no vote. The
   fixed-vertex chain at labelingChoise 0 gives every state weight 1, so the energy is
   identically 0 on every track: before, that left the test reading nothing at all and
   falling through to a metastability escape that reported convergence at the first check
   for any input, however far from mixed. Here the edge count still moves, so there is a
   real test, and nothing is reported as missing.

   The 30-vertex seed is the case where there genuinely is no signal: that chain permutes
   vertices between two facets, so ten disjoint triangles stay ten disjoint triangles for
   ever and BOTH scalars are frozen by construction. It still returns converged -- a chain
   whose observables never move is stationary in them -- but it now says so rather than
   passing the silence off as evidence. *)
VerificationTest[
    Module[{frozen, informed, rFrozen, rInformed},
        frozen = messageArguments["RandomPureSimplicialComplexMCMCEquilibriate::nosignal",
            Quiet@Block[{Print = Null &}, SeedRandom[9];
                rFrozen = ECGrav`RandomPureSimplicialComplexMCMCEquilibriate[
                    Partition[Range[30], 3], True, 0]]];
        informed = messageArguments["RandomPureSimplicialComplexMCMCEquilibriate::nosignal",
            Quiet@Block[{Print = Null &}, SeedRandom[11];
                rInformed = ECGrav`RandomPureSimplicialComplexMCMCEquilibriate[
                    mcmcSeed34, True, 0]]];
        {frozen, rFrozen["converged"], informed, rInformed["converged"],
         ECGrav`PureComplexQ[rInformed["state"]["complex"]]}],
    {{{{"the energy", "the edge count"}, 101}}, True, {}, True, True},
    TestID -> "RandomPureSimplicialComplexMCMCEquilibriate-reports-when-nothing-varied"
];

(* HoldNumberOfVerticesFixed -> False hands straight over to the two-argument overload, so
   under the same seed the two calls agree exactly, down to the free-vertex chain's
   "vertexCount" key. *)
VerificationTest[
    Module[{a, b}, SeedRandom[403];
        a = Block[{Print = Null &},
            ECGrav`RandomPureSimplicialComplexMCMCEquilibriate[mcmcSeed24, False, 1]];
        SeedRandom[403];
        b = Block[{Print = Null &},
            ECGrav`RandomPureSimplicialComplexMCMCEquilibriate[mcmcSeed24, 1]];
        {a === b, Keys[a["state"]]}],
    {True, {"complex", "vertexCount", "weight", "energy"}},
    TestID -> "RandomPureSimplicialComplexMCMCEquilibriate-free-vertex-delegates"
];

(* The correlation time echoes back the equilibriation time it was handed and reports one
   value per measured observable: the energy, the vertex (or edge) count, and each supplied
   operator. corrT is the maximum of those, and every one of them is floored at 2. *)
VerificationTest[
    Module[{r}, SeedRandom[506];
        r = Quiet@Block[{Print = Null &},
            ECGrav`RandomPureSimplicialComplexMCMCCorrelationTime[mcmcSeed24, 12,
                {Function[c, Total[Flatten[c]]], Function[c, Max[Flatten[c]]]}, 2]];
        {Keys[r], r["eqlT"], Length[r["corrTValues"]],
         AllTrue[r["corrTValues"], IntegerQ[#] && # >= 2 &],
         r["corrT"] === Max[r["corrTValues"]],
         r["corrTMeasured"],
         ECGrav`PureComplexQ[r["state"]["complex"]], Length[r["state"]["complex"]]}],
    {{"eqlT", "corrT", "corrTValues", "corrTMeasured", "state"}, 12, 4, True, True, True,
     True, 4},
    TestID -> "RandomPureSimplicialComplexMCMCCorrelationTime-shape"
];

(* corrTMeasured separates the two ways corrT can be 2: computed from an autocorrelation
   integral that really did come out at or below the floor, versus never computed at all. The
   number alone cannot tell them apart, which is what this flag exists to fix -- the same
   problem, and the same remedy, as the "converged" key on the equilibriators.

   Three cases, one run each. A normal run measures it. A run with one constant operator still
   measures it -- corrT is the max over the observables that DO fluctuate, and the energy here
   always does, so a single stuck operator must not flip the flag. And a run too short to have
   any lag range -- eqlT 2 gives numsweeps 10, so lastLag is 0 and no term ever enters the
   integral -- leaves corrT at the default with nothing frozen at all. That last case is the
   one no message reports, so the flag is its only signal.

   The all-frozen case cannot be built here: this chain moves by construction, so the energy
   never freezes. It is covered on the graph side, where a low-temperature run genuinely locks
   up (GraphComputeCorrelationTime-corrTMeasured in Tests/MCSims.wlt). *)
VerificationTest[
    Module[{normal, oneStuck, tooShort},
        SeedRandom[512];
        normal = Quiet@Block[{Print = Null &},
            ECGrav`RandomPureSimplicialComplexMCMCCorrelationTime[mcmcSeed24, 31,
                {Function[c, Total[Flatten[c]]]}, 1]];
        SeedRandom[513];
        oneStuck = Quiet@Block[{Print = Null &},
            ECGrav`RandomPureSimplicialComplexMCMCCorrelationTime[mcmcSeed24, 31,
                {Function[c, 7.5]}, 1]];
        SeedRandom[514];
        tooShort = Quiet@Block[{Print = Null &},
            ECGrav`RandomPureSimplicialComplexMCMCCorrelationTime[mcmcSeed24, 2,
                {Function[c, Total[Flatten[c]]]}, 1]];
        {normal["corrTMeasured"],
         oneStuck["corrTMeasured"],
         tooShort["corrTMeasured"],
         (* all three report corrT as an ordinary integer, so the flag carries information the
            number does not *)
         AllTrue[{normal, oneStuck, tooShort}, IntegerQ[#["corrT"]] &],
         tooShort["corrT"]}],
    {True, True, False, True, 2},
    TestID -> "RandomPureSimplicialComplexMCMCCorrelationTime-corrTMeasured"
];

(* Differential test of the reported correlation times against an independent
   implementation of the documented integration rule (mcmcCorrT in the prelude).

   The driver measures its own observables internally, so the test recovers them: one of the
   supplied operators records the complex it is handed, which is exactly the post-sweep
   complex the driver measures in the same iteration, and the energy and vertex count are
   deterministic functions of that complex. The second operator is a sweep counter -- a
   monotone ramp whose autocorrelation never turns over, which is what forces the lag loop
   to run to its end instead of stopping after a handful of terms. Without it every value
   sits on the floor of 2 and the comparison is nearly vacuous, which is the failure mode
   this test was rebuilt to avoid: turnedOver below records that both branches of the
   integral -- terminating on a non-positive term, and running out of lags -- were taken.

   Vacuity guard: the same oracle on shuffled series, whose autocorrelation is destroyed,
   must give a different answer, so the agreement is not an artifact of every observable
   defaulting to 2. *)
VerificationTest[
    Module[{recorded = {}, sweepNo = 0, r, numsweeps, rows, oracle, shuffled},
        SeedRandom[504];
        r = Quiet@Block[{Print = Null &},
            ECGrav`RandomPureSimplicialComplexMCMCCorrelationTime[mcmcSeed24, 31,
                {Function[c, AppendTo[recorded, c]; Total[Flatten[c]]],
                 Function[c, ++sweepNo]}, 1]];
        numsweeps = Length[recorded];
        (* the driver's four observable series, rebuilt from the recorded complexes; the
           energy is -Log of the facet-labeled weight, written exactly as the sweep writes
           it so the reconstruction is bit-for-bit rather than merely close *)
        rows = {-Log[(1.0/Binomial[8, Length[Union @@ #]])*
                    ECGrav`PureComplexFacetStabilizerGroupOrder[#]*(4!/Length[Union @@ #]!)] & /@ recorded,
                Length[Union @@ #] & /@ recorded,
                Total[Flatten[#]] & /@ recorded,
                Range[numsweeps]};
        oracle = mcmcCorrT[#, numsweeps - 10] & /@ rows;
        SeedRandom[9];
        shuffled = mcmcCorrT[RandomSample[#], numsweeps - 10][[1]] & /@ rows;
        {numsweeps, Last[recorded] === r["state"]["complex"],
         r["corrTValues"] === oracle[[All, 1]],
         r["corrT"] === Max[oracle[[All, 1]]],
         oracle[[All, 2]],                       (* turnover reached on each series? *)
         Max[r["corrTValues"]] > 2,              (* the lag loop went past the floor *)
         shuffled =!= oracle[[All, 1]]}],
    {155, True, True, True, {True, True, True, False}, True, True},
    TestID -> "RandomPureSimplicialComplexMCMCCorrelationTime-integration-rule"
];

(* The same differential test on a short run, which is where the end of the lag range stops
   being a rounding error and starts setting the answer.

   The integral runs to lastLag = numsweeps - 10, and for a ramp the normalized
   autocorrelation at lag t is ((N-t)/N)^2, so over 310 sweeps the last ten lags are worth
   about 0.02 in total and no plausible change to the lag budget can move Ceiling -- the test
   above cannot see one. Over 20 sweeps those same ten lags are half the integral. At this
   length the linear counter reports 7 where a budget of numsweeps - 20 would report 2, and
   the quadratic counter reports 6 where dropping the one-lag-short convention would report 7
   -- which is the only place either convention is visible in the output at all.

   The run is 5*eqlT at the default multiplier, so eqlT -> 4 is what asks for those 20
   sweeps. Do not lower it further:
   lastLag is numsweeps - 10, so eqlT 2 leaves no lag range at all and every value collapses
   to the floor.

   Both counters are synthetic on purpose: a real observable turns over within a handful of
   lags and never reaches the end of the range, so it cannot probe it. *)
VerificationTest[
    Module[{recorded = {}, sweepNo = 0, sweepNoSq = 0, r, numsweeps, rows, oracle},
        SeedRandom[508];
        r = Quiet@Block[{Print = Null &},
            ECGrav`RandomPureSimplicialComplexMCMCCorrelationTime[mcmcSeed24, 4,
                {Function[c, AppendTo[recorded, c]; Total[Flatten[c]]],
                 Function[c, ++sweepNo], Function[c, (++sweepNoSq)^2]}, 1]];
        numsweeps = Length[recorded];
        rows = {-Log[(1.0/Binomial[8, Length[Union @@ #]])*
                    ECGrav`PureComplexFacetStabilizerGroupOrder[#]*(4!/Length[Union @@ #]!)] & /@ recorded,
                Length[Union @@ #] & /@ recorded,
                Total[Flatten[#]] & /@ recorded,
                Range[numsweeps],
                Range[numsweeps]^2};
        oracle = mcmcCorrT[#, numsweeps - 10] & /@ rows;
        {numsweeps,
         AllTrue[rows, Length[DeleteDuplicates[#]] > 1 &],  (* nothing excluded as stuck *)
         r["corrTValues"],
         r["corrTValues"] === oracle[[All, 1]],
         r["corrT"] === Max[oracle[[All, 1]]],
         oracle[[All, 2]]}],
    {20, True, {2, 2, 2, 7, 6}, True, True, {True, True, True, False, False}},
    TestID -> "RandomPureSimplicialComplexMCMCCorrelationTime-short-run-lag-range"
];

(* Same differential test on the fixed-vertex overload, whose second observable is the edge
   count and whose chain must hold the support at the seed's vertex set for every one of the
   sweeps it measures. p = 3 here because for p = 2 the facets are the edges, so the edge
   count would be pinned at M and the observable would never fluctuate. *)
VerificationTest[
    Module[{recorded = {}, sweepNo = 0, r, numsweeps, rows, oracle, shuffled},
        SeedRandom[505];
        r = Quiet@Block[{Print = Null &},
            ECGrav`RandomPureSimplicialComplexMCMCCorrelationTime[mcmcSeed34, True, 31,
                {Function[c, AppendTo[recorded, c]; Total[Flatten[c]]],
                 Function[c, ++sweepNo]}, 1]];
        numsweeps = Length[recorded];
        rows = {-Log[ECGrav`PureComplexFacetStabilizerGroupOrder[#]*(1.0*(4!)/(7!))] & /@ recorded,
                Length[Union @@ (Subsets[#, {2}] & /@ #)] & /@ recorded,
                Total[Flatten[#]] & /@ recorded,
                Range[numsweeps]};
        oracle = mcmcCorrT[#, numsweeps - 10] & /@ rows;
        SeedRandom[9];
        shuffled = mcmcCorrT[RandomSample[#], numsweeps - 10][[1]] & /@ rows;
        {AllTrue[recorded, Union @@ # === Range[7] &],
         r["state"]["edgeCount"] ===
            Length[Union @@ (Subsets[#, {2}] & /@ r["state"]["complex"])],
         Length[DeleteDuplicates[rows[[2]]]] > 1,   (* the edge count really did fluctuate *)
         r["corrTValues"] === oracle[[All, 1]],
         r["corrT"] === Max[oracle[[All, 1]]],
         oracle[[All, 2]],
         shuffled =!= oracle[[All, 1]]}],
    {True, True, True, True, True, {True, True, True, False}, True},
    TestID -> "RandomPureSimplicialComplexMCMCCorrelationTime-fixed-vertex-integration-rule"
];

(* The measurement run is no longer set by the equilibriation time alone. Those measure
   different things -- how long the chain took to forget where it started, against how long it
   takes to forget where it was a sweep ago -- and only the second governs how long you have to
   watch. Deriving the run from eqlT made it scale with something it has no reason to scale
   with: widening the equilibriation comparison window added a constant to eqlT and multiplied
   this run by three to ten with it. It is now the smaller of
   $ECGravCorrelationRunMultiplier*eqlT and $ECGravMaxCorrelationSweeps -- the multiplier
   defaulting to the 5 this test pins -- and the recording operator counts the sweeps directly.

   The last leg is the honest half of a cap: a run that turns out to be short for what it found
   -- fewer than the 20 correlation times it takes to resolve one -- says so. The sweep counter
   never decorrelates, so at eqlT 4 it reports 7 over a 20-sweep run and the message fires. *)
VerificationTest[
    Module[{sweepsFor, shortRun, n = 0},
        sweepsFor[eqlT_, cap_] := Module[{rec = {}},
            Block[{ECGrav`$ECGravMaxCorrelationSweeps = cap},
                Quiet@Block[{Print = Null &}, SeedRandom[801];
                    ECGrav`RandomPureSimplicialComplexMCMCCorrelationTime[mcmcSeed24, eqlT,
                        {Function[c, AppendTo[rec, c]; Total[Flatten[c]]]}, 1]]];
            Length[rec]];
        shortRun = messageArguments[
            "RandomPureSimplicialComplexMCMCCorrelationTime::shortrun",
            Quiet@Block[{Print = Null &}, SeedRandom[508];
                ECGrav`RandomPureSimplicialComplexMCMCCorrelationTime[mcmcSeed24, 4,
                    {Function[c, Total[Flatten[c]]], Function[c, ++n]}, 1]]];
        {sweepsFor[31, 1000],    (* below the cap: still 5*eqlT *)
         sweepsFor[500, 1000],   (* above it: capped, not 2500 *)
         sweepsFor[500, 200],    (* and the cap is what does it *)
         shortRun}],
    {155, 1000, 200, {{7, 20, 5, 1000}}},
    TestID -> "RandomPureSimplicialComplexMCMCCorrelationTime-run-length-is-capped"
];

(* The multiplier half of the same pair, on the complex side. Its own body, not a delegation to
   the graph one, so it gets its own counts rather than being assumed equivalent.

   The last leg is the one that catches a stale literal: the multiple appears TWICE in each
   routine -- once setting the run, once as slot 3 of ::shortrun -- and the two have to move
   together or the message misreports the very setting it is telling the user to raise. At
   multiplier 10 and eqlT 4 the run is 40 sweeps, and the message has to say 10. *)
VerificationTest[
    Module[{sweepsFor, shortRun, n = 0},
        sweepsFor[mult_, eqlT_, cap_] := Module[{rec = {}},
            Block[{ECGrav`$ECGravCorrelationRunMultiplier = mult,
                   ECGrav`$ECGravMaxCorrelationSweeps = cap},
                Quiet@Block[{Print = Null &}, SeedRandom[801];
                    ECGrav`RandomPureSimplicialComplexMCMCCorrelationTime[mcmcSeed24, eqlT,
                        {Function[c, AppendTo[rec, c]; Total[Flatten[c]]]}, 1]]];
            Length[rec]];
        shortRun = Block[{ECGrav`$ECGravCorrelationRunMultiplier = 10},
            messageArguments["RandomPureSimplicialComplexMCMCCorrelationTime::shortrun",
                Quiet@Block[{Print = Null &}, SeedRandom[508];
                    ECGrav`RandomPureSimplicialComplexMCMCCorrelationTime[mcmcSeed24, 4,
                        {Function[c, Total[Flatten[c]]], Function[c, ++n]}, 1]]]];
        {sweepsFor[5, 31, 1000],    (* the former literal, unmoved *)
         sweepsFor[12, 31, 1000],   (* raised *)
         sweepsFor[3, 31, 1000],    (* lowered *)
         sweepsFor[2.5, 31, 1000],  (* fractional: Ceiling[77.5] *)
         sweepsFor[12, 31, 60],     (* the cap still wins where it is the smaller *)
         shortRun}],
    {155, 372, 93, 78, 60, {{14, 40, 10, 1000}}},
    TestID -> "RandomPureSimplicialComplexMCMCCorrelationTime-run-length-multiplier"
];

(* As with the equilibriator, False delegates to the shorter overload. *)
VerificationTest[
    Module[{a, b}, SeedRandom[507];
        a = Quiet@Block[{Print = Null &},
            ECGrav`RandomPureSimplicialComplexMCMCCorrelationTime[mcmcSeed24, False, 12,
                {Function[c, Total[Flatten[c]]]}, 1]];
        SeedRandom[507];
        b = Quiet@Block[{Print = Null &},
            ECGrav`RandomPureSimplicialComplexMCMCCorrelationTime[mcmcSeed24, 12,
                {Function[c, Total[Flatten[c]]]}, 1]];
        {a === b, Keys[a["state"]]}],
    {True, {"complex", "vertexCount", "weight", "energy"}},
    TestID -> "RandomPureSimplicialComplexMCMCCorrelationTime-free-vertex-delegates"
];

(* An observable that never moves has no autocorrelation time, and the driver says so per
   observable rather than inventing a number. The triangle is the only 2-complex with three
   facets on three vertices, so the fixed-vertex chain cannot leave it: the energy (weight 1
   for labelingChoise 0), the edge count and a constant operator are all frozen, which is
   the one situation that reaches ::alldefault.

   The value each ::stuck message quotes is the check on a fixed bug: for an operator the
   message used to name operators[[i-2]] but quote observablesTable[[i-2, 1]], i.e. the
   energy's value, so the third message here would have read 0. rather than 7. *)
VerificationTest[
    Module[{r, stuck, allDefault},
        stuck = messageArguments["RandomPureSimplicialComplexMCMCCorrelationTime::stuck",
            allDefault = messageArguments[
                "RandomPureSimplicialComplexMCMCCorrelationTime::alldefault",
                Quiet@Block[{Print = Null &}, SeedRandom[503];
                    r = ECGrav`RandomPureSimplicialComplexMCMCCorrelationTime[
                        {{1, 2}, {1, 3}, {2, 3}}, True, 5, {Function[c, 7]}, 0]]]];
        {r["corrT"], r["corrTValues"], r["state"]["complex"],
         stuck[[All, 1]], stuck[[All, 2]], Length[allDefault], allDefault[[1, 2]]}],
    {2, {2, 2, 2}, {{1, 2}, {1, 3}, {2, 3}},
     {"the energy", "the magnetization", Function[c, 7]}, {0., 3, 7}, 1, {2, 2, 2}},
    TestID -> "RandomPureSimplicialComplexMCMCCorrelationTime-frozen-observables"
];

(* Negative control for the test above: a chain that does move must report no stuck
   observable at all. *)
VerificationTest[
    messageArguments["RandomPureSimplicialComplexMCMCCorrelationTime::stuck",
        Quiet@Block[{Print = Null &}, SeedRandom[502];
            ECGrav`RandomPureSimplicialComplexMCMCCorrelationTime[mcmcSeed24, 5,
                {Function[c, Length[Union @@ c]]}, 0]]],
    {},
    TestID -> "RandomPureSimplicialComplexMCMCCorrelationTime-moving-chain-is-not-stuck"
];

(* ---- RandomPureSimplicialComplexMCMC: the driver that composes the two stages ---- *)

(* Four definitions: from a seed complex, free-vertex and fixed-vertex, and two continuation
   overloads that take a previous run's association and skip straight to sampling. All four
   are serial and reproduce exactly under a seed. Each returns {measurements, data}, where a
   measurement row is {sweep index, energy, vertex or edge count, operator values..., complex}
   and data carries the two stages' output alongside the final state. *)

(* The rows must describe the states they record: recomputing the energy, the vertex count and
   the operators from each row's own complex has to give back that row's numbers. This is what
   a shape check cannot see -- a driver that Sowed a stale state, or whose operator columns
   slipped out of step, still returns a well-formed list of the right length. The corrupted
   copy is the negative control on the predicate itself. *)
VerificationTest[
    Module[{ops, meas, data}, SeedRandom[601];
        ops = {Function[c, Total[Flatten[c]]], Function[c, Max[Flatten[c]]]};
        {meas, data} = Quiet@Block[{Print = Null &},
            ECGrav`RandomPureSimplicialComplexMCMC[mcmcSeed24, ops, 1, 5]];
        {Length[meas], Length /@ meas, meas[[All, 1]],
         mcmcMeasurementsConsistentQ[meas, ops, 1],
         mcmcMeasurementsConsistentQ[ReplacePart[meas, {1, 2} -> meas[[1, 2]] + 1.0], ops, 1],
         Length[DeleteDuplicates[meas[[All, -1]]]] > 1,   (* the chain moved between samples *)
         Last[meas][[-1]] === data[["state", "complex"]],
         Keys[data], data["converged"], data["eqlT"], data["corrT"], data["corrTValues"]}],
    {5, {6, 6, 6, 6, 6}, Range[5], True, False, True, True,
     {"eqlT", "converged", "state", "corrT", "corrTValues", "corrTMeasured",
      "effectiveSampleSize", "effectiveSampleSizeValues"}, True, 101, 2,
     {2, 2, 2, 2}},
    TestID -> "RandomPureSimplicialComplexMCMC-measurements-are-self-consistent"
];

(* Samples drawn from a chain not shown to have reached its stationary distribution would not
   be the uniform draws this function documents, so an equilibriation that exhausts its budget
   aborts the whole call rather than sampling anyway. A budget below the 400-sweep comparison
   window makes that deterministic. The operator is a call counter: it stays at zero, which is
   what shows neither the correlation-time stage nor the sampling loop ran at all -- $Failed
   alone would not, since it is also what a run that sampled and then gave up would return. *)
VerificationTest[
    Module[{calls = 0, out, noneql, noconv},
        noneql = messageArguments["RandomPureSimplicialComplexMCMC::noneql",
            noconv = messageArguments["RandomPureSimplicialComplexMCMCEquilibriate::noconv",
                Quiet@Block[{ECGrav`$ECGravMaxEquilibriationSweeps = 100}, SeedRandom[602];
                    out = Block[{Print = Null &}, ECGrav`RandomPureSimplicialComplexMCMC[
                        mcmcSeed24, {Function[c, ++calls]}, 1, 5]]]]];
        {out, calls, noneql, Length[noconv]}],
    {$Failed, 0, {{100}}, 1},
    TestID -> "RandomPureSimplicialComplexMCMC-aborts-when-not-equilibriated"
];

(* The fixed-vertex overload holds the support at the seed's vertex set for every sample it
   returns, and its third column is the edge count rather than the vertex count. *)
VerificationTest[
    Module[{ops, meas, data}, SeedRandom[605];
        ops = {Function[c, Total[Flatten[c]]]};
        {meas, data} = Quiet@Block[{Print = Null &},
            ECGrav`RandomPureSimplicialComplexMCMC[mcmcSeed34, True, ops, 1, 5]];
        {Length /@ meas,
         AllTrue[meas[[All, -1]], Union @@ # === Range[7] &],
         mcmcMeasurementsConsistentQ[meas, ops, True, 1],
         meas[[All, 3]] === (Length[Union @@ (Subsets[#, {2}] & /@ #)] & /@ meas[[All, -1]]),
         Length[DeleteDuplicates[meas[[All, -1]]]] > 1,
         data["converged"], data["eqlT"], Length[data["corrTValues"]]}],
    {{5, 5, 5, 5, 5}, True, True, True, True, True, 101, 3},
    TestID -> "RandomPureSimplicialComplexMCMC-fixed-vertex-support"
];

(* Handed a previous run's association the driver skips both preparatory stages and samples
   from where that run left off. The check that it really skipped them is the diagnostic plot:
   equilibriation is the only stage that Prints one, so the full pipeline emits at least one
   and the continuation must emit none. It carries the earlier run's eqlT and corrT forward
   and advances the state rather than restarting from it. *)
VerificationTest[
    Module[{ops, pipelinePlots, contPlots, meas, data, meas2, data2},
        ops = {Function[c, Total[Flatten[c]]]};
        SeedRandom[603];
        {pipelinePlots, {meas, data}} = emittedGraphicsAndResult[
            Quiet@ECGrav`RandomPureSimplicialComplexMCMC[mcmcSeed24, ops, 1, 4]];
        SeedRandom[604];
        {contPlots, {meas2, data2}} = emittedGraphicsAndResult[
            Quiet@ECGrav`RandomPureSimplicialComplexMCMC[data, ops, 1, 4]];
        {pipelinePlots >= 1, contPlots, Length[meas2], meas2[[All, 1]],
         mcmcMeasurementsConsistentQ[meas2, ops, 1],
         {data2["eqlT"], data2["corrT"]} === {data["eqlT"], data["corrT"]},
         data2[["state", "complex"]] =!= data[["state", "complex"]]}],
    {True, 0, 4, Range[4], True, True, True},
    TestID -> "RandomPureSimplicialComplexMCMC-continues-from-a-prior-run"
];

(* corrT is not just reported, it is the spacing between recorded samples: the driver runs
   that many sweeps between them, which is the whole point of measuring it. Nothing else here
   pins that -- a driver that reported corrT and then swept a constant number of times would
   still return self-consistent rows.

   The continuation overload takes the association as given, so feeding it corrT -> 0 makes
   the sweep run no steps at all and freezes the chain: every sample must then come back
   identical, and identical to the state it started from. corrT -> 6 is the control that the
   same call does move when it is allowed to. Zero is a probe, not a value the two stages can
   produce -- the correlation time is floored at 2. *)
VerificationTest[
    Module[{ops = {Function[c, Total[Flatten[c]]]}, prior, frozen, moving},
        SeedRandom[608];
        prior = Quiet@Block[{Print = Null &},
            ECGrav`RandomPureSimplicialComplexMCMC[mcmcSeed24, ops, 1, 2]][[2]];
        frozen = Quiet@Block[{Print = Null &},
            ECGrav`RandomPureSimplicialComplexMCMC[Append[prior, "corrT" -> 0], ops, 1, 3]][[1]];
        moving = Quiet@Block[{Print = Null &},
            ECGrav`RandomPureSimplicialComplexMCMC[Append[prior, "corrT" -> 6], ops, 1, 3]][[1]];
        {DeleteDuplicates[frozen[[All, -1]]] === {prior[["state", "complex"]]},
         Length[DeleteDuplicates[Rest /@ frozen]],   (* rows differ only in the sweep index *)
         Length[DeleteDuplicates[moving[[All, -1]]]] > 1}],
    {True, 1, True},
    TestID -> "RandomPureSimplicialComplexMCMC-corrT-sets-the-sample-spacing"
];

(* HoldNumberOfVerticesFixed -> False delegates to the shorter overload, for both the
   seed-complex and the prior-run forms. *)
VerificationTest[
    Module[{ops = {Function[c, Total[Flatten[c]]]}, a, b, prior, c1, c2},
        SeedRandom[606];
        a = Quiet@Block[{Print = Null &},
            ECGrav`RandomPureSimplicialComplexMCMC[mcmcSeed24, False, ops, 1, 4]];
        SeedRandom[606];
        b = Quiet@Block[{Print = Null &},
            ECGrav`RandomPureSimplicialComplexMCMC[mcmcSeed24, ops, 1, 4]];
        prior = a[[2]];
        SeedRandom[607];
        c1 = Quiet@Block[{Print = Null &},
            ECGrav`RandomPureSimplicialComplexMCMC[prior, False, ops, 1, 4]];
        SeedRandom[607];
        c2 = Quiet@Block[{Print = Null &},
            ECGrav`RandomPureSimplicialComplexMCMC[prior, ops, 1, 4]];
        {a === b, c1 === c2}],
    {True, True},
    TestID -> "RandomPureSimplicialComplexMCMC-free-vertex-delegates"
];

(* The equilibration replica that probes the high end of the vertex count starts from a linear
   chain of facets, not from M disjoint facets. Under the unlabeled weighting the disjoint
   complex's automorphism group, (p!)^M M!, makes it a trap: its mean first exit is 26250 sweeps
   at p=3, M=50, more than the whole equilibration budget, and equilibration cannot converge
   until that replica leaves. Pin the chain's shape -- distinct p-facets, consecutive ones sharing
   exactly one vertex and the rest none, (p-1)M+1 vertices inside the label pool -- and its small
   automorphism group, 2((p-1)!)^2((p-2)!)^(M-2). p=1 has no chain and no trap, so it keeps the
   disjoint start. *)
VerificationTest[
    Module[{chainQ},
        chainQ = Function[{p, M},
            Module[{c = ECGrav`Private`RandomPureSimplicialComplexMCMCHighVertexStart[p, M]},
                {Length[c] == M, DuplicateFreeQ[c], AllTrue[c, Length[#] == p &],
                 Union @@ c === Range[(p - 1) M + 1],
                 AllTrue[Subsets[Range[M], {2}],
                     Length[Intersection[c[[#[[1]]]], c[[#[[2]]]]]] == If[#[[2]] - #[[1]] == 1, 1, 0] &],
                 ECGrav`PureComplexAutomorphismGroupOrder[c] == 2 ((p - 1)!)^2 ((p - 2)!)^(M - 2)}]];
        {AllTrue[Flatten[chainQ @@@ {{2, 5}, {3, 4}, {3, 20}, {4, 3}}], TrueQ],
         ECGrav`Private`RandomPureSimplicialComplexMCMCHighVertexStart[1, 4]}],
    {True, {{1}, {2}, {3}, {4}}},
    TestID -> "RandomPureSimplicialComplexMCMCEquilibriate-high-vertex-start-is-a-chain"
];

(* The estimator behind the effectiveSampleSize key. On an AR(1) series with coefficient rho the
   exact effective size is n(1-rho)/(1+rho), a third of n at rho = 1/2; independent draws give
   about n. A constant observable says nothing about its own correlation and comes back
   Missing["Constant"]; under 20 samples every observable is Missing["TooFewSamples"]. *)
VerificationTest[
    Module[{n = 6000, ar, iid, rows, ess, short},
        SeedRandom[611];
        ar = FoldList[0.5 #1 + #2 &, 0., RandomVariate[NormalDistribution[], n - 1]];
        iid = RandomVariate[NormalDistribution[], n];
        rows = Transpose[{Range[n], ar, iid, ConstantArray[3, n], ConstantArray[{}, n]}];
        ess = ECGrav`Private`RandomPureSimplicialComplexMCMCEffectiveSampleSizes[rows, 3];
        short = ECGrav`Private`RandomPureSimplicialComplexMCMCEffectiveSampleSizes[Take[rows, 10], 3];
        {Abs[ess[[1]]/(n/3) - 1] < 0.2, Abs[ess[[2]]/n - 1] < 0.15, ess[[3]], short}],
    {True, True, Missing["Constant"], ConstantArray[Missing["TooFewSamples"], 3]},
    TestID -> "RandomPureSimplicialComplexMCMC-effective-sample-size-estimator"
];

(* The driver returns the effective sample size of its samples alongside them:
   effectiveSampleSize, the smallest over the recorded observables, and
   effectiveSampleSizeValues, one per observable in the order of corrTValues (energy, vertex
   count, then operators). Samples one corrT apart stay correlated, so this, not numSamples, is
   the count behind an error bar. A constant operator gets Missing["Constant"], and the effective
   size never exceeds the number of samples. *)
VerificationTest[
    Module[{ops = {Function[c, Total[Flatten[c]]], Function[c, Length[c]]}, meas, data, ess},
        SeedRandom[612];
        {meas, data} = Quiet@Block[{Print = Null &},
            ECGrav`RandomPureSimplicialComplexMCMC[mcmcSeed24, ops, 2, 60]];
        ess = data["effectiveSampleSizeValues"];
        {Length[ess], ess[[4]], NumberQ[data["effectiveSampleSize"]],
         0 < data["effectiveSampleSize"] <= 60,
         data["effectiveSampleSize"] == Min[Select[ess, NumberQ]]}],
    {4, Missing["Constant"], True, True, True},
    TestID -> "RandomPureSimplicialComplexMCMC-reports-effective-sample-size"
];

(* With fewer than five samples the progress interval Floor[numSamples/5] was 0, so the sampling
   loop evaluated Mod[k, 0] and issued Mod::indet at every sample. The interval is now at least 1.
   Three samples also exercise the short-run effective sample size: below 20 samples every
   observable is Missing["TooFewSamples"] and the minimum is Missing["NotAvailable"]. Check sits
   inside Quiet, so it still sees a quieted Mod::indet. *)
VerificationTest[
    Module[{ops = {Function[c, Length[c]]}, res},
        SeedRandom[623];
        res = Quiet@Block[{Print = Null &},
            Check[ECGrav`RandomPureSimplicialComplexMCMC[mcmcSeed24, ops, 0, 3],
                "Mod::indet", {Mod::indet}]];
        {ListQ[res], If[ListQ[res], Length[First[res]], res],
         If[ListQ[res], res[[2, "effectiveSampleSize"]], res],
         If[ListQ[res], res[[2, "effectiveSampleSizeValues"]], res]}],
    {True, 3, Missing["NotAvailable"], ConstantArray[Missing["TooFewSamples"], 3]},
    TestID -> "RandomPureSimplicialComplexMCMC-few-samples-issue-no-Mod-message"
];

(* The driver gathers its samples with a tagged Sow, so a Sow from an operator, or from a Print
   hook such as the one in emittedGraphicsAndResult, cannot add rows to the measurements. The
   operator's values still reach an enclosing Reap. *)
VerificationTest[
    Module[{ops = {Function[c, Sow[Length[c]]; Length[c]]}, meas, data, sown},
        SeedRandom[624];
        {{meas, data}, sown} = Quiet@Block[{Print = Null &},
            Reap[ECGrav`RandomPureSimplicialComplexMCMC[mcmcSeed24, ops, 0, 5]]];
        {Length[meas], meas[[All, 1]], mcmcMeasurementsConsistentQ[meas, ops, 0],
         Length[sown] == 1 && Length[First[sown]] > 0}],
    {5, Range[5], True, True},
    TestID -> "RandomPureSimplicialComplexMCMC-operator-Sow-does-not-leak-into-samples"
];

(* A call that matches none of the four forms used to come back unevaluated and silent, which
   looked exactly like a missing overload. These are the likely slips: True after the operators
   instead of before them, an operator given as a symbol rather than a pure function, an empty
   operator list, and a non-integer sample count. None of them reaches the chain. *)
VerificationTest[
    ECGrav`RandomPureSimplicialComplexMCMC[mcmcSeed34, {Function[c, Length[c]]}, True, 2, 5],
    $Failed,
    {ECGrav`RandomPureSimplicialComplexMCMC::argerr},
    TestID -> "RandomPureSimplicialComplexMCMC-argerr-boolean-after-operators"
];

VerificationTest[
    ECGrav`RandomPureSimplicialComplexMCMC[mcmcSeed34, True, {Length}, 2, 5],
    $Failed,
    {ECGrav`RandomPureSimplicialComplexMCMC::argerr},
    TestID -> "RandomPureSimplicialComplexMCMC-argerr-symbol-operator"
];

VerificationTest[
    ECGrav`RandomPureSimplicialComplexMCMC[mcmcSeed24, {}, 0, 5],
    $Failed,
    {ECGrav`RandomPureSimplicialComplexMCMC::argerr},
    TestID -> "RandomPureSimplicialComplexMCMC-argerr-empty-operators"
];

VerificationTest[
    ECGrav`RandomPureSimplicialComplexMCMC[mcmcSeed24, {Function[c, Length[c]]}, 0, 5.],
    $Failed,
    {ECGrav`RandomPureSimplicialComplexMCMC::argerr},
    TestID -> "RandomPureSimplicialComplexMCMC-argerr-noninteger-sample-count"
];

(* ==================================================================== *)
(* P1 statistics: vertex count, connectivity, Betti numbers, |Aut|.     *)
(* Added 2026-09-04 for the combinatorics paper (ExpansionRoadmap.md    *)
(* Track A1). Before this block, every function below was at zero or    *)
(* one test, while being exactly what the paper measures.               *)
(* All expected values are known mathematics, not recorded behaviour.   *)
(* ==================================================================== *)

(* ---------- Betti numbers ---------- *)
(* INDEXING: CountHoles[c] returns the whole vector {b0, b1, ...}; the
   two-argument CountHoles[c, k] returns b_k, with k the topological dimension
   of the hole counted from 0. Guarded at the source on 2026-09-04: before then
   the two-argument form indexed the vector directly and returned b_{k-1}, so
   CountHoles[c, 1] gave the component count while the usage message promised
   the loop count, and an out-of-range k leaked an unevaluated Part expression.
   Both readings yield small plausible integers, which is why it could not
   surface as an obvious failure. *)

VerificationTest[ECGrav`CountHoles[tetrahedron], {1, 0, 1}, TestID -> "CountHoles-tetrahedron-S2"];
VerificationTest[ECGrav`CountHoles[torus],       {1, 2, 1}, TestID -> "CountHoles-torus"];
VerificationTest[ECGrav`CountHoles[kleinbottle], {1, 1, 0}, TestID -> "CountHoles-kleinbottle-rational"];
VerificationTest[ECGrav`CountHoles[{{1, 2, 3}, {4, 5, 6}}], {2, 0, 0}, TestID -> "CountHoles-two-disjoint-triangles"];
VerificationTest[ECGrav`CountHoles[{{1, 2}, {1, 3}, {2, 3}}], {1, 1}, TestID -> "CountHoles-1complex-circle"];

(* The tetrahedron boundary is a 2-sphere: b = (1, 0, 1). *)
VerificationTest[ECGrav`CountHoles[tetrahedron, 0], 1, TestID -> "CountHoles-2arg-b0-components"];
VerificationTest[ECGrav`CountHoles[tetrahedron, 1], 0, TestID -> "CountHoles-2arg-b1-no-loops"];
VerificationTest[ECGrav`CountHoles[tetrahedron, 2], 1, TestID -> "CountHoles-2arg-b2-one-void"];
(* The 1-complex circle has one component and one independent loop. *)
VerificationTest[ECGrav`CountHoles[{{1, 2}, {1, 3}, {2, 3}}, 1], 1, TestID -> "CountHoles-2arg-circle-b1"];
VerificationTest[ECGrav`CountHoles[{{1, 2, 3}, {4, 5, 6}}, 0], 2, TestID -> "CountHoles-2arg-two-components"];

(* Out of range reports rather than leaking an unevaluated Part expression. *)
VerificationTest[ECGrav`CountHoles[tetrahedron, 3], $Failed,
    {ECGrav`CountHoles::badk}, TestID -> "CountHoles-2arg-out-of-range-reports"];
VerificationTest[ECGrav`CountHoles[tetrahedron, -1], $Failed,
    {ECGrav`CountHoles::badk}, TestID -> "CountHoles-2arg-negative-index-reports"];

(* CountHoles[c, k] must agree with the k-th entry of the whole vector. *)
VerificationTest[
    With[{b = ECGrav`CountHoles[torus]},
        Table[ECGrav`CountHoles[torus, k], {k, 0, Length[b] - 1}] === b],
    True, TestID -> "CountHoles-2arg-agrees-with-vector"];

(* Relabelling the vertices cannot change any topological invariant. *)
VerificationTest[
    With[{perm = {4, 1, 3, 2}},
        ECGrav`CountHoles[Map[perm[[#]] &, tetrahedron, {2}]] === ECGrav`CountHoles[tetrahedron]],
    True, TestID -> "CountHoles-relabelling-invariant"];

(* ---------- Automorphism group orders ---------- *)
(* Known groups: S_4 on the tetrahedron boundary (24); the full octahedral
   group (48); S_3 on a single triangle (6); two disjoint triangles admit
   3! * 3! within the facets and a swap between them (72). *)

VerificationTest[ECGrav`PureComplexAutomorphismGroupOrder[tetrahedron], 24, TestID -> "vAut-tetrahedron-S4"];
VerificationTest[ECGrav`PureComplexAutomorphismGroupOrder[octahedron],  48, TestID -> "vAut-octahedron"];
VerificationTest[ECGrav`PureComplexAutomorphismGroupOrder[torus],      192, TestID -> "vAut-torus"];
VerificationTest[ECGrav`PureComplexAutomorphismGroupOrder[{{1, 2, 3}}], 6, TestID -> "vAut-single-triangle-S3"];
VerificationTest[ECGrav`PureComplexAutomorphismGroupOrder[{{1, 2, 3}, {4, 5, 6}}], 72,
    TestID -> "vAut-two-disjoint-triangles"];

(* The facet automorphism group is the image of the vertex automorphism group
   acting on facets. One facet cannot be permuted; two can be swapped; on the
   tetrahedron each facet omits one vertex, so the action is faithful (24). *)
VerificationTest[ECGrav`PureComplexFacetAutomorphismGroupOrder[{{1, 2, 3}}], 1,
    TestID -> "fAut-single-facet-trivial"];
VerificationTest[ECGrav`PureComplexFacetAutomorphismGroupOrder[{{1, 2, 3}, {4, 5, 6}}], 2,
    TestID -> "fAut-two-facets-swap"];
VerificationTest[ECGrav`PureComplexFacetAutomorphismGroupOrder[tetrahedron], 24,
    TestID -> "fAut-tetrahedron-faithful-on-facets"];

VerificationTest[
    With[{perm = {4, 1, 3, 2}},
        ECGrav`PureComplexAutomorphismGroupOrder[Map[perm[[#]] &, tetrahedron, {2}]] ===
            ECGrav`PureComplexAutomorphismGroupOrder[tetrahedron]],
    True, TestID -> "vAut-relabelling-invariant"];

(* Up to 1.19.1 these orders came from Wolfram's GroupOrder, which returns too small an order
   for some groups, silently and depending on the vertex labels (Wolfram 15.0.1). Only large
   groups showed it, so the small complexes above cannot. k disjoint copies of a piece have
   |Aut| = |Aut(piece)|^k k! whatever the labels are; here the labels are scrambled by
   multiplication modulo a prime. 1.19.1 was too small by a factor 12870, 19 and 50388 for these
   paths, 210 and 126 for the stars of three edges and 3 for the pairs of triangles. *)
scrambledCopies[piece_, k_, multiplier_, prime_] :=
    Mod[multiplier Join @@ Table[piece + i Max[piece], {i, 0, k - 1}], prime];
largeGroupCases = Join[
    {scrambledCopies[{{1, 2}, {2, 3}}, 27, #, 83], 2^27 27!, 2^27 27!} & /@ {2, 15, 64},
    {scrambledCopies[{{1, 2}, {1, 3}, {1, 4}}, 18, #, 73], 6^18 18!, 6^18 18!} & /@ {3, 12},
    {{scrambledCopies[{{1, 2, 3}, {2, 3, 4}}, 20, 56, 83], 4^20 20!, 2^20 20!}}];
VerificationTest[
    #[[2]]/ECGrav`PureComplexAutomorphismGroupOrder[#[[1]]] & /@ largeGroupCases,
    {1, 1, 1, 1, 1, 1}, TestID -> "vAut-large-groups"];
VerificationTest[
    #[[3]]/ECGrav`PureComplexFacetAutomorphismGroupOrder[#[[1]]] & /@ largeGroupCases,
    {1, 1, 1, 1, 1, 1}, TestID -> "fAut-large-groups"];

(* Complexes on up to six vertices, facets of any size, against all vertex permutations: |Aut| is
   the number of permutations that keep the complex, |Aut_F| the number of different ways in
   which they move the facets. *)
VerificationTest[
    Module[{randomComplex, bruteForce, orders, cases},
        randomComplex[] := Module[{sets = Table[
                Sort[RandomSample[Range[6], RandomInteger[{1, 5}]]], RandomInteger[{1, 7}]], c},
            c = Select[Union[sets], Function[f, NoneTrue[sets, # =!= f && SubsetQ[#, f] &]]];
            c /. Thread[Union @@ c -> Range[Length[Union @@ c]]]];
        bruteForce[c_] := With[{moved = Function[perm, Map[Sort[perm[[#]]] &, c]] /@
                Permutations[Range[Max[c]]]},
            {Length[#], Length[Union[#]]} &[Select[moved, Sort[#] === Sort[c] &]]];
        orders[c_] := {ECGrav`SimplicialComplexAutomorphismGroupOrder[c],
                       ECGrav`PureComplexFacetAutomorphismGroupOrder[c]};
        SeedRandom[1926];
        cases = Table[randomComplex[], 120];
        {Count[cases, c_ /; orders[c] =!= bruteForce[c]],
         Length[Union[orders /@ cases]] > 10}],      (* many different groups, so not vacuous *)
    {0, True}, TestID -> "Aut-small-complexes-match-all-permutations"];

(* A vertex label can be any expression. When it was a list, the facet stabilizer took it apart. *)
VerificationTest[
    {ECGrav`PureComplexAutomorphismGroupOrder[#], ECGrav`PureComplexFacetStabilizerGroupOrder[#],
     ECGrav`PureComplexFacetAutomorphismGroupOrder[#]} & /@
        {{{1, 2, 3}, {2, 3, 4}}, {{"a", "b", "c"}, {"b", "c", "d"}},
         {{{1}, {1, 2}, {3, 4}}, {{1, 2}, {3, 4}, {5}}}},
    {{4, 2, 2}, {4, 2, 2}, {4, 2, 2}}, TestID -> "Aut-any-vertex-labels"];

(* Without vertices there is only the identity, and what is not a list of facets is refused. *)
VerificationTest[
    {ECGrav`SimplicialComplexAutomorphismGroupOrder[#], ECGrav`PureComplexAutomorphismGroupOrder[#],
     ECGrav`PureComplexFacetAutomorphismGroupOrder[#]} & /@ {{}, {{}}},
    {{1, 1, 1}, {1, 1, 1}}, TestID -> "Aut-complexes-without-vertices"];
VerificationTest[ECGrav`PureComplexAutomorphismGroupOrder[{1, 2, 3}], $Failed,
    {ECGrav`PureComplexAutomorphismGroupOrder::argerr}, TestID -> "vAut-flat-list-reports"];
VerificationTest[ECGrav`PureComplexFacetAutomorphismGroupOrder[{1, 2, 3}], $Failed,
    {ECGrav`PureComplexFacetAutomorphismGroupOrder::argerr}, TestID -> "fAut-flat-list-reports"];

(* ---------- The three ensembles are related exactly ---------- *)
(* Each isomorphism class C contributes M!/|Aut_F(C)| facet-labelled objects,
   so NumFacetLabeled[p,M] / (M! NumUnlabeled[p,M]) = E_U[1/|Aut_F|].
   At M = 1 the facet group is trivial, giving exactly 1. At M = 2 any two
   distinct p-subsets admit a swap, so |Aut_F| = 2 and the ratio is exactly
   1/2. These hold for every purity and tie the three counters together. *)

VerificationTest[
    Table[ECGrav`NumFacetLabeledPureComplexes[p, 1] ==
          1! ECGrav`NumUnlabeledPureComplexes[p, 1], {p, 2, 5}],
    {True, True, True, True}, TestID -> "ensemble-ratio-M1-is-one"];

VerificationTest[
    Table[2 ECGrav`NumFacetLabeledPureComplexes[p, 2] ==
          2! ECGrav`NumUnlabeledPureComplexes[p, 2], {p, 2, 5}],
    {True, True, True, True}, TestID -> "ensemble-ratio-M2-is-one-half"];

(* ---------- Connectivity ---------- *)

VerificationTest[Length[ECGrav`ConnectedComplexComponents[tetrahedron]], 1,
    TestID -> "ConnectedComplexComponents-tetrahedron-connected"];
VerificationTest[Length[ECGrav`ConnectedComplexComponents[{{1, 2, 3}, {4, 5, 6}}]], 2,
    TestID -> "ConnectedComplexComponents-two-disjoint"];
VerificationTest[Length[ECGrav`ConnectedComplexComponents[{{1, 2, 3}, {4, 5, 6}, {7, 8, 9}}]], 3,
    TestID -> "ConnectedComplexComponents-three-disjoint"];
VerificationTest[Length[ECGrav`ConnectedComplexComponents[{{1, 2, 3}, {3, 4, 5}}]], 1,
    TestID -> "ConnectedComplexComponents-sharing-one-vertex"];

VerificationTest[Sort[Sort /@ ECGrav`KpathConnectedComponents[tetrahedron, 1]], {{1, 2, 3, 4}},
    TestID -> "KpathConnectedComponents-tetrahedron-one-component"];
VerificationTest[Sort[Sort /@ ECGrav`KpathConnectedComponents[{{1, 2, 3}, {4, 5, 6}}, 1]],
    {{1, 2, 3}, {4, 5, 6}}, TestID -> "KpathConnectedComponents-two-disjoint"];

(* FractionInLargestComponent takes a GRAPH or an adjacency matrix -- never a
   facet list. Three disjoint triangles have 3 of 9 vertices in the largest
   component. Until the guard added on 2026-09-04, passing the facet list
   directly returned 1 whenever the list was square (M = p), which a sweep over
   M always reaches: AdjacencyGraph read it as a weighted adjacency matrix.
   It now reports ::notadj. Correct usage goes through GraphFromCliques. *)

VerificationTest[ECGrav`FractionInLargestComponent[{{1, 2, 3}, {4, 5, 6}, {7, 8, 9}}], $Failed,
    {ECGrav`FractionInLargestComponent::notadj},
    TestID -> "FractionInLargestComponent-rejects-square-facet-list"];
VerificationTest[ECGrav`FractionInLargestKPathComponent[{{1, 2, 3}, {4, 5, 6}, {7, 8, 9}}, 1], $Failed,
    {ECGrav`FractionInLargestKPathComponent::notadj},
    TestID -> "FractionInLargestKPathComponent-rejects-square-facet-list"];

(* A genuine adjacency matrix still works: two disjoint edges on four vertices. *)
VerificationTest[
    ECGrav`FractionInLargestComponent[{{0, 1, 0, 0}, {1, 0, 0, 0}, {0, 0, 0, 1}, {0, 0, 1, 0}}],
    1/2, TestID -> "FractionInLargestComponent-accepts-real-adjacency-matrix"];
VerificationTest[
    ECGrav`FractionInLargestComponent[ECGrav`GraphFromCliques[{{1, 2, 3}, {4, 5, 6}, {7, 8, 9}}]],
    1/3, TestID -> "FractionInLargestComponent-three-disjoint-triangles"];
VerificationTest[
    ECGrav`FractionInLargestComponent[ECGrav`GraphFromCliques[tetrahedron]],
    1, TestID -> "FractionInLargestComponent-tetrahedron-connected"];
(* {1,2,3} and {4,5,6,7,8}: vertex 6 is shared by the last two facets, so there
   are 8 vertices in total and the largest component holds 5 of them. *)
VerificationTest[
    ECGrav`FractionInLargestComponent[ECGrav`GraphFromCliques[{{1, 2, 3}, {4, 5, 6}, {6, 7, 8}}]],
    5/8, TestID -> "FractionInLargestComponent-one-big-one-small"];

(* ---------- Dimension probes ---------- *)
(* SpectralDim at a fixed step s is a LOCAL probe, not an asymptotic
   dimension: on a cycle it returns the same value for n = 20, 60 and 150,
   because a 6-step walk cannot see the global structure. So it is tested for
   the invariances it must satisfy, not against an asymptotic value. *)

VerificationTest[
    With[{a = Normal@AdjacencyMatrix[CycleGraph[20]], b = Normal@AdjacencyMatrix[CycleGraph[60]]},
        ECGrav`SpectralDim[a, 6] == ECGrav`SpectralDim[b, 6]],
    True, TestID -> "SpectralDim-cycle-is-local-at-fixed-step"];

VerificationTest[
    With[{g = ECGrav`GraphFromCliques[octahedron], perm = {3, 1, 6, 2, 5, 4}},
        ECGrav`SpectralDim[Normal@AdjacencyMatrix[g], 4] ==
        ECGrav`SpectralDim[
            Normal@AdjacencyMatrix[ECGrav`GraphFromCliques[Map[perm[[#]] &, octahedron, {2}]]], 4]],
    True, TestID -> "SpectralDim-relabelling-invariant"];

(* ---------- Facet-labeled count: the M-vectorised path (1.14.2) ---------- *)
(* The cycle-type sum depends on M only through the falling factorial, so the
   {N, weight} table is built once per (p,n) and memoised, and a list of facet
   orders is one pass over it. These pin that the fast path agrees with the
   scalar form everywhere, including the degenerate corners, since the whole
   point is that nothing observable changes. *)

VerificationTest[
    Table[ECGrav`NumFacetLabeledPureComplexes[p, Range[0, 8], n] ===
          Table[ECGrav`NumFacetLabeledPureComplexes[p, M, n], {M, 0, 8}],
        {p, 1, 4}, {n, 0, 12}] // Flatten // Union,
    {True},
    TestID -> "NumFacetLabeledPureComplexes-list-matches-scalar"];

(* M < 0, M = 0 off the empty complex, and M beyond Binomial[n,p] all vanish;
   the middle entry is the only live one. *)
VerificationTest[
    ECGrav`NumFacetLabeledPureComplexes[3, {-1, 0, 4, 100}, 5],
    {0, 0, 43, 0},
    TestID -> "NumFacetLabeledPureComplexes-list-degenerate"];

VerificationTest[
    ECGrav`NumFacetLabeledPureComplexes[3, {1, 2, 3}, -1],
    {0, 0, 0},
    TestID -> "NumFacetLabeledPureComplexes-list-negative-n"];

(* A non-integer entry is an argument error, not a silent 0. *)
VerificationTest[
    ECGrav`NumFacetLabeledPureComplexes[3, {1, 2.5}, 5],
    $Failed,
    {ECGrav`NumFacetLabeledPureComplexes::argerr},
    TestID -> "NumFacetLabeledPureComplexes-list-noninteger-reports"];

(* ---------- Facet-labeled count: the n-row path, (8.1) ---------- *)
(* A list of vertex counts goes through (8.1) of FacetLabeledCount.md -- one pass over the
   short-cycle multiplicities, read off for every n -- instead of a cycle-type table per n.
   Nothing observable may change, so pin it elementwise against the scalar form: unsorted
   lists with repeats, entries out of range on both sides, the empty list, and the
   degenerate (p, M) corners. *)

VerificationTest[
    Flatten[Table[
        With[{top = Max[p M, 1] + 3},
            Table[ECGrav`NumFacetLabeledPureComplexes[p, M, l] ===
                    (ECGrav`NumFacetLabeledPureComplexes[p, M, #] & /@ l),
                {l, {Range[-2, top], Reverse[Range[-2, top]],
                     Join[{top, 0, top, p, p}, Range[0, top, 2]], {}}}]],
        {p, -1, 4}, {M, -1, 6}]] // Union,
    {True},
    TestID -> "NumFacetLabeledPureComplexes-row-matches-scalar"];

(* A non-integer entry is an argument error, not a silent 0. *)
VerificationTest[
    ECGrav`NumFacetLabeledPureComplexes[3, 4, {5, 2.5}],
    $Failed,
    {ECGrav`NumFacetLabeledPureComplexes::argerr},
    TestID -> "NumFacetLabeledPureComplexes-row-noninteger-reports"];

(* The memo must be transparent: clearing it cannot change any value. *)
VerificationTest[
    Module[{warm, cold},
        warm = ECGrav`NumFacetLabeledPureComplexes[4, Range[1, 6], 14];
        ECGrav`Private`NumPCClearCache[];
        cold = ECGrav`NumFacetLabeledPureComplexes[4, Range[1, 6], 14];
        warm === cold],
    True,
    TestID -> "NumFacetLabeledPureComplexes-memo-transparent"];

(* NumPCClearCache must actually reach the new table, or the memo leaks. *)
VerificationTest[
    Module[{n0},
        ECGrav`Private`NumPCClearCache[];
        ECGrav`NumFacetLabeledPureComplexes[4, 7, 20];
        n0 = Length[DownValues[ECGrav`Private`NumFLPCWeightTable]];
        ECGrav`Private`NumPCClearCache[];
        {n0 > Length[DownValues[ECGrav`Private`NumFLPCWeightTable]],
         Length[DownValues[ECGrav`Private`NumFLPCWeightTable]] >= 1}],
    {True, True},
    TestID -> "NumFacetLabeledPureComplexes-memo-is-cleared"];

(* Merging equal N is exact, not an approximation: the table's weighted falling
   factorials must reproduce n! A(n) term for term. *)
VerificationTest[
    Table[Module[{tab = ECGrav`Private`NumFLPCWeightTable[p, n], gg, fac, jvecs},
        gg = ECGrav`Private`NumFLPCLongCycleTable[p, n];
        fac = Table[k!, {k, 0, n}];
        jvecs = Table[Count[nu, k], {nu, IntegerPartitions[p]}, {k, 1, p}];
        ECGrav`Private`NumFLPCTFromTable[tab, 4] ===
            ECGrav`Private`NumFLPCTSum[p, n, FactorialPower[#, 4] &, gg, fac, jvecs]],
        {p, 2, 4}, {n, 2, 10}] // Flatten // Union,
    {True},
    TestID -> "NumFLPCWeightTable-reproduces-the-cycle-type-sum"];
