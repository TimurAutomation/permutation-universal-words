# Eleven-letter proof: excluding length 99

14 December 2026. **New supported interval: 100 <= f(11) <= 101.** Here f(n) is the shortest word containing all n! permutations as subsequences. The lower bound is an exact finite proof using the established f(1..10) values and our explicit certificates, not a random search. The sole extra published frequency-profile lemma used in the last step has now been independently proved by a new exhaustive end-shape enumeration and six RUP refutations; no reliance on accepting the 304-profile catalogue or replaying its original archive. Not a complete solution of f(11); only 100 remains to decide. 

## 1. Final proof of nonexistence of length 99

Continue [joint frontier](2026-12-14--universal-word-11-joint-frontier.md), whose preceding certificates exclude every word of length 99 except ten ordering templates modulo alphabet relabeling/reversal. All ten share gap lengths 15,15,13,15,15, six copies of x with first/last positions 11/89, and outside permutations of the other ten letters. Let P2 be the projected prefix before x2 and Q3 the projected suffix after x3. Davies' complementary cut lemma demands that for every subset S of old letters, P2 is universal on S or Q3 is universal on the complement.

In the canonical residual-orbits.json (SHA 66b24fa7a47c50d2813ef463e0f70223251f074d11b7fcab2b8c0003c39d165e), take S given by bit masks:
- cases 0,1,2,3: 25;
- cases 4,5,6,7: 21;
- cases 8,9: 7.
All ten direct projections have exact counts (2,2,2) on the left and (4,4,6,6,6,6,7) on the right, independently printed from the canonical columns. The first is not universal because f(3)=7 (only6 positions). The second is excluded by the following independent lemma. Thus no complementary cut, and all ten templates impossible. This is simpler than the auxiliary general interval proof: each of the ten certificates has just two count leaves, no recursive donor chain or order-level assumptions.


## 2. Independent proof of the seven-letter lemma

Davies repository https://github.com/jasondavies/permutation-supersequence-length at cd48854bb301c66360ca31c4b7509b736111f8e9 lists this vector in proofs/ten/excluded-profiles.txt, SHA 9785a9e7059a1cc603db55a1896c4ece09961b8417267fbda9052ada01be2990. Inspected pinned proof.md, profile_templates.cpp, pivot_formula.cpp, windows.hpp, replay_branch.py, shared/certificates.py. Original profile-6.rupcol.xz (922f1ee3d4d2fe9591a0d9f518bb3ceedfbbad7f45432afe93b3556e01b94ad8) and profile-7.rupcol.xz (bfcc0ad4d4556b4b0793ff42d17984944fcdc24023e12eadcb24fe35cbccc30e) acquired locally as reference; **not replayed**, because a shorter independent proof was completed instead.

Let V=(4,4,6,6,6,6,7), sum39. Any hypothetical universal word with those frequencies has last-new letter x of frequency at most 39-6-28=5, by f(6)=28; hence one of the two 4-copy letters. The covering prefix through its first occurrence has one occurrence of every letter, x appears once at the end, and at most one extra occurrence of another letter, since 39-4-28=7 old-letter positions before x. Reverse the argument for last covering suffix through y. Both covering blocks have length7 or8, hence disjoint. All exact endpoint shapes: 14 labeled choices per end, 196 ordered pairs, 22 orbits by full-column relabeling/reversal. If two singleton letters occur in a covering prefix, one of their two orders is missing, so the suffix after the covering block must be universal on the other five. Similarly x first forces the suffix universal on the other six. Reverse analogues. Disjoint left/right demands force universal middle projection on the complement. Simple necessary hereditary frequency tests (f(1..6), Davies pivot inequality and decreasing-order deletion) refute 16 of 22 orbits. Independent checker reconstructs all endpoint multisets by direct product of (1,2) capacities satisfying bound, checks every actual subset instead of only smallest entries, checks the exact rejected reasons and six residual proof bindings.

For the other six, exact token-order CNF on five blocks: opening multiset excluding x, fixed x, remaining multiset, fixed y, closing multiset excluding y. Within block one Boolean per pair of distinct-letter tokens; same-letter token order fixed without loss; enforce transitivity by two 3-clauses for each triple. Across blocks order fixed. A positive U(direction, endpoint, S) requires every order of S before endpoint. For each possible last letter a in S require some earlier token of a with U on S without a before that token. Positive conjunction and disjunction implications sufficient by induction; earlier guaranteed occurrences can be dropped in favor of a later guaranteed occurrence by monotonicity. Sound simple necessary count pruning only (positivity, f(k), max frequency >=k); no published excluded-profile catalogue. For each requested universal region pick a pivot, require the two outer projections and every complementary cut between adjacent pivot occurrences, which are necessary and sufficient for that fixed region. Regions: whole word universal7, suffix after fixed x universal6 on complement x, prefix before fixed y universal6 on complement y; if distinct x,y, middle universal5 on complement both. Thus every actual word supplies a satisfying assignment. Independent exhaustive small-block positive/negative controls compare CNF satisfiability to direct factorial subsequence check on all within-block permutations (257 cases), plus actual universal 3-word and insufficient word, simple RUP positive/negative, and two corrupted real RUP traces (deleted empty conclusion, inserted fresh unsupported literal) rejected.

| case | CNF vars | clauses | verified RUP additions |
|---|---:|---:|---:|
|0|24765|54964|3023|
|1|23076|51124|781|
|2|21476|47500|140|
|3|27015|59376|1628|
|4|25028|54932|449|
|5|23171|50797|141|
|total|||6162|

Producer: Glucose4 from existing .tools/pysat-1.9.dev25 using py -3.14 and conflict budget3000 per case, no installs. All six solved UNSAT within bounded light native runs (0.837..2.519s per case); every retained positive clause validated by separate Minisat22 unit propagation, not solver status; then regenerated CNF and independently replayed each file again (0.805..1.873s). Omit solver deletion lines (strengthens clause set), require final empty, no unchecked additions. No heavy job or other process interruption. Exact source and receipts:
- seven-donor-rup.py SHA dfca31f915b5f97112f961a604c32a02fab8f5454690bd2b62699d5c6ab2f799.
- seven-donor-endpoints.json SHA 0eb79910a149fe498e85167b694ea70f2dfcb6ad863dd11caa6365e59a6f7742.
- seven-donor-coverage.py SHA 612adb8ed5234b766b5b9db6f792806a7b9addcb77096206d5f2d1c51103c246.
- seven-donor-coverage.json SHA 0081fbb917e0c9a01449e18e1cf9ca5a5ff6a5e2f9146f3daf967577e69270e2; exact six case hashes therein.
- Replay from the records directory: py -3.14 -B 2026-12-14--universal-word-11-seven-donor-rup.py verify 2026-12-14--universal-word-11-seven-donor-caseI.json --case I (I=0..5).
- Coverage: py -3.14 -B 2026-12-14--universal-word-11-seven-donor-coverage.py NEW_RECEIPT.json.
All proof inputs remain pinned. This is an independently produced finite proof of the one borrowed result, not a revalidation of the entire Davies paper or original proof archive.
