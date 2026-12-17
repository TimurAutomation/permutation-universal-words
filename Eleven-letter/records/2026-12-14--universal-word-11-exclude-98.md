# Universal words on 11 letters — exact exclusion of length 98

2026-12-14. Continuation of 2026-12-14--universal-word-11-CURRENT.md. Its prior bracket was 98–101 and the final cut was open; this note supersedes that bracket. Current supported bracket: 99–101. We have not established worldwide priority, the best published lower bound, or exact f(11). No Lean/Comparator run.

## Primary dependencies

- Davies, https://hexagonmath.org/pdf/2611.00630v1, Thm 1 and §2 Lemmas 2–3: f(10)=83, f(8)=52, f(3)=7 (the last two are also in the small-size list), pivot cut criterion, original gap bound. See https://github.com/jasondavies/permutation-supersequence-length.
- Kumar Aman, https://oeis.org/A062714/a062714_1.txt: published literal 101-character witness, independently verified. Not an optimality claim.

## Short analytic certificate

Let W be length 98, universal on 11 symbols. Choose x whose first appearance is latest. If it occurs r times, then t=98−r, h=t−83. At least ten symbols precede its first occurrence, and the projected suffix must be universal on the other ten, so r≤5. Davies Lemma 3 gives t≤2h+(r−1)(h+10). For r=1,2,3,4, right sides are respectively 28,49,68,85, below t=97,96,95,94. Thus r=5, t=93 and the initial projected P_1 has exactly ten positions, one per other symbol; projected Q_1 has 83 positions. Prerequisite notation P_i,G_i,Q_{i+1} and gap lemma are in the companion note. All the gaps have size at most 19 by the one-sided bridging argument (omit last letter of P_i). Also P_5 has length at least 83.

For every pair of symbols among those ten, P_1 misses one of its two orders, so Davies Lemma 2 forces Q_2 to support all permutations of the other eight. Consequently Q_2 contains every ordered list of eight distinct symbols from its ten-symbol alphabet.

Claim: any such partial-universal word on ten symbols has length at least 68. If length ≤67, projecting onto any eight symbols leaves a universal word and needs ≥52 letters. Thus the sum of the two removed multiplicities is ≤15, so at most one symbol has ≥8 copies. Repeatedly take the symbol whose first occurrence is last among current symbols, discard the prefix through that first occurrence, and erase its other copies. Each round decreases both the alphabet size and the required order length by one, since an ordering of the remaining requisite size can be preceded by the chosen symbol. Each remaining symbol loses at least one copy per round. After five rounds, the suffix is universal for ordered triples from the five surviving symbols. Of those five at least four had ≤7 copies initially and now have ≤2. Pick three of them; their projection has ≤6 letters, fewer than the required f(3)=7. Contradiction.

Thus |G_1|=93−10−|Q_2|≤15. By the same 19 bound on G_2,G_3,G_4, the four gaps total at most 72. But |P_5|−|P_1|≥83−10=73. Contradiction. By padding, shorter words cannot work either. This proves f(11)≥99 conditional only on the stated sourced results.

## Next frontier

Start with n=99, pivot multiplicities 5 or 6. The prefix before latest first appearance has 10 or 11 symbols in the r=5 case and exactly 10 in r=6. For 11 positions there is a single repeated symbol, so the first-cut forcing still covers all 8-subsets whose omitted pair avoids that symbol; account exactly for pairs involving it. For a sharp bound, combine prefix and suffix restrictions and test which cut vectors remain. Retain the verified 101 witness. Finish S00 before calling this bound new; in the earlier focused search no exact n=11 solution was found. If pursuing formal acceptance, bind the exact derivatives to the pinned source/axioms and Comparator under the normal pipeline.

## First frontier at length 99

Latest-first pivot x may have 5 or 6 copies. If it has 5 and P_1 has exactly 10 letters, then Q_5 must have exactly 11 letters AND contain all ten other symbols (so one repeats). Proof: t=94, |G_1|≤94−10−68=16 by the earlier eight-order lemma; each middle gap ≤20 by the one-sided bridge and h=11. Put b=|Q_5|≤11 and p=|P_4|. If Q_5 misses y, the last cut requires P_4 universal on the nine others, so p≥67, since P_4 also contains y from the original permutation P_1. But the first three gaps contribute at most 16+20+20=56, so p≤10+56=66. If Q_5 has all ten and length 10, it is a permutation; the symmetric last cut makes P_4 universal for all ordered eight-subsets, hence p≥68, again impossible. This leaves b=11 with one repeat. For r=5 and |P_1|=11, P_1 also contains ten symbols with one repeat, but that branch is not excluded. Likewise r=6 with |P_1|=10 is open. This is a restriction, not a proof against length 99.

Search on the construction side: exact greedy-subset validation of 17,052 length-100 trial moves around the sourced 101 witness (secondarily scored by incomplete subsets); no witness. Separately tested 6,504 candidate moves scored by exact failed-order counts near the frontier; best candidate missed 182 full permutations. The exact counting recurrence removes the last requested symbol and moves left to its last occurrence before the cut; rows are (subset, prefix length), with greedy worst endpoint allowing pruning. These are bounded local searches, not a refutation of length 100. No compute interruption, no Lean/Comparator.
