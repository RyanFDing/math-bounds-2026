# New bounds from automated search: the chromatic number of 10-dimensional space, and van der Waerden numbers

*Draft summary (December 2026). Author: Ryan Ding. Every number comes from a file in this repository; `paper/main.tex` names the file next to each one.*

## The chromatic number of R^10 is at most 21609 (computer-assisted; checked by AI agents, no human review yet)
**The question.** Colour every point of 10-dimensional space so that no two points at distance exactly 1 get the same colour. How few colours suffice?
**The answer so far.** The best lower bound we know of is 729 (Davies 2026; not yet read first-hand by us). The best upper bound we know of was 31,213 (Pullagurla, November 2026), and before that 45,619 (Ivanov and Glushkova, September 2026).

**What we proved (computer-assisted; see Caveats).** 21,609 colours suffice. That is 30.8% fewer than 31,213. With a smaller computation, which has also had an AI-run adversarial review, we also proved 28,812.

**How.** Ivanov and Glushkova designed the construction and checked it in floating point; their repository lists 21,609 and 28,812 as candidates, not proofs. We rounded their offset to a nearby rational one and proved the bounds for that lattice. Each colouring tiles space by copies of one cell of a 10-dimensional lattice and colours each cell by its class modulo a sublattice. Two numbers decide whether the colouring works:
- **The diameter of the cell.** We bounded it in exact rational arithmetic by listing all 12,210,822 corners of a polytope that contains the cell. (The polytope equals the cell if its 1,614 facet vectors are exactly the Voronoi-relevant ones; so far only the producer's code has checked that.) Separately written code then confirmed that the list is complete: following every edge from every corner (137 million edges) always lands on a corner already in the list.
- **The gap between same-coloured cells.** For each of the 189 relevant sublattice vectors, a short rational certificate shows that the gap is larger than the diameter.

The 28,812 proof replaces the 10-dimensional cell with a 9-dimensional one through a short "strip lemma". An adversarial review agent re-checked that proof with its own code, including an independent enumeration with the lrs program, and found that it holds.

**Caveats.** The completeness check for 21,609 compares corners by 128-bit fingerprints, so it has a tiny but nonzero chance of a false pass. It also uses the same polyhedral library (PPL) as the enumeration. So the 21,609 result is stated in the paper as conditional on that list being complete. An AI-run adversarial review of the 21,609 proof (`reviews/review2/`) holds; no human has reviewed it yet.

## Van der Waerden numbers W(r,3)
**The question.** What is the longest stretch 1, 2, ..., n that can be coloured with r colours so that no three equally spaced numbers (like 5, 9, 13) all get the same colour?

**What we found.** Explicit colourings for r = 11, 14, 15, 16, 17, 23 and 24. As of 2026-12-13, five are the best known values: r = 15, 16, 17, 23 and 24.

| colours r | our length | best known by others, read 2026-12-13 | status |
|---|---|---|---|
| 11 | 1217 | 1298 (Lodha) | below |
| 14 | 2717 | 2717 (Schubr) | tie |
| 15 | **4091** | 4090 (Lodha) | **record, +1** |
| 16 | **4156** | 4137 (Lodha) | **record, +19** (2026-12-13) |
| 17 | **4282** | 4271 (Lodha) | **record, +11** (2026-12-13) |
| 23 | **12291** | 12275 (Schubr) | **record, +16** (2026-12-13) |
| 24 | **12468** = 3 x 4156 | 12411 (Lodha's 16-colouring and the product rule; stated in Schubr v11) | **record, +57** (2026-12-13) |

Sources: Lodha, Zenodo 10.5281/zenodo.25082920; Schubr, Zenodo 10.5281/zenodo.25103543; arXiv:2611.41715v2; IRSI tables (irsi.ai/tables.html) list W(11,3) > 1292. An earlier version of this page (2026-12-12) compared against out-of-date values; see the correction note in README.md.

**How.** The 15-colouring (length 4091) lives on the numbers mod 2045 = 5 × 409, with the colouring unchanged under multiplication by 1486 (an element of order 34 mod 2045), which shrinks 2045 unknowns to 65 orbits; tabu search finds it, writing it twice gives 4090, and local search adds one point. The same cells were found by others: Schubr posted a 14-colouring on Z_1358 with the same subgroup on 3 December 2026, before ours; Lodha posted a 15-colouring on Z_2045 with the same subgroup, and extensions with one and two extra colours, on 10 December 2026, hours before ours. The symmetry goes back to Heule's certificates; see also Appendix C of arXiv:2611.41715. We claim no new method for these. The 16-, 17- and 23-colour records of 2026-12-13 come from a different step: a local search over the whole sequence, with weights on the progressions it keeps breaking, grown one point at a time from our earlier colourings; it gets past the period-2045 structure that limits the cyclic constructions. The same kind of search (tabu list, breakout weights on monochromatic progressions, growth point by point) was used for W(r,3) before us by Roldán-Pensado, Raggi and Garibay (arXiv:2611.41715, §6.3, 30 November 2026); we claim only the values. The 24-colour bound follows from the 16-colour one by the product rule (3 × 16 ≤ 2 × 24).

**Checked by.** Two outside groups (Younes Mouhib; Roldán-Pensado, Raggi and Garibay), each with their own code, found the colourings valid up to 2026-12-12; the 2026-12-13 colourings (r = 16, 17, 23, 24) have so far been checked only by this project's checkers and an independent brute force. Also: the repository's checker programs, a checker written by a separate agent (for r ≤ 15), and the Lean 4 theorem prover for r = 11, 14, 15 and the superseded earlier r = 16 (4113) and r = 17 (4222) colourings. The current r = 16, 17, 23 and 24 colourings (4156, 4282, 12291, 12468) have no Lean proof and were checked by scripts only. The kernel-checked theorem states that no three equally spaced positions share a colour. The proofs use no `native_decide` and no extra axioms, and the whole build takes under 2 minutes.

## A small bonus: 48 lines in C^6
48 unit vectors in 6-dimensional complex space whose pairwise overlaps are all at most √7/6 ≈ 0.44096. They come from Gauss sums over the field with 7 elements plus the standard basis, and they have a symmetry group of order 252. The best value in the public "Game of Sloanes" table was 0.46254, and the best one we found anywhere was 0.46205. The construction belongs to a known family of character-sum codebooks; what is new is only that this member beats every value we found for this cell. Nothing has been submitted to the table yet.

## How this was done
AI agents (Anthropic's Claude models, run as autonomous coding agents) did the searches and wrote the certificates, the verifiers, the Lean proofs and the first draft of the paper. The 10-dimensional lattice construction is Ivanov and Glushkova's. The human author set the goals, chose which proposed targets to pursue, approved the rules and checked the literature. The rules were:
- a script, not an agent, decides validity;
- a result counts only after two independently written exact checkers accept it;
- the strongest claims go to a separate agent told to break them (done for 28,812, 21,609, R^11 and R^14; all verdicts HOLD, all run by AI agents, no human review yet).

Failed ideas are logged in the `dead.md` files.

**Data and code:** `prestige-geo/chrom/` (chromatic number), `review/` (review), `prestige-combo/records/` (colourings), `lean/` (Lean proofs), `paper/` (this paper and `check_numbers.py`).
