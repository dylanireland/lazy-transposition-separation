# Likelihood orders for random transpositions and random involutions

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

The paper is on Hexagon: [hexagon:2612.10702](https://hexagonmath.org/2612.10702).

Shuffle a deck by exchanging two random cards again and again. In the long run all orders of the deck are equally
likely. Which orders are ahead on the way there, and which ones are behind? M. Bernstein studied this question
[1, 2, 3], partly together with P. Diaconis and I. M. Isaacs. The paper in this repository, [paper.tex](paper.tex),
answers several of the questions that were left open.

## Cycles

Every order of the deck falls apart into cycles. A card that lies in its own place is a cycle of length 1. Two cards
that have changed places form a cycle of length 2, and so on. If a, b and c lie in a circle, each in the place of the
next one, this is a cycle of length 3. How likely an order is depends only on the lengths of its cycles.

An example: four cards, and in each step nothing happens with probability 1/2. The table shows how likely a single
order of each kind is, compared with a perfectly shuffled deck (1 means: as likely as there).

| steps | 1+1+1+1 (start) | 2+1+1 | 3+1 | 2+2 | 4 |
| --- | --- | --- | --- | --- | --- |
| 1 | 12 | 2 | 0 | 0 | 0 |
| 2 | 7 | 2 | 1/2 | 1/3 | 0 |
| 3 | 9/2 | 16/9 | 3/4 | 1/2 | 2/9 |

## Questions and answers

1. *Can an order become more likely if two of its cycles are joined to one?* In 2015 Bernstein conjectured that this
   never happens if the shuffle is lazy enough, that is, if in each step it does nothing with a certain probability.
   This is true if that probability is at least 1/2. The step from the known theorem below to this answer is short.
2. *And if the shuffle is never lazy?* Then only one half of all orders is possible after an even number of steps, and
   the other half after an odd number, so one compares only orders of the same half. The answer is still no if the
   number of steps is at least n^(3/2) for
   n cards, and for any number of steps if n is at most 30. For more cards and fewer steps this is open. In
   particular, in all these cases a single cycle of length n is the least likely kind of order in its half.
3. *Is there a complete ranking: first the orders with more cycles of length 1, then those with more cycles of
   length 2, and so on?* Bernstein conjectured this from step n-2 on for the shuffle that is never lazy. It is false
   for every n from 8 on. For 8 cards and 6 steps, 17760 sequences of exchanges lead to a given order of the kind
   2+2+2+2, but only 16807 to one of the kind 7+1.
4. *Is the traditional laziness enough?* If each hand takes a random card, nothing happens with probability 1/n. For
   n at least 4 this is not enough: after n-1 steps the single cycles are not the least likely orders.
5. *What if many disjoint pairs of cards change places in one step?* This is the involution walk. Two conjectures of
   Bernstein on it are false after 2 steps for every even n from 4 on.

## What was known

The first answer uses a theorem that is not ours. If the shuffle does nothing with probability at least 1/2, then at
every time the deck looks as if somebody had divided the cards into groups at random and had shuffled every group
perfectly. G. White [4] found this in 2019 for the probability 1/2. A. Vázquez Velasco [5] proved it on 22 December
2026 for all probabilities from 1/2 on and for continuous time, and derived that a single cycle of length n is always
the least likely kind of order, with an exact formula for the separation distance. This answered a question of L.
Teyssier [6]. The paper contains a short proof of the theorem with other methods, because the rest builds on it.

In a later and independent preprint of 25 December 2026, Y. Shmalo [8] proved by another method that in continuous time
joining two cycles never makes an order more likely. This is the continuous-time part of Theorem 1.1 of the paper.

For a large number of steps, of the order n^2, the first three questions had been answered by Bernstein [2].

For shuffles that exchange only neighboring cards, G. White [7] proved a theorem of the same kind in 2016, with another
order (the weak Bruhat order). It neither contains the first answer nor follows from it.

## Check it

    python3 verify.py

This needs Python 3.8 or later and no other packages, and it takes a few seconds. The last line has to be CONFIRMED.
The program multiplies permutations and starts from the rules of the shuffles.

    python3 second_check.py

This takes about half a minute and shares no code with the first program. It works with symmetric functions. The
theorem for up to 30 cards in the second answer rests on this program:

    python3 second_check.py 30

goes through the whole range and takes less than three minutes. They
compute with whole numbers and fractions, without rounding. All other theorems of the paper have proofs that can be
read without the programs, except for a finite list of numbers for 8 to 18 cards in the third answer.

## What stays open

- The second question for more than 30 cards and fewer than n^(3/2) steps.
- How lazy does the shuffle have to be so that the single cycles are always behind? For 3 to 11 cards the paper gives
  the exact answer, for example 5/19 for 8 cards. Is the same formula right for all n?
- From which step on is the complete ranking of the third question right?

How the work was made is stated in the Acknowledgments of the paper.

## References

1. M. Bernstein, [Random walks on the symmetric group, likelihood orders, and
   involutions](https://purl.stanford.edu/nq429dc5643), Ph.D. thesis, Stanford University, 2015.
2. M. Bernstein, [Likelihood orders for the p-cycle walks on the symmetric group](https://doi.org/10.37236/7373),
   *Electronic Journal of Combinatorics* 25(1) (2018), P1.25.
3. M. Bernstein, [A random walk on the symmetric group generated by random
   involutions](https://arxiv.org/abs/1606.09588v2), *Electronic Journal of Probability* 23 (2018), no. 26.
4. G. White, [A strong stationary time for random transpositions](https://arxiv.org/abs/1910.00770), preprint, 2019.
5. A. Vázquez Velasco, [Exact separation for continuous-time random
   transpositions](https://github.com/aadrianvv/kiwi-math-slopdrop/blob/76ef33ca693affbf0827a8017a064d3c7183d79b/results/analysis-probability-and-optimization/s0100-random-transpositions-exact-separation/PROOF.md),
   result S0100 of the collection kiwi-math-slopdrop, 22 December 2026. Seen on 24 December 2026; on 1 January 2027 the
   repository was no longer available.
6. L. Teyssier, [Every cutoff profile is possible](https://arxiv.org/abs/2509.23069), *Electronic Journal of
   Probability* 31 (2026), 1-17, Question 5.2.
7. G. White, [The weak Bruhat order for random walks on Coxeter groups](https://arxiv.org/abs/1611.04098), preprint,
   2016, Theorems 1 and 21.
8. Y. Shmalo, [Merging cycles in the random transposition walk](https://zenodo.org/records/25626096), preprint, Zenodo,
   25 December 2026.

The paper has the full list of references.

## License and citation

Programs: MIT License. Paper and text: CC BY 4.0. See [LICENSE](LICENSE) and [LICENSE-TEXT.md](LICENSE-TEXT.md). To
cite this work, use [CITATION.cff](CITATION.cff) or the "Cite this repository" button on GitHub.
