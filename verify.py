"""Checks for the paper "Likelihood orders for random transpositions and random involutions".

Run:  python3 verify.py      (Python 3.8 or later, no packages, less than a minute)

The program starts from the definitions of the walks: it multiplies permutations. All numbers are whole numbers or
fractions, nothing is rounded. The last line is CONFIRMED, or the program stops with an error.

Permutations with the same cycle lengths always have the same probability. So a law on the permutations of n cards is
stored as one number for every cycle type, and a cycle type is a tuple of lengths such as (3, 1, 1).
"""
import time
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import comb, factorial

START = time.time()


def report(text):
    print('%5.1f s  %s' % (time.time() - START, text), flush=True)


def check(true, what):
    if not true:
        raise SystemExit('ERROR: ' + what)


# ----- permutations and cycle types

def types(n, largest=None):
    """All cycle types of permutations of n cards."""
    if n == 0:
        yield ()
        return
    for k in range(min(n, largest or n), 0, -1):
        for rest in types(n - k, k):
            yield (k,) + rest


def example(t):
    """A permutation with cycle type t, as the tuple of the images of 0, 1, 2, ..."""
    g, first = [], 0
    for k in t:
        g += [first + (i + 1) % k for i in range(k)]
        first += k
    return tuple(g)


def cycle_type(g):
    seen, lengths = set(), []
    for i in range(len(g)):
        k = 0
        while i not in seen:
            seen.add(i)
            i = g[i]
            k += 1
        if k:
            lengths.append(k)
    return tuple(sorted(lengths, reverse=True))


def transposition(n, pairs):
    """The permutation that exchanges the two cards of every pair."""
    g = list(range(n))
    for i, j in pairs:
        g[i], g[j] = j, i
    return tuple(g)


def one_step(n, steps):
    """steps: list of (weight, permutation). table[s][q] = weight of all steps from the example of type s to type q."""
    table = {}
    for s in types(n):
        g, row = example(s), {}
        for weight, h in steps:
            q = cycle_type([g[x] for x in h])
            row[q] = row.get(q, 0) + weight
        table[s] = row
    return table


def laws(n, table):
    """The laws at the times 0, 1, 2, ... of the walk that starts at the identity, up to a common factor."""
    law = {s: int(len(s) == n) for s in table}
    while True:
        yield law
        law = {s: sum(w * law[q] for q, w in row.items()) for s, row in table.items()}


def transposition_steps(n, a, b):
    """Holding probability a/b. The weights have the sum b * binom(n,2)."""
    steps = [(b - a, transposition(n, [pair])) for pair in combinations(range(n), 2)]
    return steps + [(a * comb(n, 2), tuple(range(n)))]


def joined(s):
    """All types that arise from s by joining two cycles."""
    return {tuple(sorted(s[:i] + s[i + 1:j] + s[j + 1:] + (s[i] + s[j],), reverse=True))
            for i, j in combinations(range(len(s)), 2)}


def more_short_cycles(s):
    """Sorting key: the first type in the cycle lexicographic order comes first."""
    return [-s.count(k) for k in range(1, sum(s) + 1)]


# ----- comparison at all times at once, with characters

@lru_cache(maxsize=None)
def without_strip(shape, k):
    """Remove a border strip of k boxes in all ways: list of (sign, smaller shape)."""
    rows = len(shape)
    beads = [shape[i] + rows - 1 - i for i in range(rows)]
    result = []
    for b in beads:
        if b >= k and b - k not in beads:
            jumped = sum(b - k < x < b for x in beads)
            new = sorted([x for x in beads if x != b] + [b - k], reverse=True)
            smaller = tuple(new[i] - (rows - 1 - i) for i in range(rows))
            result.append((-1 if jumped % 2 else 1, tuple(x for x in smaller if x)))
    return result


@lru_cache(maxsize=None)
def character(shape, s):
    """Value of the irreducible character at the cycle type s (rule of Murnaghan and Nakayama)."""
    if not s:
        return 1
    return sum(sign * character(rest, s[1:]) for sign, rest in without_strip(shape, s[0]))


def content(shape):
    return sum(column - row for row, length in enumerate(shape) for column in range(length))


def times_behind(n, s, q, start=0):
    """Walk without holding: ALL times t >= start of the right parity at which s is less likely than q.

    n! times the difference of the numbers of t-tuples is the sum of coefficient[v] * v^t. For each v > 0 the value -v has
    the same coefficient up to the sign of s, so the terms with v > 0 decide. They are added up for t = start, start + 2, ...
    until the first term is larger than all others together. From then on it wins for ever.
    """
    coefficient = {}
    for shape in types(n):
        v = content(shape)
        if v >= 0:
            c = character(shape, (1,) * n) * (character(shape, s) - character(shape, q))
            coefficient[v] = coefficient.get(v, 0) + c
    zero = coefficient.pop(0, 0)
    values = sorted((v for v in coefficient if coefficient[v]), reverse=True)
    t = start + (start + n - len(s)) % 2
    behind = []
    while True:
        terms = [coefficient[v] * v ** t for v in values]
        if 2 * sum(terms) + (zero if t == 0 else 0) < 0:
            behind.append(t)
        if not terms or abs(terms[0]) > sum(abs(x) for x in terms[1:]):
            check(not terms or terms[0] > 0, 'type %s is behind type %s for ever' % (s, q))
            return behind
        t += 2


# ----- Theorem 1.1 and the separation distance (Section 2): holding probability at least 1/2

for n in range(2, 12):
    joins = [(s, q) for s in types(n) for q in joined(s)]
    for a, b in ((1, 2), (3, 5), (9, 10)):
        table = one_step(n, transposition_steps(n, a, b))
        missing = {n - 1: Fraction(1)}                  # law of the number of coupons that the collector still needs
        draw = Fraction(2 * (b - a), b)                 # probability that a coupon is drawn in one step
        for t, law in zip(range(41), laws(n, table)):
            check(all(law[s] >= law[q] for s, q in joins), 'joining two cycles, n = %d, t = %d' % (n, t))
            total = (b * comb(n, 2)) ** t
            separation = 1 - Fraction(factorial(n) * min(law.values()), total)
            check(min(law.values()) == law[n, ], 'the n-cycles are least likely')
            check(separation == 1 - missing.get(0, 0), 'separation distance and collector')
            new = {}
            for k, probability in missing.items():
                success = draw * Fraction(k, n - 1)
                new[k] = new.get(k, 0) + probability * (1 - success)
                if k:
                    new[k - 1] = new.get(k - 1, 0) + probability * success
            missing = new
report('holding probability 1/2, 3/5, 9/10, n <= 11, t <= 40: joining two cycles never makes a permutation more likely;')
print('         the separation distance is the probability that a collector of n-1 coupons is not finished')

law = [F for t, F in zip(range(5), laws(4, one_step(4, transposition_steps(4, 1, 2))))]
check([[Fraction(24 * law[t][s], 12 ** t) for s in ((1, 1, 1, 1), (2, 1, 1), (3, 1), (2, 2), (4,))] for t in (1, 2, 3)]
      == [[12, 2, 0, 0, 0], [7, 2, Fraction(1, 2), Fraction(1, 3), 0],
          [Fraction(9, 2), Fraction(16, 9), Fraction(3, 4), Fraction(1, 2), Fraction(2, 9)]], 'Table 1')

# ----- Theorem 1.2: no holding, permutations of equal sign, all times

for n in range(3, 15):
    pairs = {(s, r) for s in types(n) for q in joined(s) for r in joined(q)}
    check(not any(times_behind(n, s, r) for s, r in pairs), 'walk without holding, n = %d' % n)
report('no holding, n <= 14, ALL times: joining cycles never makes a permutation of the same sign more likely')

# ----- Theorem 1.3: the cycle lexicographic order without holding

last_failure = {}
for n in range(3, 18):
    order = sorted(types(n), key=more_short_cycles)
    failures = set()
    for sign in (0, 1):
        same = [s for s in order if (n - len(s)) % 2 == sign]
        for s, q in zip(same, same[1:]):                # neighbors in the order are enough
            failures.update(times_behind(n, s, q, n - 2))
    if failures:
        last_failure[n] = max(failures)
check(list(last_failure.items()) == list(zip(range(8, 18), (6, 7, 9, 10, 12, 14, 17, 19, 22, 24))), 'last failures')
report('no holding: from time n-2 on the cycle lexicographic order always holds for n <= 7. For n = 8 to 17')
print('         it fails for the last time at the times', ', '.join(map(str, last_failure.values())))


def tuples_for(m):
    """Formula (4.1): number of (m+4)-tuples of transpositions with a given product of type (m, 2, 2, 2)."""
    bracket = Fraction(12 * m * m, m + 2) + Fraction(25, 2) + Fraction(m * m * (m - 1), 24)
    return m ** (m - 1) * (m + 1) * (m + 2) * (m + 3) * (m + 4) * bracket


for n in range(8, 13):
    table = one_step(n, transposition_steps(n, 0, 1))
    law = next(F for t, F in enumerate(laws(n, table)) if t == n - 2)
    other = tuple(sorted((n - 6, 2, 2, 2), reverse=True))
    check(law[n - 1, 1] == (n - 1) ** (n - 3) and law[other] == tuples_for(n - 6), 'numbers of tuples, n = %d' % n)
    check(law[n - 1, 1] < law[other], 'Theorem 1.3, n = %d' % n)
    if n == 8:
        print('         n = 8, 6 transpositions: %d ways to type (7,1), %d ways to type (2,2,2,2)' % (law[7, 1], law[other]))
check(all(tuples_for(m) > (m + 5) ** (m + 3) for m in range(2, 200)), 'formula (4.1) against (n-1)^(n-3)')
check(all(8 * tuples_for(m) >= 9 * (m + 5) ** (m + 3) for m in range(5, 13)), 'the quotient is at least 9/8 for n = 11 to 18')
report('no holding, 8 <= n <= 205: the cycle lexicographic order fails at time n-2')

# ----- Theorem 1.4: holding probability 1/n

for n in range(4, 12):
    a, b = (n + 1) // 2, n // 2
    law = next(F for t, F in enumerate(laws(n, one_step(n, transposition_steps(n, 1, n)))) if t == n - 1)
    # a holding step has the weight binom(n,2), and each transposition has the weight n-1
    check(law[n, ] == n ** (n - 2) * (n - 1) ** (n - 1), 'n-cycles at time n-1')
    ways = Fraction(comb(n - 2, a - 1) * a ** a * b ** b, a * a * b * b)
    check(law[a, b] == (n - 1) * comb(n, 2) * (n - 1) ** (n - 2) * ways, 'two cycles at time n-1')
    check(law[a, b] < law[n, ], 'Theorem 1.4, n = %d' % n)
for n in range(4, 300):
    a, b = (n + 1) // 2, n // 2
    quotient = Fraction((n - 1) * comb(n - 2, a - 1) * a ** a * b ** b, 2 * n * a * a * b * b * n ** (n - 4))
    check(quotient <= (Fraction(3, 4) if n % 2 else Fraction(n - 1, n)), 'the bounds for the quotient')
report('holding probability 1/n, 4 <= n < 300: at time n-1 the n-cycles are not least likely')

# ----- Theorem 6.2: the involution walk


def matchings(cards):
    if not cards:
        yield ()
        return
    for i in range(1, len(cards)):
        for rest in matchings(cards[1:i] + cards[i + 1:]):
            yield ((cards[0], cards[i]),) + rest


def involution_steps(n, a, b):
    """Choose a perfect matching, drop each pair with probability a/b. Weights with the sum (number of matchings) * b^(n/2)."""
    weight = {}
    for matching in matchings(tuple(range(n))):
        for size in range(n // 2 + 1):
            for kept in combinations(matching, size):
                g = transposition(n, kept)
                weight[g] = weight.get(g, 0) + a ** (n // 2 - size) * (b - a) ** size
    return [(w, g) for g, w in weight.items()]


for n in (4, 6, 8):
    for a, b in ((1, 2), (n, 2 * n - 1), (3, 5), (1, 5)):
        table = one_step(n, involution_steps(n, a, b))
        first, second = [F for t, F in zip(range(3), laws(n, table))][1:]
        check(first[(3,) + (1,) * (n - 3)] == 0 < first[(2, 2) + (1,) * (n - 4)], 'the order at time 1')
        check((second[n - 1, 1] < second[n, ]) == (Fraction(a, b) < Fraction(n, 2 * n - 1)), 'Theorem 6.2, n = %d' % n)
        check((second[n - 1, 1] == second[n, ]) == (Fraction(a, b) == Fraction(n, 2 * n - 1)), 'equality in Theorem 6.2')
table = one_step(4, involution_steps(4, 1, 2))
for t, law in zip(range(41), laws(4, table)):
    if t:
        check(1 - Fraction(24 * min(law.values()), 12 ** t) == Fraction(2, 2 ** t), 'separation distance for n = 4')
        check(min(law.values()) == law[3, 1] and 1 - Fraction(24 * law[4, ], 12 ** t) == Fraction(3, 3 ** t), 'n = 4')
report('involution walk, n = 4, 6, 8: at time 2 type (n-1,1) is less likely than the n-cycles exactly for p < n/(2n-1);')
print('         for n = 4 and p = 1/2 the separation distance is 2^(1-t) and not 3^(1-t)')
print('CONFIRMED')
