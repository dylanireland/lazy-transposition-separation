"""Second program for the paper "Likelihood orders for random transpositions and random involutions".

Run:  python3 second_check.py        checks everything, Theorem 1.2(b) for n <= 24        (half a minute)
      python3 second_check.py 30     Theorem 1.2(b) for all n <= 30, as in the paper      (less than three minutes)

It shares no code with verify.py and never multiplies permutations. It works with symmetric functions: with power sums,
with products of complete homogeneous functions h_m, and with the irreducible characters. Whole numbers and fractions
only, nothing is rounded. The last line is CONFIRMED, or the program stops with an error.
"""
import math
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction as Q

LIMIT = int(sys.argv[1]) if len(sys.argv) > 1 else 24
T0 = time.time()


def say(*words):
    print('[%4.0f s]' % (time.time() - T0), *words)
    sys.stdout.flush()


def must(condition, name):
    if not condition:
        sys.exit('ERROR in ' + name)


def c(mu):
    """Sum of the contents of the partition mu."""
    return sum(m * (m - 1) // 2 - i * m for i, m in enumerate(mu))


def shapes(n):
    """All partitions of n, sorted by the sum of the contents, from (1, ..., 1) to (n)."""
    found, work = [], [((), n)]
    while work:
        small, left = work.pop()
        if left == 0:
            found.append(small[::-1])
        for k in range(small[-1] if small else 1, left + 1):
            if k == left or left >= 2 * k:
                work.append((small + (k,), left - k))
    return sorted(found, key=lambda mu: (c(mu), mu))


def tidy(parts):
    return tuple(sorted((k for k in parts if k), reverse=True))


def z(mu):
    """n!/z(mu) permutations have the cycle type mu."""
    return math.prod(k ** a * math.factorial(a) for k, a in Counter(mu).items())


# --- Lemma 2.2: the operator D in power sums and in the products of the h_m

def D(f):
    """Cut and join. f maps a cycle type to the coefficient of the product of the power sums."""
    g = defaultdict(Q)
    for mu, a in f.items():
        for i, k in enumerate(mu):
            rest = mu[:i] + mu[i + 1:]
            for j in range(1, k):
                g[tidy(rest + (j, k - j))] += a * Q(k, 2)
            for j, l in enumerate(rest[i:], i):
                g[tidy(rest[:j] + rest[j + 1:] + (k + l,))] += a * k * l
    return {mu: a for mu, a in g.items() if a}


def product(f, g):
    r = defaultdict(Q)
    for mu, a in f.items():
        for nu, b in g.items():
            r[tidy(mu + nu)] += a * b
    return r


def h(mu):
    f = {(): Q(1)}
    for m in mu:
        f = product(f, {nu: Q(1, z(nu)) for nu in shapes(m)})
    return f


def combination(row, table):
    r = defaultdict(Q)
    for nu, a in row.items():
        for mu, b in table[nu].items():
            r[mu] += a * b
    return {mu: a for mu, a in r.items() if a}


def rule(mu):
    """The coefficients of D h_mu in Lemma 2.2."""
    row = defaultdict(int)
    row[mu] += c(mu)
    for i, m in enumerate(mu):
        for j in range(i + 1, len(mu)):
            k = mu[j]
            rest = mu[:i] + mu[i + 1:j] + mu[j + 1:]
            for r in range(k):
                row[tidy(rest + (m + k - r, r))] += m + k - 2 * r
    return row


for n in range(2, 10):
    H = {mu: h(mu) for mu in shapes(n)}
    for mu in H:
        row = rule(mu)
        must(D(H[mu]) == combination({k: a for k, a in row.items() if a}, H), 'Lemma 2.2')
        must(sum(row.values()) == math.comb(n, 2), 'sum of the coefficients')
        must(all(c(nu) > c(mu) and a > 0 for nu, a in row.items() if nu != mu), 'signs and order')
say('Lemma 2.2 for n <= 9')

# --- Theorem 2.3 and formula (2.6): mixture, and the number of blocks as a number of missing coupons

for n in range(2, 8):
    H, N = {mu: h(mu) for mu in shapes(n)}, math.comb(n, 2)
    for p in (Q(1, 2), Q(2, 3)):
        law, weight = {(1,) * n: Q(1)}, {(1,) * n: Q(1)}
        for t in range(13):
            must(combination(weight, H) == law and min(weight.values()) >= 0, 'Theorem 2.3')
            for k in range(n):                              # k coupons are missing, there are k + 1 blocks
                must(sum(a for mu, a in weight.items() if len(mu) == k + 1) == math.comb(n - 1, k) * sum(
                    (-1) ** j * math.comb(n - 1 - k, j) * (1 - 2 * (1 - p) * Q(k + j, n - 1)) ** t for j in range(n - k)),
                    'number of blocks')
            moved, new = D(law), defaultdict(Q)
            stepped = {mu: p * law.get(mu, 0) + (1 - p) / N * moved.get(mu, 0) for mu in {*law, *moved}}
            law = {mu: a for mu, a in stepped.items() if a}
            for mu, a in weight.items():
                new[mu] += p * a
                for nu, b in rule(mu).items():
                    new[nu] += (1 - p) / N * a * b
            weight = {mu: a for mu, a in new.items() if a}
say('mixture over Young subgroups and number of blocks for n <= 7, p = 1/2 and 2/3, t <= 12')

# --- Theorem 1.2(b): walk without holding


def partial_fractions(n, order):
    """For every nu: {v: R(v)} such that the coefficient of h_nu in g(D) h_1^n is the sum of R(v) g(v)."""
    waiting = {mu: defaultdict(int) for mu in order}
    for nu in order:
        entries, x, R = waiting.pop(nu), c(nu), {}
        if nu == (1,) * n:
            R[x] = 1
        else:
            must(entries.pop(x, 0) == 0, 'simple poles')
            for v, a in entries.items():
                R[v], remainder = divmod(a, v - x)
                must(remainder == 0, 'whole numbers')
            R[x] = -sum(R.values())
        yield nu, R
        for mu, a in rule(nu).items():
            if mu != nu:
                target = waiting[mu]
                for v, r in R.items():
                    target[v] += a * r


def twice_joined(mu):
    def once(nu):
        return {tidy(nu[:i] + nu[i + 1:j] + nu[j + 1:] + (nu[i] + nu[j],)) for j in range(len(nu)) for i in range(j)}
    return {b for a in once(mu) for b in once(a)}


for n in range(4, LIMIT + 1):
    order = shapes(n)
    chain = dict.fromkeys(order, 0)
    for nu, R in partial_fractions(n, order):
        if c(nu) > 0:
            must(sum(r * v ** (n - 3) for v, r in R.items() if v > 0) >= 0, 'nonnegative coefficients at t = n-3')
        for mu in rule(nu):
            if mu != nu:
                chain[mu] = max(chain[mu], chain[nu] + 1)
    m = next(k for k in range(n + 1) if (k + 1) * (k + 2) // 2 > n)
    must(chain[n, ] == m * (m * m - 1) // 3 + m * (n - m * (m + 1) // 2) and chain[n, ] ** 2 < n ** 3, 'length of the longest chain')
    # t <= n-4: number of t-tuples of transpositions with a given product, by the last transposition
    row = {}
    for mu in order:
        d = defaultdict(int)
        for i, k in enumerate(mu):
            rest = mu[:i] + mu[i + 1:]
            for j in range(1, k // 2 + 1):
                d[tidy(rest + (j, k - j))] += k if 2 * j < k else j
            for j in range(i, len(rest)):
                d[tidy(rest[:j] + rest[j + 1:] + (k + rest[j],))] += k * rest[j]
        row[mu] = list(d.items())
    pairs = [(mu, nu) for mu in order for nu in twice_joined(mu)]
    count = {mu: int(len(mu) == n) for mu in order}
    for t in range(n - 3):
        must(all(count[mu] >= count[nu] for mu, nu in pairs), 'small times')
        count = {mu: sum(a * count[nu] for nu, a in row[mu]) for mu in order}
    if n % 4 == 0 or n == LIMIT:
        say('Theorem 1.2(b) for n <= %d (%d cycle types)' % (n, len(order)))


# --- characters from the numbers of ways to put cycles into boxes, by orthogonalization

def ways(boxes, cycles):
    state = {boxes: 1}
    for k in cycles:
        new = defaultdict(int)
        for b, a in state.items():
            for i, room in enumerate(b):
                if room >= k:
                    new[b[:i] + (room - k,) + b[i + 1:]] += a
        state = new
    return sum(state.values())


def characters(n):
    order, X = shapes(n), {}
    size = {mu: Q(1, z(mu)) for mu in order}
    for la in reversed(order):
        f = {mu: ways(la, mu) for mu in order}
        g = dict(f)
        for chi in X.values():
            k = sum(size[mu] * f[mu] * chi[mu] for mu in order)
            if k:
                for mu in order:
                    g[mu] -= int(k) * chi[mu]
        must(sum(size[mu] * g[mu] ** 2 for mu in order) == 1 and g[(1,) * n] > 0, 'orthogonalization')
        X[la] = g
    return X


def negative_times(A, start):
    """All t >= start for which the sum of A[v] v^t is negative; the string 'for ever' if that never ends."""
    result = []
    for parity in (0, 1):
        B = defaultdict(int)
        for v, a in A.items():
            if v:
                B[abs(v)] += a if v > 0 or parity == 0 else -a
        big = sorted((v for v in B if B[v]), reverse=True)
        t = start + (start + parity) % 2
        while big:
            terms = [B[v] * v ** t for v in big]
            if sum(terms) + (A.get(0, 0) if t == 0 else 0) < 0:
                result.append(t)
            if abs(terms[0]) > sum(map(abs, terms[1:])) + abs(A.get(0, 0)):
                if terms[0] < 0:
                    return 'for ever'
                break
            t += 2
    return sorted(result)


CHI = {n: characters(n) for n in range(3, 13)}
say('characters for n <= 12')

# --- Theorem 1.3: the two numbers of tuples of n-2 transpositions, from the characters

for n in range(8, 13):
    number = {mu: Q(sum(chi[(1,) * n] * chi[mu] * c(la) ** (n - 2) for la, chi in CHI[n].items()), math.factorial(n))
              for mu in ((n - 1, 1), tidy((n - 6, 2, 2, 2)))}
    m, (one, other) = n - 6, number.values()
    must(one == (n - 1) ** (n - 3) and one < other, 'Theorem 1.3')
    must(other == Q(math.factorial(m + 4), math.factorial(m - 1)) * m ** (m - 2)
         * (Q(12 * m * m, m + 2) + Q(25, 2) + Q(m * m * (m - 1), 24)), 'formula (4.1)')
say('Theorem 1.3 for n = 8, ..., 12')

# --- Section 5: the critical holding probability for small n

for n in range(3, 12):
    N, one, half = math.comb(n, 2), (1,) * n, ((n + 1) // 2, n // 2)
    critical = Q(n + 2, 5 * n - 2) if n % 2 == 0 else Q(n + 3, 5 * n + 3)
    for p, least in ((critical, True), (critical - Q(1, 1000), False)):
        a, b = p.numerator, p.denominator
        less = {}
        for mu in shapes(n)[1:] + [one]:
            if mu != (n,):
                A = defaultdict(int)
                for la, chi in CHI[n].items():
                    A[a * N + (b - a) * c(la)] += chi[one] * (chi[mu] - chi[n, ])
                times = negative_times(A, 0)
                if times:
                    less[mu] = times
        must(less == {} if least else less.get(half) == 'for ever', 'critical holding probability, n = %d' % n)
say('holding probability (n+2)/(5n-2) for even n and (n+3)/(5n+3) for odd n, n <= 11: critical for the n-cycles')

# --- Section 6: the involution walk with p = 1/2 at all times

for n in (4, 6, 8, 10, 12):
    k, one = n // 2, (1,) * n
    eigenvalue = {la: sum(Q(math.comb(k, s), 2 ** k) * Q(chi[(2,) * s + (1,) * (n - 2 * s)], chi[one]) for s in range(k + 1))
                  for la, chi in CHI[n].items()}
    for t in range(12):
        value = sum(chi[one] * chi[n, ] * eigenvalue[la] ** t for la, chi in CHI[n].items())
        must(value == sum((-1) ** i * math.comb(n - 1, i) * Q(math.comb(k - 1, i), math.comb(n - 1, i)) ** t for i in range(n)),
             'value at the n-cycles')
    scale = 1
    for x in eigenvalue.values():
        scale = scale * x.denominator // math.gcd(scale, x.denominator)
    less = {}
    for mu in shapes(n):
        if mu != (n,):
            A = defaultdict(int)
            for la, chi in CHI[n].items():
                A[int(eigenvalue[la] * scale)] += chi[one] * (chi[mu] - chi[n, ])
            times = negative_times(A, 1)
            if times:
                less[mu] = times
    must(less == ({(3, 1): 'for ever'} if n == 4 else {(n - 1, 1): [2]}), 'involution walk, n = %d' % n)
say('involution walk, p = 1/2, n = 6, 8, 10, 12: the n-cycles are least likely at all times except t = 2')
print('CONFIRMED')
