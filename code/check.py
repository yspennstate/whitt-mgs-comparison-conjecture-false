"""Exact checks for the M/G/s comparison paper.  Standard library only.

Part 1: the enclosure used in Theorem 1.4 (two servers, arrival rate 11/10).
Part 2: convex order of the two service laws.
Part 3: the constant J of Theorem 1.2 for mixtures of exponentials, and a
        comparison of the expansion with exact finite-chain values.
Part 4: J for Erlang service (the open problem on E_k).

All inequalities are decided in rational arithmetic; decimals are for display.
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement as multisets, product
from math import comb, factorial


def chain(servers, lam, probs, means, top):
    """Generator, killed on leaving {at most `top` customers}.

    A state is (number of customers, sorted classes of the jobs in service).
    Returns the states and, for each, (total outflow rate, {target: rate}).
    """
    k = len(probs)
    rates = [1 / a for a in means]
    states = [(n, ph) for n in range(top + 1)
              for ph in multisets(range(k), min(n, servers))]
    index = {x: i for i, x in enumerate(states)}
    rows = []
    for n, ph in states:
        row, total = {}, F(0)

        def move(m, new, rate):
            j = index[(m, tuple(sorted(new)))]
            row[j] = row.get(j, 0) + rate

        total += lam
        if n < servers:
            for b in range(k):
                move(n + 1, ph + (b,), lam * probs[b])
        elif n < top:
            move(n + 1, ph, lam)
        for pos, a in enumerate(ph):
            rest = ph[:pos] + ph[pos + 1:]
            total += rates[a]
            if n <= servers:
                move(n - 1, rest, rates[a])
            else:
                for c in range(k):
                    move(n - 1, rest + (c,), rates[a] * probs[c])
        rows.append((total, row))
    return states, rows


def solve(rows, rhs):
    """Solve (-Q) x = rhs exactly; rhs is a list of right-hand columns."""
    size = len(rows)
    eq = []
    for i, (total, row) in enumerate(rows):
        e = {j: -v for j, v in row.items()}
        e[i] = e.get(i, 0) + total
        eq.append([e, [col[i] for col in rhs]])
    users = [set() for _ in range(size)]
    for i, (e, _) in enumerate(eq):
        for j in e:
            users[j].add(i)
    for p in range(size - 1, -1, -1):          # highest level first
        e, b = eq[p]
        pivot = e[p]
        for i in [i for i in users[p] if i < p]:
            f, c = eq[i]
            factor = f.pop(p) / pivot
            for j, v in e.items():
                if j != p:
                    f[j] = f.get(j, 0) - factor * v
                    users[j].add(i)
            eq[i][1] = [x - factor * y for x, y in zip(c, b)]
    sol = [None] * size
    for p in range(size):
        e, b = eq[p]
        assert all(j <= p for j in e)
        sol[p] = [(b[c] - sum((v * sol[j][c] for j, v in e.items() if j != p),
                              F(0))) / e[p] for c in range(len(rhs))]
    cols = [[sol[i][c] for i in range(size)] for c in range(len(rhs))]
    for x, b in zip(cols, rhs):                # verify every original row
        for i, (total, row) in enumerate(rows):
            assert total * x[i] - sum((v * x[j] for j, v in row.items()),
                                      F(0)) == b[i]
    return cols


def enclosure(servers, lam, probs, means, top, slowest):
    """Rigorous bounds lo <= P(all servers busy) <= hi for the infinite queue.

    `slowest` is a mean B such that the services are dominated by
    exponentials of mean B.
    """
    states, rows = chain(servers, lam, probs, means, top)
    one = [F(1)] * len(states)
    busy = [F(int(n >= servers)) for n, _ in states]
    h, g = solve(rows, [one, busy])
    ratios = [g[i] / h[i] for i, (n, _) in enumerate(states) if n == top]
    low, high = min(ratios), max(ratios)
    assert 0 < low <= high < 1
    # M/M/s tail P(more than `top` customers) with mean service `slowest`.
    a = lam * slowest
    rho = a / servers
    assert rho < 1
    head = [a ** j / F(factorial(j)) for j in range(servers)]
    at_s = a ** servers / F(factorial(servers))
    norm = sum(head, F(0)) + at_s / (1 - rho)
    gamma = at_s * rho ** (top + 1 - servers) / (1 - rho) / norm
    return low, high + gamma * (1 - high)


def constant_j(servers, probs, means):
    """J = E min(S, R_(2) - R_(1)) for a finite mixture of exponentials."""
    m = sum(p * a for p, a in zip(probs, means))
    k = range(len(probs))
    total = F(0)
    for i, j in product(k, k):
        for ks in product(k, repeat=servers - 1):
            weight = probs[i] * probs[j]
            rate = F(0)
            for c in ks:
                weight *= probs[c] * means[c]
                rate += 1 / means[c]
            total += weight / ((1 / means[i] + rate) * (1 / means[j] + rate))
    return servers * total / m ** servers


def show(x):
    return f"{float(x):.9f}"


# Part 1 -----------------------------------------------------------------------
LAM, TOP, BETA = F(11, 10), 80, F(10001, 10000)
S = ([F(3, 7), F(4, 7)], [F(1, 5), F(8, 5)])
T = ([F(200, 533), F(333, 533)], [F(1, 1000), F(8, 5)])
BT = (T[0], [BETA * a for a in T[1]])
for law in (S, T):
    assert sum(law[0]) == 1
    assert sum(p * a for p, a in zip(*law)) == 1

s_lo, s_hi = enclosure(2, LAM, *S, TOP, F(8, 5))
t_lo, t_hi = enclosure(2, LAM, *T, TOP, F(8, 5))
b_lo, b_hi = enclosure(2, LAM, *BT, TOP, BETA * F(8, 5))
for name, lo, hi in (("S", s_lo, s_hi), ("T", t_lo, t_hi), ("bT", b_lo, b_hi)):
    print(f"{name:3s} {show(lo)} <= P(W>0) <= {show(hi)}")
assert F(39287, 100000) < s_lo and s_hi < F(39290, 100000)
assert F(39034, 100000) < t_lo and t_hi < F(39037, 100000)
assert F(39041, 100000) < b_lo and b_hi < F(39044, 100000)
assert s_lo - t_hi > F(1, 400)
assert s_lo - b_hi > F(12, 5000)
print("P(W_S>0) - P(W_T>0)  >", show(s_lo - t_hi))
print("P(W_S>0) - P(W_bT>0) >", show(s_lo - b_hi))

# Part 2 -----------------------------------------------------------------------
# Class 1/5 is replaced by 1/1000 or 8/5 with the same exponential factor.
u = F(1400, 1599)
assert u * F(1, 1000) + (1 - u) * F(8, 5) == F(1, 5)
assert F(3, 7) * u == F(200, 533)
assert F(3, 7) * (1 - u) + F(4, 7) == F(333, 533)
print("conditional mean coupling: ok")

# Part 3 -----------------------------------------------------------------------
for servers in (2, 3, 4):
    exp_law = ([F(1)], [F(1)])
    assert constant_j(servers, *exp_law) == F(1, servers)
    assert constant_j(servers, *S) > F(1, servers)
assert constant_j(2, *S) == F(1, 2) + F(16, 675)
print("J for S, s = 2:", constant_j(2, *S), " J for T:", show(constant_j(2, *T)))

for servers, top in ((2, 8), (3, 8)):
    j = constant_j(servers, *S)
    for lam in (F(1, 100), F(1, 1000)):
        lo, hi = enclosure(servers, lam, *S, top, F(8, 5))
        lead = lam ** servers / factorial(servers)
        slope_lo = (lo / lead - 1) / lam
        slope_hi = (hi / lead - 1) / lam
        print(f"s={servers} lambda={lam}: (P/lead - 1)/lambda in "
              f"[{show(slope_lo)}, {show(slope_hi)}], J - m = {show(j - 1)}")
        assert abs(slope_lo - (j - 1)) < 2 * lam
        assert abs(slope_hi - (j - 1)) < 2 * lam

# Part 4 -----------------------------------------------------------------------
def erlang_j(k, s):
    """J for gamma service with integer shape k and mean one."""
    tail = {j: F(k) ** j / factorial(j) for j in range(k)}
    loss = {j: F(k - j, k) * F(k) ** j / factorial(j) for j in range(k)}
    power = {0: F(1)}
    for _ in range(s - 1):
        new = {}
        for a, x in power.items():
            for b, y in loss.items():
                new[a + b] = new.get(a + b, 0) + x * y
        power = new
    rate = k * s
    total = F(0)
    for n, c in power.items():
        for r in range(n + 1):
            left = sum(tail[j] * F(factorial(j + r), rate ** (j + r + 1))
                       for j in tail)
            right = sum(tail[j] * F(factorial(j + n - r), rate ** (j + n - r + 1))
                        for j in tail)
            total += c * comb(n, r) * left * right
    return s * total


for s in (2, 3, 5):
    values = [erlang_j(k, s) for k in range(1, 13)]
    assert values[0] == F(1, s)
    assert all(a > b for a, b in zip(values, values[1:]))
print("J(E_k) decreasing for k <= 12, s = 2, 3, 5: ok")
print("all checks passed")
