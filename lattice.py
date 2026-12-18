"""Cumulants at every depth as zeta polynomials of bond lattices.

Run with Python 3.8+ and assertions enabled, in the directory containing
moments.py. All arithmetic is exact.

For a connected pairing D of 2n points let G_D be its crossing graph and
L(G_D) the lattice of partitions of the chords into sets connected by
crossings. The program verifies by direct enumeration, for n <= 6, that
  K_n(j) = sum over connected D of Z(L(G_D), j),   -1 <= j <= 4,
where Z(L, j) counts the chains 0 = x_0 <= x_1 <= ... <= x_j = 1 for
j >= 1, Z(L, 0) = [L is a point] and Z(L, -1) is the Moebius number.
At j = -1 these are the classical cumulants of the semicircle law.
"""
from itertools import combinations
from math import comb, factorial
from moments import moments, free
if not __debug__:
    raise RuntimeError("Run without -O")


def pairings(points):
    if not points:
        yield []
        return
    a = points[0]
    for i in range(1, len(points)):
        rest = points[1:i]+points[i+1:]
        for p in pairings(rest):
            yield [(a, points[i])]+p


def crossing_graph(D):
    return [[(a < c < b < d) or (c < a < d < b) for (c, d) in D] for (a, b) in D]


def connected(adj, block):
    block = list(block)
    seen, stack = {block[0]}, [block[0]]
    while stack:
        u = stack.pop()
        for v in block:
            if adj[u][v] and v not in seen:
                seen.add(v)
                stack.append(v)
    return len(seen) == len(block)


def set_partitions(items):
    if not items:
        yield []
        return
    first, rest = items[0], items[1:]
    for size in range(len(rest)+1):
        for others in combinations(rest, size):
            block = (first,)+others
            left = [x for x in rest if x not in others]
            for p in set_partitions(left):
                yield [block]+p


def zeta_values(adj, depths):
    """Z(L, j) for the bond lattice L of the connected graph adj."""
    n = len(adj)
    elements = [p for p in set_partitions(list(range(n)))
                if all(connected(adj, b) for b in p)]
    label = []
    for p in elements:
        lab = [0]*n
        for i, b in enumerate(p):
            for v in b:
                lab[v] = i
        label.append(lab)
    size = len(elements)

    def below(x, y):
        # x refines y
        return all(len({label[y][v] for v in b}) == 1 for b in elements[x])

    order = sorted(range(size), key=lambda x: -len(elements[x]))
    bottom, top = order[0], order[-1]
    leq = [[below(x, y) for y in range(size)] for x in range(size)]
    out = {}
    # chains from the bottom: vector of counts of x_0 <= ... <= x_i = y
    vec = [int(y == bottom) for y in range(size)]
    out[0] = int(size == 1)
    for j in range(1, max(depths)+1):
        vec = [sum(vec[x] for x in range(size) if leq[x][y]) for y in range(size)]
        out[j] = vec[top]
    # Moebius function mu(bottom, y), by increasing rank
    mu = {}
    for y in order:
        mu[y] = 1 if y == bottom else -sum(mu[x] for x in mu if leq[x][y] and x != y)
    out[-1] = mu[top]
    return [out[j] for j in depths]


def main():
    depths = list(range(-1, 5))
    N = 6
    cat = [comb(2*n, n)//(n+1) for n in range(N+1)]
    normal = [factorial(2*n)//(2**n*factorial(n)) for n in range(N+1)]
    # classical cumulants of the semicircle law, by inverting 'moments'
    semi = [0]
    for n in range(1, N+1):
        semi.append(0)
        semi[n] = cat[n]-moments(semi)[n]
    assert moments(semi) == cat and free(cat) == [0, 1]+[0]*(N-1)
    table = {-1: semi}
    k = [0, 1]+[0]*(N-1)
    for j in range(0, 5):
        table[j] = k
        k = free(moments(k))
    for n in range(1, N+1):
        total = [0]*len(depths)
        count = 0
        for D in pairings(list(range(2*n))):
            adj = crossing_graph(D)
            if not connected(adj, range(n)):
                continue
            count += 1
            for i, v in enumerate(zeta_values(adj, depths)):
                total[i] += v
        assert total == [table[j][n] for j in depths]
        print("n = %d: %d connected pairings, K_n(j) for j = -1..4:" % (n, count),
              *total, flush=True)


if __name__ == "__main__":
    main()
