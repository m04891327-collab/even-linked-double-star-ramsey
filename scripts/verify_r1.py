"""Run from any directory with standard Python 3.10+ and assertions enabled."""
from itertools import combinations
from random import Random
from probe_small_cases import blocks, monochromatic, opposite, ramsey, run


def independent(graph, n, m, p):
    """Generic tree injection, no twin reduction or leaf-union criterion."""
    parent = [-1] + list(range(2*p-1)) + [0]*n + [2*p-1]*m
    degree = [parent.count(i) + (i != 0) for i in range(len(parent))]
    for rows in (graph, opposite(graph)):
        image = []

        def extend(used):
            i = len(image)
            if i == len(parent):
                return True
            candidates = (1 << len(rows))-1 if i == 0 else rows[image[parent[i]]]
            candidates &= ~used
            while candidates:
                bit = candidates & -candidates
                candidates ^= bit
                v = bit.bit_length()-1
                if rows[v].bit_count() < degree[i]:
                    continue
                image.append(v)
                if extend(used | bit):
                    return True
                image.pop()
            return False

        if extend(0):
            return True
    return False


def check_search():
    rng = Random(411)
    # Compare all 1024 labelled K5 colourings using a four-vertex path.
    pairs = list(combinations(range(5), 2))
    for mask in range(1 << len(pairs)):
        rows = [0]*5
        for i, (u, v) in enumerate(pairs):
            if mask >> i & 1:
                rows[u] |= 1 << v
                rows[v] |= 1 << u
        assert bool(monochromatic(rows, 1, 1, 1)) == independent(rows, 1, 1, 1)
    for n, m, p in [(2, 2, 2), (3, 2, 2), (2, 2, 3)]:
        for _ in range(80):
            size = rng.randrange(n+m+2*p-1, n+m+2*p+4)
            rows = [0]*size
            for u, v in combinations(range(size), 2):
                if rng.getrandbits(1):
                    rows[u] |= 1 << v
                    rows[v] |= 1 << u
            assert bool(monochromatic(rows, n, m, p)) == independent(rows, n, m, p)
    for x, y in [(7, 7), (11, 5)]:
        rows = blocks(x, y)
        assert all(row.bit_count() == (x-1 if i < x else y-1)
                   for i, row in enumerate(rows))


def differences(n, m, p, t, extra):
    a, b = n+2*p-t-1, n+t-1+extra
    first = b*(b-m-t+2) - a*(m+t-1)
    last = (b-2*t+3)*(m+t) - (t-1)*(a-1)
    return first, last


def audit():
    assert [ramsey(n, 2, 5) for n in range(3, 7)] == [21, 22, 23, 24]
    assert differences(10, 2, 6, 5, 0)[1] == -11
    assert differences(9, 2, 6, 5, 1)[1] == -7
    for p in range(4, 45):
        for m in range(2, p+2):
            for t in range(2, p):
                for extra in (0, 1):
                    n = 2*m+p-extra
                    first, last = differences(n, m, p, t, extra)
                    assert first == (4*m+(p-t)**2+3*p+t-2
                                     + extra*(m+t-1))
                    assert last == (2*m*m+m*(p-t+4)-p*(2*t-3)+3*t-2
                                    + extra*(t-1))
                    if m >= p-3:
                        assert last > 0 and n+t-1+extra-3*t+5 >= 0
                    if extra == 0:
                        assert differences(n+1, m, p, t, 0)[1] == last+m+1
            for n in sorted({m, m+1, 2*m+p-3, 2*m+p-2, 2*m+p-1, 2*m+p, 3*p}):
                order = ramsey(n, m, p)
                w = order-n-3
                assert w == max(n+2*p-4, 2*m+3*p-4)
                assert (w >= 4*p-4) == (n >= 2*p or 2*m >= p)
                assert (ramsey(n+2, m, p-1) <= order) == (n <= 2*m+p-2)
                for b in range(p-2, 2*p-2):
                    assert w-b >= 2*m+p-1 and w-(2*p-2) >= 2*m
                    assert (w-b+1 >= 3*p-4) == (b <= w-3*p+5)
                    if b == p-2:
                        assert w-b >= m+2*p-1
    assert list(range(2, 5-2)) == [2]
    assert [m for m in range(2, 5) if m <= 4-3] == []


def verify_theorem_bounds():
    for p in range(5, 65):
        for m in range(2, p-2):
            threshold = 6*p+4*m-6
            for n in (threshold, threshold+1, threshold+71, 100*p):
                assert ramsey(n, m, p) == 2*n+2*p-1
                h, w = m+2*p-2, n+2*p-4
                assert w >= 4*h-2 and (w-1) > 4*(h-1)
                for j in (1, 2, 3):
                    assert 1 <= 2*p-j and m+2*p-j <= h+1
                assert n+1+p-2+1 == n+p and w-(p-3)+1 == n+p
                assert h+1 >= m+p and n+1 >= m+p
                for k in range(m+p+2):
                    a, b = n+p-1+k, n+p-1-k
                    if k >= p+m:
                        assert p+k-2 >= 2*p+m-2 and a-(2*p-1+m) >= n
                        continue
                    t = max(1, p-k)
                    q = 2*p-t-1
                    assert 1 <= q <= p+k-1 and a-q >= n and q+t+1 == 2*p
                    if k == 0:
                        assert a == b and b >= 4*(m+p-2)
                    else:
                        assert a+b <= 3*b and b-2*(m+t-2) >= 3*(m+p-1)
                        assert b*(b-2*(m+t-2)) >= (a+b)*(p+m-1)
                        assert a-p >= n and p+m-(p-1) >= m


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so all checks execute.")
    audit()
    verify_theorem_bounds()
    check_search()
    run()
    print("PASS: arithmetic, independent embedding checks, constructions and probes.")
