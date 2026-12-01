"""Verify the R2 arithmetic and rerun the R1 test suite. Python 3.10+."""
from functools import lru_cache
from itertools import combinations
from pathlib import Path
from random import Random
from subprocess import run
from sys import executable

from probe_small_cases import ramsey


def degree_bounds(n, m, p):
    M = max(n, 2*m+p)
    order = ramsey(n, m, p)
    # Above the greedy threshold all inequalities increase with k. Check
    # the first and last feasible k as well as every nontrivial interior k.
    lo = (M-n+1)//2
    hi = M+p-1
    k_values = [*range(lo, min(hi, m+p)+1)]
    if hi > m+p:
        k_values.append(hi)
    for k in k_values:
        a, b, d = n+p-1+k, M+p-1-k, p+k-1
        assert a+b+1 == order and a >= b >= 0 and a-n == d
        if k >= m+p:
            assert d-1 >= m+2*p-2 and a-(m+2*p-1) >= n
        elif k >= p:
            z = m+p-k
            assert 1 <= z <= m and b >= m+p+z-1 > 2*(z-1)
            assert b-2*z+3 >= k+2 and a <= b+2*k
            assert b*(b-z+2) > a*(z-1)
            assert d-1-(k-p) == 2*p-2 and d-(k-p+1) >= 1
            assert d-1-(k-p+1) == 2*p-3
            assert 2*p-1+(k-p) == 2*p-2+(k-p+1) == d
        else:
            t = p-k
            assert b == M+t-1 and b-(m+t-2) == M-m+1
            assert t+d+1 == 2*p and a-d == n
            if k == 0:
                assert M == n and a == b and 2*(M-m+1) > b
            else:
                def difference(x):
                    return (x+t-1)*(x-m+1)-(x+2*p-t-1)*(m+t-1)
                assert difference(2*m+p) == 4*m+k*k+3*p+t-2
                assert difference(M+1)-difference(M) == 2*M-2*m+2
                assert b*(M-m+1) > a*(m+t-1)
                assert b-(t-1) == M >= n and d-t == 2*k-1 >= 1
                # The smallest unused B side occurs at i=t-1.
                assert a-n == d >= p
                assert b-(t-1) == M >= 2*m+p >= m+p-1
                assert M-(p-1) >= m and a-p == n+k-1 >= n



def cycle_bounds(n, m, p, w):
    h = p-1
    D = w-2*h
    assert w >= 3*h-1+2*m and D >= h+2*m-1
    assert D-2*(m-1) >= h+1 and D-m+1-h >= m
    assert 3+h+(h-1) == 2*p and 2*h+2 == 2*p
    assert 2*(h+1)-2*h >= 2 and h+1-(m-1) >= 3
    assert 2*h-1 >= m+p and h+m >= p
    assert n+1+(h+m)-p == n+m
    assert 2*p-(2*h) == 2 and 2*p-p == p
    assert 2*h-1 >= 2*m
    if w < 4*h-2:
        return
    assert w+1-h >= 3*h-1
    for c in range(2*h-1):
        pure = w-c
        if c >= h:
            assert pure >= 2*h and c-h <= h-2
            assert (h+1)-(c-h) >= 2 and pure-(h+1) >= m
            f = c-(D-m+1)
            assert f <= min(m-1, h-m-1) and 2*f <= h
        elif c == h-1:
            assert pure >= 3*h-1 and pure-2*h >= m
            assert pure-h-2 >= m and pure >= 2*p-1+m and h-1 >= m
        else:
            P = pure+1
            assert P >= max(n+p, 2*m+2*p)
            if p-1 <= n < m+p-1:
                assert n+1 >= p and P-p >= n+m
                assert P >= m+2*p-1
                assert ramsey(n,m,p)-(n+m+2*p-1) >= m+p


def arithmetic_slice(p_values):
    cases = exact = 0
    for p in p_values:
        ms = range(2, p+1) if p <= 30 else sorted({
            2, 3, (p-3)//2, (p-2)//2, (p-1)//2, p//2, p-4, p-3, p-2, p-1, p})
        for m in ms:
            if p <= 30:
                ns = range(m, max(8*p, 100)+1)
            else:
                thresholds = (m, p-1, m+p-1, 2*p-2, 2*m+p-2,
                              2*m+p, 6*p+4*m-6, 8*p)
                ns = sorted({x+step for x in thresholds for step in (-1, 0, 1)
                             if x+step >= m})
            for n in ns:
                N = ramsey(n,m,p)
                w = N-n-3
                assert w == max(n+2*p-4, 2*m+3*p-4)
                assert (w >= 4*(p-1)-2) == (max(n,2*m+p) >= 2*p-2)
                assert (ramsey(n+2,m,p-1) <= N) == (n <= 2*m+p-2)
                assert N-1 == max(2*(n+p-1), (n+m+2*p-1)+(m+p-1))
                degree_bounds(n,m,p)
                if m <= p-3:
                    cycle_bounds(n,m,p,w)
                    covered = ((n >= p-1 and w >= 4*(p-1)-2)
                               or (m == 2 and n <= p-1))
                    if n >= 6*p+4*m-6 or (m == 2 and p in (5,6)):
                        assert covered
                    exact += covered
                cases += 1
    return cases, exact


def arithmetic(results=None):
    if results is None:
        results = [arithmetic_slice(range(4, 81))]
    cases = sum(pair[0] for pair in results)
    exact = sum(pair[1] for pair in results)
    for p in (2,3):
        for m in range(2,12):
            for n in range(m,50):
                degree_bounds(n,m,p)
    print(f"PASS: {cases:,} grid triples; {exact:,} covered long-chain triples.")


def interval_broom(graph, m, j):
    """Return the spine (bare end first) and leaves in cyclic vertex order."""
    size = len(graph)
    if j == 1:
        return next((([x], sorted(row)[:m]) for x, row in enumerate(graph)
                     if len(row) >= m), None)

    @lru_cache(None)
    def extend(left, right, right_active, depth):
        active = right if right_active else left
        inside = [(left+i) % size for i in range(1, (right-left) % size)]
        neighbours = [z for z in inside if z in graph[active]]
        if depth == 0:
            return ([], neighbours[:m]) if len(neighbours) >= m else None
        for z in neighbours:
            state = (z, right, False) if right_active else (left, z, True)
            rest = extend(*state, depth-1)
            if rest is not None:
                return [z]+rest[0], rest[1]
        return None

    for x, row in enumerate(graph):
        for y in sorted(row):
            rest = extend(x, y, True, j-2)
            if rest is not None:
                return [x, y]+rest[0], rest[1]
    return None


def broom_checks():
    rng = Random(19632)
    count = 0
    for size in range(5, 15):
        pairs = list(combinations(range(size), 2))
        for m in range(2, 5):
            for j in range(1, 7):
                threshold = (m+j-2)*size//2+1
                if threshold > len(pairs):
                    continue
                for edges in (pairs, rng.sample(pairs, threshold)):
                    graph = [set() for _ in range(size)]
                    for x, y in edges:
                        graph[x].add(y)
                        graph[y].add(x)
                    assert sum(map(len, graph)) > (m+j-2)*size
                    cert = interval_broom(graph, m, j)
                    assert cert is not None
                    spine, leaves = cert
                    assert len(spine) == j and len(leaves) == m
                    assert len(set(spine+leaves)) == j+m
                    assert all(y in graph[x] for x, y in zip(spine, spine[1:]))
                    assert all(y in graph[spine[-1]] for y in leaves)
                    count += 1
    print(f"PASS: {count} cyclic-interval broom certificates checked edge by edge.")


def independent_witnesses():
    # Recover and independently inject the abstract tree into the sparse
    # graph consisting only of the submitted witness edges, in parent order.
    # This cross-checks every positive colouring tested by the original probe.
    import probe_small_cases as probe
    original = probe.monochromatic
    count = 0
    def checked(graph, n, m, p):
        nonlocal count
        cert = original(graph, n, m, p)
        if cert is not None:
            path, large, small = cert
            image = path+large+small
            assert len(set(image)) == len(image)
            colour = graph if graph[path[0]] >> path[1] & 1 else probe.opposite(graph)
            parents = list(range(2*p-1))+[0]*n+[2*p-1]*m
            # Single-colour generic injection with no spine or leaf logic.
            rows = [0]*len(image)
            for child, parent in enumerate(parents, 1):
                assert colour[image[parent]] >> image[child] & 1
                rows[parent] |= 1 << child
                rows[child] |= 1 << parent
            def visit(assignment, used):
                i = len(assignment)
                if i == len(rows):
                    return True
                candidates = (1 << len(rows))-1 if not i else rows[assignment[parents[i-1]]]
                candidates &= ~used
                while candidates:
                    bit = candidates & -candidates
                    candidates ^= bit
                    if visit(assignment+[bit.bit_length()-1], used|bit):
                        return True
                return False
            assert visit([], 0)
            count += 1
        return cert
    probe.monochromatic = checked
    try:
        probe.run()
    finally:
        probe.monochromatic = original
    print(f"PASS: independently injected {count} positive witnesses.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    run([executable, "-B", str(Path(__file__).with_name("verify_r1.py"))], check=True)
    independent_witnesses()
    broom_checks()
    arithmetic()
