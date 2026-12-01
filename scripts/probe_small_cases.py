"""Deterministic searches. A positive result always carries a checked embedding."""
from itertools import combinations
from pathlib import Path
from random import Random


def ramsey(n, m, p):
    return max(2*n + 2*p - 1, n + 2*m + 3*p - 1)


def flip(graph, u, v):
    graph[u] ^= 1 << v
    graph[v] ^= 1 << u


def blocks(x, y):
    left = (1 << x) - 1
    right = ((1 << y) - 1) << x
    return [(left if v < x else right) ^ (1 << v) for v in range(x+y)]


def vertices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length()-1
        mask ^= bit


def opposite(graph):
    full = (1 << len(graph)) - 1
    return [full ^ (1 << v) ^ row for v, row in enumerate(graph)]


def twin_classes(graph):
    # Swapping any two members is an automorphism of this colour graph.
    groups = []
    for v, row in enumerate(graph):
        for group in groups:
            u = group[0]
            if (graph[u] ^ row) & ~((1 << u) | (1 << v)) == 0:
                group.append(v)
                break
        else:
            groups.append([v])
    return groups


def embedding(graph, n, m, p):
    groups = twin_classes(graph)
    path = []
    taken = [0] * len(groups)

    def visit(start, last, used):
        if len(path) == 2*p:
            big = graph[start] & ~used
            small = graph[last] & ~used
            if (big.bit_count() < n or small.bit_count() < m
                    or (big | small).bit_count() < n+m):
                return None
            leaves = (list(vertices(big & ~small)) + list(vertices(big & small)))[:n]
            occupied = sum(1 << v for v in leaves)
            return path.copy(), leaves, list(vertices(small & ~occupied))[:m]
        for i, group in enumerate(groups):
            if taken[i] == len(group):
                continue
            v = group[taken[i]]
            if last is not None and not (graph[last] >> v) & 1:
                continue
            if last is None and graph[v].bit_count() < n+1:
                continue
            next_used = used | (1 << v)
            first = v if last is None else start
            if (graph[first] & ~next_used).bit_count() < n:
                continue
            path.append(v)
            taken[i] += 1
            found = visit(first, v, next_used)
            taken[i] -= 1
            path.pop()
            if found is not None:
                return found
        return None

    return visit(None, None, 0)


def certificate_edges(cert):
    path, big, small = cert
    return (list(zip(path, path[1:])) + [(path[0], v) for v in big]
            + [(path[-1], v) for v in small])


def validate(graph, cert, n, m, p):
    path, big, small = cert
    assert (len(path), len(big), len(small)) == (2*p, n, m)
    assert len(set(path + big + small)) == n+m+2*p
    assert all(0 <= v < len(graph) for v in path + big + small)
    assert all((graph[u] >> v) & 1 for u, v in certificate_edges(cert))


def monochromatic(graph, n, m, p):
    for color in (graph, opposite(graph)):
        cert = embedding(color, n, m, p)
        if cert is not None:
            validate(color, cert, n, m, p)
            return cert
    return None


def run(seed=19632, cases=None):
    rng = Random(seed)
    if cases is None:
        cases = [(5, 2, n) for n in (3, 4, 5, 6, 9, 10)]
    for p, m, n in cases:
        order = ramsey(n, m, p)
        lower = [(n+p-1, n+p-1), (n+m+2*p-1, m+p-1)]
        for x, y in lower:
            assert monochromatic(blocks(x, y), n, m, p) is None

        def check(graph):
            cert = monochromatic(graph, n, m, p)
            if cert is None:
                file = Path("candidate_%d_%d_%d.txt" % (n, m, p))
                file.write_text("".join("".join(str(row >> v & 1) for v in range(order))
                                        + "\n" for row in graph), encoding="ascii")
                from verify_r1 import independent
                assert not independent(graph, n, m, p)
                raise RuntimeError(f"Independently confirmed counterexample in {file}")
            return cert

        extensions = 0
        for x, y in lower:
            if x+y != order-1:
                continue
            for red_left in range(x+1):
                for red_right in range(y+1):
                    graph = blocks(x, y) + [0]
                    for v in [*range(red_left), *range(x, x+red_right)]:
                        flip(graph, v, order-1)
                    check(graph)
                    extensions += 1
        for _ in range(32):
            graph = [0]*order
            for u, v in combinations(range(order), 2):
                if rng.getrandbits(1):
                    flip(graph, u, v)
            check(graph)
        # Destroy an edge of the current embedded tree, then search again.
        for step in range(49):
            cert = check(graph)
            if step < 48:
                flip(graph, *rng.choice(certificate_edges(cert)))
        print(f"n={n} m={m} p={p} R={order} lower=2 "
              f"extensions={extensions} random=32 walk_flips=48; all passed")


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--r3", action="store_true", help="probe the five p=7 cases")
    args = parser.parse_args()
    run(cases=[(7, 2, 7), (7, 2, 8), (7, 3, 3), (7, 3, 4), (7, 3, 5)] if args.r3 else None)
