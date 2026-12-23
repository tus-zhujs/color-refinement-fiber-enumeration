"""Specialist six-base-vertex cover enumeration used in the paper."""
from itertools import permutations
import networkx as nx

def cover(d, sigma=None, tau=None):
    """Lift the specified six-vertex base; tree edges are identity matchings."""
    sigma = tuple((i+1) % d for i in range(d)) if sigma is None else sigma
    tau = tuple(range(d)) if tau is None else tau
    G = nx.Graph()
    G.add_nodes_from(range(6*d))
    for u, v in ((0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (2, 3), (3, 5)):
        p = sigma if (u, v) == (1, 3) else tau if (u, v) == (2, 3) else range(d)
        G.add_edges_from((u*d+i, v*d+p[i]) for i in range(d))
    return G


def cover_oracle(d):
    """Independent specialist normal form, never substituted for general modes."""
    def partitions(n, least=1):
        if not n:
            yield ()
        for a in range(least, n+1):
            for rest in partitions(n-a, a):
                yield (a,)+rest
    def act(t, p):
        new = [0]*d
        for u in range(d):
            new[p[u]] = p[t[u]]
        return tuple(new)
    perms = list(permutations(range(d)))
    for partition in partitions(d):
        sigma = []; start = 0
        for size in partition:
            sigma.extend(list(range(start+1, start+size))+[start]); start += size
        stabilizer = [p for p in perms if all(p[sigma[i]] == sigma[p[i]] for i in range(d))]
        seen = set()
        for tau in perms:
            if tau in seen:
                continue
            seen.update(act(tau, p) for p in stabilizer)
            action = nx.Graph(list(enumerate(sigma))+list(enumerate(tau)))
            if nx.is_connected(action):
                yield cover(d, sigma, tau)


