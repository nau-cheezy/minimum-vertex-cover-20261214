"""Exact minimum vertex cover for batches of small graphs.

Reads the single batch file in /input and writes one answer per graph
to the matching file in /output.  Standard library only, no network,
fully deterministic.

Method: minimum vertex cover = N - (maximum independent set), so the
solver computes the independence number with Python-int bitmasks.
Each connected component is kernelized first (degree 0/1 removal,
triangle removal, degree-2 vertex folding).  What remains has minimum
degree at least three: sparse remainders branch on a maximum-degree
vertex, dense remainders (average degree >= 5) switch to a greedy
clique-cover branch-and-bound, since an independent set meets each
clique at most once.
"""

import os


def clique_bound_search(cands, adj, chosen, incumbent):
    """Best independent-set size reachable from `cands`.

    `chosen` vertices are already taken; only sizes above `incumbent`
    matter, so the clique cover is built just far enough to prove a
    branch cannot beat the incumbent.
    """
    if chosen > incumbent:
        incumbent = chosen
    while cands:
        rest = cands
        uncovered = 0
        budget = incumbent - chosen + 1
        while rest and budget:
            budget -= 1
            bit = rest & -rest
            rest ^= bit
            clique = bit
            pool = adj[bit.bit_length() - 1] & rest
            while pool:
                bit = pool & -pool
                clique |= bit
                rest ^= bit
                pool &= adj[bit.bit_length() - 1]
            uncovered |= clique
        if budget:
            # Cover finished within budget: cannot beat incumbent.
            return incumbent
        # Any improving set uses an uncovered vertex; try the lowest.
        bit = uncovered & -uncovered
        idx = bit.bit_length() - 1
        incumbent = clique_bound_search(
            cands & ~((adj[idx] & cands) | bit), adj, chosen + 1, incumbent
        )
        cands ^= bit
    return chosen if chosen > incumbent else incumbent


def independence_number(active, adj):
    """Maximum independent set size of the graph induced by `active`."""
    total = 0
    while active:
        # Peel off one connected component; components add up.
        comp = active & -active
        frontier = comp
        while frontier:
            bit = frontier & -frontier
            frontier ^= bit
            fresh = adj[bit.bit_length() - 1] & active & ~comp
            comp |= fresh
            frontier |= fresh
        active ^= comp

        graph = adj  # copied lazily if folding rewrites adjacency
        rest = comp
        gained = 0
        while rest:
            scan = rest
            degree_sum = 0
            branch_bit = 0
            branch_idx = 0
            branch_deg = -1
            reduced = False
            while scan:
                bit = scan & -scan
                scan ^= bit
                idx = bit.bit_length() - 1
                nbrs = graph[idx] & rest
                deg = nbrs.bit_count()
                degree_sum += deg
                if deg <= 1:
                    # Isolated vertex, or leaf taken over its neighbour.
                    rest ^= bit | nbrs
                    gained += 1
                    reduced = True
                    break
                if deg == 2:
                    x_bit = nbrs & -nbrs
                    y_bit = nbrs ^ x_bit
                    x = x_bit.bit_length() - 1
                    y = y_bit.bit_length() - 1
                    if graph[x] & y_bit:
                        # Triangle: taking idx is always optimal.
                        rest ^= bit | nbrs
                        gained += 1
                    else:
                        # Fold idx, x, y into one synthetic vertex that
                        # reuses idx's bit; it stands for taking x and y.
                        if graph is adj:
                            graph = adj.copy()
                        merged = (graph[x] | graph[y]) & rest
                        merged ^= bit | nbrs
                        graph[idx] = merged
                        walk = merged
                        while walk:
                            c_bit = walk & -walk
                            walk ^= c_bit
                            j = c_bit.bit_length() - 1
                            graph[j] = (graph[j] | bit) & ~nbrs
                        rest ^= nbrs
                        gained += 1
                    reduced = True
                    break
                if deg > branch_deg:
                    branch_deg = deg
                    branch_bit = bit
                    branch_idx = idx
            if reduced:
                continue

            if degree_sum >= 5 * rest.bit_count():
                # Dense: seed incumbent with a greedy independent set,
                # then prove or improve it with the clique-cover bound.
                seed = 0
                pool = rest
                while pool:
                    bit = pool & -pool
                    seed += 1
                    pool &= ~((graph[bit.bit_length() - 1] & pool) | bit)
                gained += clique_bound_search(rest, graph, 0, seed)
                break

            # Sparse: exclude the max-degree vertex, or take it and
            # drop its closed neighbourhood.
            nbrs = graph[branch_idx] & rest
            without = independence_number(rest ^ branch_bit, graph)
            with_it = 1 + independence_number(rest & ~(nbrs | branch_bit), graph)
            gained += without if without > with_it else with_it
            break
        total += gained
    return total


def solve_batch(data):
    numbers = list(map(int, data.split()))
    bits = [1 << i for i in range(40)]
    answers = []
    pos = 1
    for _ in range(numbers[0]):
        n = numbers[pos]
        m = numbers[pos + 1]
        pos += 2
        adj = [0] * n
        end = pos + 2 * m
        while pos < end:
            u = numbers[pos]
            v = numbers[pos + 1]
            pos += 2
            adj[u] |= bits[v]
            adj[v] |= bits[u]
        answers.append(str(n - independence_number((1 << n) - 1, adj)))
    return ("\n".join(answers) + "\n").encode()


def main():
    name = os.listdir("/input")[0]
    with open("/input/" + name, "rb") as handle:
        data = handle.read()
    out_name = name[:-2] + "out" if name.endswith(".in") else name + ".out"
    with open("/output/" + out_name, "wb") as handle:
        handle.write(solve_batch(data))


main()
