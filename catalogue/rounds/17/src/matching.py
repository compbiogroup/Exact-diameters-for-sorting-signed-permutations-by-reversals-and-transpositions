"""Reference checker using positional extremities and literal path cover."""
from itertools import combinations


def matching(perm):
    labels = [0]
    for x in perm:
        a, b = 2 * abs(x) - 1, 2 * abs(x)
        labels.extend((a, b) if x > 0 else (b, a))
    labels.append(2 * len(perm) + 1)
    position = {a: i for i, a in enumerate(labels)}
    return tuple(position[a ^ 1] for a in labels)


def permutation(gray):
    ends = len(gray)
    labels = [None] * ends
    x = 0
    for j in range(0, ends, 2):
        if labels[x] is not None:
            raise ValueError("gray and marker matchings do not form a single target cycle")
        labels[x] = j
        y = gray[x]
        labels[y] = j + 1
        x = (y + 1) % ends if y % 2 else (y - 1) % ends
    assert x == 0 and all(a is not None for a in labels)
    return tuple((labels[i] + 1) // 2 if labels[i] < labels[i + 1] else -labels[i] // 2
                 for i in range(1, ends - 2, 2))


def insert(parent, child, gap):
    assert gap % 2 == 0 and 0 <= gap <= len(parent)
    def remap(p):
        return p if p < gap else p + len(child)
    return tuple(remap(p) for p in parent[:gap]) + tuple(p + gap for p in child) + tuple(
        remap(p) for p in parent[gap:])


def cycles_of(gray):
    unseen = set(range(len(gray)))
    cycles = []
    index = dict()
    while unseen:
        x = min(unseen)
        cycle = set()
        while x in unseen:
            cycle.update((x, x ^ 1))
            unseen.difference_update((x, x ^ 1))
            x = gray[x ^ 1]
        index.update((y, len(cycles)) for y in cycle)
        cycles.append(tuple(sorted(cycle)))
    return cycles, index


def components_of(gray, cycles, index):
    chords = [(i, j) for i, j in enumerate(gray) if i < j]
    adjacent = [set() for _ in cycles]
    for (a, b), (c, d) in combinations(chords, 2):
        p, q = index[a], index[c]
        if p != q and a < c < b < d:
            adjacent[p].add(q)
            adjacent[q].add(p)
    components = []
    unseen = {i for i, c in enumerate(cycles) if len(c) > 2}
    while unseen:
        stack = [min(unseen)]
        component = set(stack)
        unseen.remove(stack[0])
        while stack:
            for q in adjacent[stack.pop()] & unseen:
                unseen.remove(q)
                component.add(q)
                stack.append(q)
        components.append(tuple(sorted(component)))
    return components


def path_cover(supports):
    def gap(support, pos):
        return sum(a < pos for a in support) % len(support)

    def covered_by(a, b):
        return sum(1 << i for i, support in enumerate(supports)
                   if i in (a, b) or gap(support, supports[a][0]) != gap(support, supports[b][0]))

    m = len(supports)
    paths = [(1 << a, 1) for a in range(m)]
    paths.extend((covered_by(a, b), 2) for a, b in combinations(range(m), 2))
    dp = [m + 1] * (1 << m)
    dp[0] = 0
    for state in range(1 << m):
        for mask, cost in paths:
            dp[state | mask] = min(dp[state | mask], dp[state] + cost)
    return dp[-1]


def describe(p):
    return describe_matching(matching(p))


def describe_matching(gray):
    cycles, index = cycles_of(gray)
    comps = components_of(gray, cycles, index)
    sizes = [len(c) // 2 for c in cycles]
    oriented = [any((a ^ gray[a]) & 1 == 0 for a in c) for c in cycles]
    all_oriented = [x for x in comps if any(oriented[i] for i in x)]
    odd_oriented = [x for x in all_oriented if all(sizes[i] % 2 for i in x)]

    def supports(family):
        return [tuple(sorted(e for i in c for e in cycles[i])) for c in family]

    return dict(
        lengths=sizes, even=sum(x % 2 == 0 for x in sizes),
        odd=sum(x % 2 == 1 for x in sizes),
        odd_bound=(len(gray) // 2 - sum(x % 2 == 1 for x in sizes)) // 2,
        cov=path_cover(supports(odd_oriented)), cov_prime=path_cover(supports(all_oriented)),
        oriented=oriented, comps=comps, marked=odd_oriented,
        cycles=cycles, index=index, supports=supports(odd_oriented),
    )


def transpose(p, i, j, k):
    return p[:i] + p[j:k] + p[i:j] + p[k:]


def loss(before, after):
    return 2 * (len(after["lengths"]) - len(before["lengths"])) + (before["even"] - after["even"]) + 2 * (before["cov"] - after["cov"])


if __name__ == "__main__":
    odd = matching((-1, -2))
    even = matching((-1,))
    arm = insert(odd, insert(odd, even, 2), 2)
    triplet = arm * 0
    for _ in range(3):
        triplet = insert(triplet, arm, len(triplet))
    p = permutation(triplet)
    assert matching(p) == triplet
    before = describe(p)
    print(p)
    print({k: v for k, v in before.items() if k not in ("index",)})
    for cuts in combinations(range(len(p) + 1), 3):
        touched = {before["index"][2 * i] for i in cuts}
        if len(touched) != 3 or any(before["lengths"][i] % 2 for i in touched):
            continue
        q = transpose(p, *cuts)
        after = describe(q)
        if loss(before, after) > 4:
            print("COUNTEREXAMPLE", cuts, q, after, "four times loss", loss(before, after))
            break
