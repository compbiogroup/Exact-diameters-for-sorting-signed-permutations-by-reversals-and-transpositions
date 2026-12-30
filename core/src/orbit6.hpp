#pragma once

namespace {
// Remove shared cut pairs and choose an orbit representative of the remaining
// gray matching. The ordered partner list determines the matching.
Key cyclic_core_key(const Graph& g) {
    std::array<int, rt::max_ends> new_index{}, old_index{}, gray{};
    int m = 0;
    for (auto keep = g.breakpoint_mask; keep; keep &= keep - 1) {
        const int cut = std::countr_zero(keep);
        for (int side = 0; side < 2; ++side) {
            const int v = 2*cut + side;
            new_index[v] = m;
            old_index[m++] = v;
        }
    }
    if (!m) return {};
    for (int v = 0; v < m; ++v) gray[v] = new_index[g.gray[old_index[v]]];
    const auto image = [&](int v, int a) {
        const int delta = a & 1 ? a - v : v - a;
        return delta < 0 ? delta + m : delta;
    };
    const auto other = [&](int a) {
        return a & 1 ? a - 1 : a + 1;
    };
    std::pair<int,int> first{m,m};
    for (int a = 0; a < m; ++a) {
        const int leading = image(gray[a], a);
        if (leading <= first.first)
            first = std::min(first, std::pair{leading,image(gray[other(a)],a)});
    }
    Key best{~uint64_t{0},~uint64_t{0},~uint64_t{0}};
    for (int a = 0; a < m; ++a) {
        if (image(gray[a],a) != first.first || image(gray[other(a)],a) != first.second) continue;
        int k = 0, v = a;
        Key here{};
        for (int x = 0; x < m; ++x) {
            const int y = image(gray[v],a);
            if (x < y) {
                here[k/10] |= uint64_t(y) << (6*(k%10));
                ++k;
            }
            v += (a & 1) ? -1 : 1;
            if (v == m) v = 0;
            else if (v == -1) v = m-1;
        }
        best = std::min(best, here);
    }
    return best;
}

std::vector<RootMove> circular_roots(const Word& p, int n) {
    const Graph graph(Order(p.data(), n));
    std::vector<RootMove> representatives;
    std::map<Key, std::size_t> groups;
    for (const auto m : generators(graph.breakpoint_mask)) {
        auto q = p;
        apply(q,m);
        const Key key = cyclic_core_key(Graph(Order(q.data(),n)));
        const auto [group,fresh] = groups.emplace(key,representatives.size());
        if (fresh) representatives.push_back({m,0});
        ++representatives[group->second].members;
    }
    return representatives;
}
}  // namespace
