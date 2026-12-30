#include "common14.hpp"

namespace {
using Paths6 = Matching<6>;

std::vector<uint32_t> masks_by_size(int k) {
    std::vector<uint32_t> masks;
    for (uint32_t mask = 0; mask <= full12; ++mask)
        if (std::popcount(mask) == k) masks.push_back(mask);
    return masks;
}

Layout ordered_layout(uint32_t a, uint32_t b) {
    Layout best{a, b};
    const auto reverse = [](uint32_t m) {
        uint32_t v = 0;
        for (const int i : positions(m)) v |= 1u << ((13 - i) % 13);
        return v;
    };
    const auto rotate = [](uint32_t m) {
        return ((m << 1) & full12) | (m >> 12);
    };
    auto r = reverse(a), s = reverse(b);
    for (int j = 0; j < 13; ++j) {
        best = std::min({best, Layout{a,b}, Layout{r,s}});
        a = rotate(a);
        b = rotate(b);
        r = rotate(r);
        s = rotate(s);
    }
    return best;
}

std::optional<Paths6> paths(const Gray12& graph, const std::vector<int>& support) {
    std::array<uint8_t,13> parent{};
    std::iota(parent.begin(), parent.end(), 0);
    const auto root = [&](int k) {
        while (k != parent[k]) k = parent[k];
        return k;
    };
    for (size_t a = 0; a < graph.size(); ++a) {
        const auto b = graph[a];
        if (b <= a || b >= graph.size()) continue;
        const auto x = root(marker_of(a)), y = root(marker_of(b));
        if (x == y) return std::nullopt;
        parent[x] = y;
    }
    std::array<int,13> first{};
    first.fill(-1);
    Paths6 links{};
    links.fill(255);
    for (int j = 0; j < 12; ++j) {
        const int x = root(marker_of(2 * support[j / 2] + (j & 1)));
        if (first[x] < 0) {
            first[x] = j;
        } else {
            check(links[first[x]] == 255, "too many free endpoints");
            links[first[x]] = j;
            links[j] = first[x];
        }
    }
    check(std::find(links.begin(), links.end(), 255) == links.end(), "missing marker link");
    return links;
}

bool connected(const Paths6& g, const Paths6& p) {
    int w = 0;
    for (int j = 1; j < 6; ++j) {
        w = p[g[w]];
        if (!w) return false;
    }
    return p[g[w]] == 0;
}

template <size_t K>
std::set<Matching<K>> closures(const Projections& tables, int limit) {
    std::vector<int> p(K - 1);
    std::iota(p.begin(), p.end(), 1);
    std::set<Matching<K>> result;
    do {
        for (uint32_t mask = 0; mask < (1u << (K - 1)); ++mask) {
            Word w{};
            for (size_t j = 0; j < K - 1; ++j) w[j] = mask >> j & 1 ? -p[j] : p[j];
            const Order order(w.data(), K - 1);
            const Graph g(order);
            if (g.c != 1 || tables.bound(order, g.breakpoint_mask, limit) > limit) continue;
            Matching<K> x{};
            std::copy_n(g.gray.begin(), x.size(), x.begin());
            result.insert(x);
        }
    } while (std::next_permutation(p.begin(), p.end()));
    return result;
}

}  // namespace

