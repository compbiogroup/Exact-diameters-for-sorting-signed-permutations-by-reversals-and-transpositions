#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <span>
#include <stdexcept>

namespace rt {
constexpr int max_n = 30;
constexpr int max_cuts = max_n + 1;
constexpr int max_ends = 2 * max_cuts;
using Order = std::span<const int8_t>;

struct Graph {
    int cuts;
    std::array<uint8_t, max_ends> gray;
    std::array<uint8_t, max_cuts> cycle, length;
    uint32_t oriented = 0;
    uint32_t breakpoint_mask = 0;
    int c = 0, even = 0, odd = 0;

    explicit Graph(Order p) {
        if (p.size() > max_n) throw std::runtime_error("order exceeds 30 markers");
        cuts = static_cast<int>(p.size()) + 1;
        std::array<uint8_t, max_ends> label, location;
        label[0] = 0;
        label[2 * cuts - 1] = 2 * cuts - 1;
        for (int i = 0; i < cuts - 1; ++i) {
            const int x = p[i], a = 2 * std::abs(x) - 1;
            label[2 * i + 1] = a + (x < 0);
            label[2 * i + 2] = a + (x > 0);
        }
        for (int j = 0; j < 2 * cuts; ++j) location[label[j]] = j;
        for (int j = 0; j < 2 * cuts; ++j) gray[j] = location[label[j] ^ 1];
        uint32_t unseen = (1u << cuts) - 1;
        while (unseen) {
            int x = 2 * std::countr_zero(unseen), size = 0;
            bool is_oriented = false;
            do {
                const int y = gray[x ^ 1], edge = x / 2;
                unseen &= ~(1u << edge);
                cycle[edge] = c;
                is_oriented |= ((x ^ 1 ^ y) & 1) == 0;
                ++size;
                x = y;
            } while (unseen & (1u << (x / 2)));
            length[c] = size;
            if (is_oriented) oriented |= 1u << c;
            ++c;
            odd += size % 2;
        }
        even = c - odd;
        for (int i = 0; i < cuts; ++i)
            if (gray[2 * i] != 2 * i + 1) breakpoint_mask |= 1u << i;
    }

    int odd_bound() const { return (cuts - odd) / 2; }
    int breakpoint_bound() const { return (std::popcount(breakpoint_mask) + 2) / 3; }
    bool even_oriented() const {
        for (int i = 0; i < c; ++i)
            if ((oriented & (1u << i)) && length[i] % 2 == 0) return true;
        return false;
    }
};

int negative_runs(Order p) {
    int runs = 0;
    bool prev = false;
    for (int x : p) {
        runs += x < 0 && !prev;
        prev = x < 0;
    }
    return runs;
}

class Components {
    std::array<uint64_t, max_cuts> supports{};
    uint32_t mixed_or_even = 0;
    uint32_t with_orientation = 0;

    static int cover(std::span<const uint64_t> marked) {
        const int m = marked.size();
        if (m <= 1) return m;

        // A region is keyed by the preceding extremity of its parent
        // polygon. The exterior is a region without a parent polygon.
        constexpr int nodes = max_cuts + max_ends + 1;
        constexpr int exterior = max_cuts + max_ends;
        std::array<int8_t, nodes> parent, degree{};
        std::fill(parent.begin(), parent.end(), int8_t{-1});
        std::array<uint8_t, nodes> neighbor_a{}, neighbor_b{};
        const auto link = [&](int u, int v) {
            if (degree[u] == 0) neighbor_a[u] = v;
            if (degree[u] == 1) neighbor_b[u] = v;
            ++degree[u];
        };
        for (int i = 0; i < m; ++i) {
            const int left = std::countr_zero(marked[i]), right = 63 - std::countl_zero(marked[i]);
            int nearest = -1, smallest_span = max_ends;
            for (int j = 0; j < m; ++j) {
                const int a = std::countr_zero(marked[j]), b = 63 - std::countl_zero(marked[j]);
                if (a < left && right < b && b - a < smallest_span) {
                    nearest = j;
                    smallest_span = b - a;
                }
            }
            int region = exterior;
            if (nearest >= 0) {
                const uint64_t earlier = marked[nearest] & ((1ULL << left) - 1);
                region = max_cuts + 63 - std::countl_zero(earlier);
                if (parent[region] < 0) {
                    parent[region] = nearest;
                    link(region, nearest);
                    link(nearest, region);
                }
            }
            link(region, i);
            link(i, region);
        }
        // The only possible extraneous leaf region is the exterior.
        if (degree[exterior] == 1) {
            const int top = neighbor_a[exterior];
            --degree[top];
            if (neighbor_a[top] == exterior) neighbor_a[top] = neighbor_b[top];
        }
        int leaves = 0;
        for (int i = 0; i < m; ++i) leaves += degree[i] == 1;
        if (leaves < 3 || leaves % 2 == 0) return leaves;
        for (int i = 0; i < m; ++i) {
            if (degree[i] != 1) continue;
            int previous = i, u = neighbor_a[i];
            bool inner_polygon = false;
            while (degree[u] == 2) {
                inner_polygon |= u < m;
                const int v = neighbor_a[u] == previous ? neighbor_b[u] : neighbor_a[u];
                previous = u;
                u = v;
            }
            if (!inner_polygon) return leaves;
        }
        return leaves + 1;
    }

public:
    explicit Components(const Graph& g) {
        std::array<uint8_t, max_cuts> root;
        for (int i = 0; i < g.c; ++i) root[i] = i;
        const auto find = [&](int i) {
            while (i != root[i]) i = root[i];
            return i;
        };
        for (int a = 0; a < 2 * g.cuts; ++a) {
            const int b = g.gray[a];
            if (b <= a + 1) continue;
            for (int x = a + 1; x < b; ++x) {
                if (g.gray[x] <= b) continue;
                const int r = find(g.cycle[a / 2]), s = find(g.cycle[x / 2]);
                if (r != s) root[r] = s;
            }
        }
        for (int e = 0; e < g.cuts; ++e) {
            const int i = g.cycle[e], r = find(i);
            supports[r] |= 3ULL << (2 * e);
            if (g.oriented & (1u << i)) with_orientation |= 1u << r;
            if (g.length[i] % 2 == 0) mixed_or_even |= 1u << r;
        }
    }

    int coverage(bool odd_only) const {
        uint32_t mask = with_orientation;
        if (odd_only) mask &= ~mixed_or_even;
        std::array<uint64_t, max_cuts> marked;
        int m = 0;
        while (mask) {
            marked[m++] = supports[std::countr_zero(mask)];
            mask &= mask - 1;
        }
        return cover(std::span(marked.data(), m));
    }
};

int residual_prime(const Graph& g) {
    if (std::popcount(g.oriented) <= g.even) return g.odd_bound();
    // There cannot be more oriented components than oriented cycles.
    return g.odd_bound() + (std::max(0, Components(g).coverage(false) - g.even) + 2) / 3;
}
}  // namespace rt
