// Signed permutations, breakpoint graphs, moves and the symmetries of Section 2.
// Shared by inverse_rules.cpp, size15.cpp and ../size13/case_a_classes.cpp, and
// independent of core/src.
// Cuts are numbered from zero. The endpoints L_i and R_i of cut i are 2i and 2i+1.
#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

constexpr int max_size = 15;
using Key = unsigned __int128;

struct Permutation {
    int size = 0;
    std::array<int8_t, max_size + 2> entry{};  // entry[1..size]
};

struct Graph {
    int cuts = 0;
    std::array<int8_t, 2 * (max_size + 1)> mate{};  // gray matching on the endpoints
    bool adjacency(int cut) const { return mate[2 * cut] == 2 * cut + 1; }
};

struct Move {
    int i, j, k;  // k < 0 denotes the reversal R(i,j), otherwise T(i,j,k)
};

inline Key key(const Permutation& p) {
    Key code = p.size;
    for (int i = 1; i <= p.size; ++i) code = code << 6 | unsigned(p.entry[i] + 32);
    return code;
}

inline Permutation decode(Key code, int size) {
    Permutation p;
    p.size = size;
    for (int i = size; i >= 1; --i, code >>= 6) p.entry[i] = int(code & 63) - 32;
    return p;
}

inline Graph graph(const Permutation& p) {
    Graph g;
    g.cuts = p.size + 1;
    const int ends = 2 * g.cuts;
    std::array<int, 2 * (max_size + 1)> label{}, place{};  // x^- is 2x-1 and x^+ is 2x
    label[0] = 0;
    label[ends - 1] = ends - 1;
    for (int i = 1; i <= p.size; ++i) {
        const int x = p.entry[i], a = std::abs(x);
        label[2 * i - 1] = x > 0 ? 2 * a - 1 : 2 * a;
        label[2 * i] = x > 0 ? 2 * a : 2 * a - 1;
    }
    for (int v = 0; v < ends; ++v) place[label[v]] = v;
    for (int v = 0; v < ends; ++v) g.mate[v] = place[label[v] ^ 1];
    return g;
}

inline int adjacencies(const Graph& g) {
    int count = 0;
    for (int c = 0; c < g.cuts; ++c) count += g.adjacency(c);
    return count;
}

// Cycle lengths in nonincreasing order.
inline std::vector<int> signature(const Graph& g) {
    std::vector<int> lengths;
    uint32_t seen = 0;
    for (int c = 0; c < g.cuts; ++c) {
        if (seen >> c & 1) continue;
        int length = 0, v = 2 * c;
        do {
            seen |= 1u << (v >> 1);
            ++length;
            v = g.mate[v] ^ 1;
        } while (v != 2 * c);
        lengths.push_back(length);
    }
    std::sort(lengths.rbegin(), lengths.rend());
    return lengths;
}

inline Permutation apply_move(const Permutation& p, Move m) {
    Permutation q = p;
    if (m.k < 0) {
        for (int t = m.i + 1; t <= m.j; ++t) q.entry[t] = -p.entry[m.i + m.j + 1 - t];
        return q;
    }
    int t = m.i + 1;
    for (int s = m.j + 1; s <= m.k; ++s) q.entry[t++] = p.entry[s];
    for (int s = m.i + 1; s <= m.j; ++s) q.entry[t++] = p.entry[s];
    return q;
}

// Number of adjacencies among the new black pairs of a move.
inline int gain(const Graph& g, Move m) {
    const auto gray = [&](int a, int b) { return int(g.mate[a] == b); };
    if (m.k < 0) return gray(2 * m.i, 2 * m.j) + gray(2 * m.i + 1, 2 * m.j + 1);
    return gray(2 * m.i, 2 * m.j + 1) + gray(2 * m.k, 2 * m.i + 1) + gray(2 * m.j, 2 * m.k + 1);
}

// Rearranges the blocks between consecutive selected cuts. The order lists the
// blocks from left to right, with a minus sign for a signed reversal.
inline Permutation rearrange(const Permutation& p, const std::vector<int>& cuts,
                             const std::vector<int>& order) {
    Permutation q = p;
    int t = cuts[0] + 1;
    for (int block : order) {
        const int left = cuts[std::abs(block) - 1], right = cuts[std::abs(block)];
        if (block > 0)
            for (int s = left + 1; s <= right; ++s) q.entry[t++] = p.entry[s];
        else
            for (int s = right; s > left; --s) q.entry[t++] = -p.entry[s];
    }
    return q;
}

// Contracts all adjacencies.
inline Permutation contract(const Permutation& p) {
    const int n = p.size;
    const auto value = [&](int i) { return i == 0 ? 0 : i > n ? n + 1 : int(p.entry[i]); };
    std::array<bool, max_size + 3> merged{}, used{};  // merged[a]: a joins the block of a-1
    for (int i = 0; i <= n; ++i)
        if (value(i + 1) - value(i) == 1)
            merged[std::max(std::abs(value(i)), std::abs(value(i + 1)))] = true;
    std::array<int, max_size + 3> rank{};
    for (int a = 1; a <= n + 1; ++a) rank[a] = rank[a - 1] + !merged[a];
    used[0] = used[rank[n + 1]] = true;
    Permutation q;
    for (int i = 1; i <= n; ++i) {
        const int r = rank[std::abs(value(i))];
        if (used[r]) continue;
        used[r] = true;
        q.entry[++q.size] = value(i) > 0 ? r : -r;
    }
    return q;
}

// The expansion of p at the value adjacencies (x,x+1) with bit x set in the mask.
inline Permutation expand(const Permutation& p, uint32_t mask) {
    const int n = p.size + std::popcount(mask);
    std::array<int, max_size + 3> first{}, length{};
    int blocks = 0;
    length[0] = 1;
    for (int a = 1; a <= n + 1; ++a) {
        if (mask >> (a - 1) & 1) {
            ++length[blocks];
        } else {
            first[++blocks] = a;
            length[blocks] = 1;
        }
    }
    Permutation q;
    for (int a = 1; a < length[0]; ++a) q.entry[++q.size] = a;
    for (int i = 1; i <= p.size; ++i) {
        const int b = std::abs(p.entry[i]);
        for (int t = 0; t < length[b]; ++t)
            q.entry[++q.size] = p.entry[i] > 0 ? first[b] + t : -(first[b] + length[b] - 1 - t);
    }
    for (int t = 0; t + 1 < length[blocks]; ++t) q.entry[++q.size] = first[blocks] + t;
    return q;
}

inline Permutation inverse(const Permutation& p) {
    Permutation q;
    q.size = p.size;
    for (int i = 1; i <= p.size; ++i) q.entry[std::abs(p.entry[i])] = p.entry[i] > 0 ? i : -i;
    return q;
}

inline Permutation reflect(const Permutation& p) {
    Permutation q;
    q.size = p.size;
    for (int i = 1; i <= p.size; ++i) {
        const int x = p.entry[p.size + 1 - i], a = p.size + 1 - std::abs(x);
        q.entry[i] = x > 0 ? a : -a;
    }
    return q;
}

// The cut rotation rho_r of Section 2.4.
inline Permutation rotate(const Permutation& p, int r) {
    const int cuts = p.size + 1;
    const auto s = [&](int i) {
        i = ((i % cuts) + cuts) % cuts;
        return i ? int(p.entry[i]) : cuts;
    };
    const int v = std::abs(s(r)), sign = s(r) > 0 ? 1 : -1;
    Permutation q;
    q.size = p.size;
    for (int i = 1; i <= p.size; ++i) {
        const int u = s(r + sign * i), a = (std::abs(u) - v + cuts) % cuts;
        q.entry[i] = sign * (u > 0 ? a : -a);
    }
    return q;
}

inline std::vector<Permutation> dihedral_images(const Permutation& p) {
    std::vector<Permutation> images;
    for (int r = 0; r <= p.size; ++r) {
        images.push_back(rotate(p, r));
        images.push_back(reflect(images.back()));
    }
    return images;
}

// Smallest key over cut rotations and reflection and, if requested, inversion.
inline Key orbit_key(const Permutation& p, bool with_inversion) {
    Key best = key(p);
    for (const auto& q : dihedral_images(p)) best = std::min(best, key(q));
    if (with_inversion)
        for (const auto& q : dihedral_images(inverse(p))) best = std::min(best, key(q));
    return best;
}

// Block orders of rules Q3 and Q4. Both sets are closed under inversion.
inline const std::vector<std::vector<int>> orders_q3{{3, 2, 1}, {-2, -3, 1}, {3, -1, -2}};
inline const std::vector<std::vector<int>> orders_q4{{-1, -2}, {-2, 1}, {2, -1}};
