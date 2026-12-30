#pragma once

#define RT_PROGRESS_EMBEDDED
#include "n13_progress.cpp"
#undef RT_PROGRESS_EMBEDDED

namespace {

uint32_t adjacency_mask(const Word& p, int n) {
    uint32_t shared = 0;
    int previous = 0;
    for (int i = 0; i <= n; ++i) {
        const int next = i == n ? n + 1 : p[i];
        if (next == previous + 1) shared |= 1u << i;
        previous = next;
    }
    return shared;
}

uint32_t changed_cuts(const Cuts& m) {
    return (1u << m[0]) | (1u << m[1]) | (m[2] ? 1u << m[2] : 0u);
}

Cuts inverse_cuts(Cuts m) {
    if (m[2]) m[1] = m[2] - m[1] + m[0];
    return m;
}

// Every reversal gaining >=2 joins two gray edges between the same cuts.
// Every transposition gaining >=2 joins two links of a directed 3-cycle
// L_a--R_b, L_b--R_c, L_c--R_a with a<b<c.
template <class Predicate>
bool any_large_gain(const Graph& g, int minimum, const Predicate& test) {
    for (int a = 0; a < g.cuts; ++a) {
        const int b = g.gray[2 * a] / 2;
        if (!(g.gray[2 * a] % 2)) {
            if (minimum == 2 && a < b && g.gray[2 * a + 1] == 2 * b + 1 &&
                test(Cuts{uint8_t(a), uint8_t(b), 0}))
                return true;
        } else {
            const int c = g.gray[2 * b] / 2;
            if (!(g.gray[2 * b] % 2) || a == b || b == c || a == c) continue;
            if (!((a < b && b < c) || (b < c && c < a) || (c < a && a < b))) continue;
            Cuts m{uint8_t(a), uint8_t(b), uint8_t(c)};
            std::sort(m.begin(), m.end());
            if (gain(g, m) >= minimum && test(m)) return true;
        }
    }
    return false;
}

bool can_gain_two(const Graph& g) {
    return any_large_gain(g, 2, [](const auto&) { return true; });
}

Word mirror_word(Order p) {
    Word mirror{};
    const int n = p.size();
    for (int i = 0; i < n; ++i)
        mirror[n - i - 1] = (p[i] < 0 ? -1 : 1) * (n + 1 - std::abs(p[i]));
    return mirror;
}

Word inverse_word(Order p) {
    Word inverse{};
    for (int i = 0; i < int(p.size()); ++i)
        inverse[std::abs(p[i]) - 1] = (p[i] < 0 ? -1 : 1) * (i + 1);
    return inverse;
}

// The final magnitude is determined by the first twelve magnitudes.
uint64_t encode13(Order p) {
    uint64_t key = p[12] < 0;
    for (int i = 11; i >= 0; --i) key = (key << 5) | uint64_t(p[i] + 13);
    return key;
}

Word decode13(uint64_t key) {
    Word p{};
    uint32_t unseen = (1u << 13) - 1;
    for (int i = 0; i < 12; ++i) {
        p[i] = int(key & 31) - 13;
        unseen ^= 1u << (std::abs(p[i]) - 1);
        key >>= 5;
    }
    p[12] = (key ? -1 : 1) * (1 + std::countr_zero(unseen));
    return p;
}

uint64_t canonical13(Order p) {
    const auto q = inverse_word(p), a = mirror_word(p), b = mirror_word(Order(q.data(), 13));
    return std::min({encode13(p), encode13(Order(q.data(), 13)),
                     encode13(Order(a.data(), 13)), encode13(Order(b.data(), 13))});
}

using Diametral = std::unordered_set<Key, KeyHash>;

Diametral load_diametral(const std::string& path) {
    Diametral result;
    for (const auto& seed : load(path)) {
        check(seed.p.size() == 10, "unexpected size in the size-ten census");
        check(result.insert(state_key(Order(to_word(seed.p).data(), 10))).second, "duplicate diametral");
    }
    check(result.size() == 198, "expected all 198 size-ten diametrals");
    return result;
}

bool non_diametral_contracted(const Word& p, int n, uint32_t breaks, const Diametral& f) {
    int reduced = 0;
    const auto small = reduced_word(Order(p.data(), n), breaks, reduced);
    return reduced <= 9 || (reduced == 10 && !f.contains(state_key(Order(small.data(), 10))));
}

bool two_adj_certificate(const Word& p, const Graph& g, const Diametral& diam,
                         std::vector<Move>& witness, bool exact) {
    constexpr int n = 13;
    const auto candidate_moves = exact ? generators((1u << g.cuts) - 1) : positive_moves(g);
    for (const auto& a : candidate_moves) {
        const int one = adjacency_count(g) + gain(g, a);
        if (!one && !exact) continue;
        if (one < 0) continue;
        if (one >= 2) {
            auto q = p;
            apply(q, a);
            check(std::popcount(adjacency_mask(q, n)) >= 2, "one-move witness failed replay");
            witness = {for_replay(a)};
            return true;
        }
        auto middle = p;
        apply(middle, a);
        const Graph child(Order(middle.data(), n));
        if (any_large_gain(child, 3 - one, [&](const auto& b) {
            auto q = middle;
            apply(q, b);
            const auto adj = adjacency_mask(q, n);
            if (!non_diametral_contracted(q, n, ((1u << (n + 1)) - 1) ^ adj, diam)) return false;
            witness = {for_replay(a), for_replay(b)};
            return true;
        })) return true;
    }
    return false;
}

class ShortCertificate {
    const Projections& database;
    const Diametral& diam;
    const std::vector<Cuts> moves;
    const int n;
    const int horizon;
    const int distance_cap;
    const uint64_t budget;
    const bool positive;
    std::unordered_map<Key, int, KeyHash> failures;

    bool terminal(const Word& p, const Graph& g, int depth) const {
        const int left = distance_cap - (horizon - depth);
        const int contraction = std::max(0, std::popcount(g.breakpoint_mask) - 1);
        if (left == 11) return contraction <= 14;
        if (left == 10) return contraction <= 13;
        if (left == 9) return contraction <= 12;
        if (left == 8) return contraction <= 11;
        if (left == 7) return contraction <= 9 || (contraction == 10 &&
            non_diametral_contracted(p, n, g.breakpoint_mask, diam));
        if (left == 6) return contraction <= 8 || (contraction == 9 &&
            database.bound(Order(p.data(), n), g.breakpoint_mask, left) <= left);
        if (left == 5) return contraction <= 6 || (contraction <= 9 &&
            database.bound(Order(p.data(), n), g.breakpoint_mask, left) <= left);
        return false;
    }

    int needed_adjacencies() const {
        const int last = distance_cap - horizon;
        if (last == 8) return n - 11;
        if (last == 7) return n - 10;
        if (last == 6) return n - 9;
        return n - 9;
    }

    bool consider_child(const Word& p, const Cuts& move, int depth, Result& r) {
        if (transitions == budget) {
            r = Result::budget;
            return true;
        }
        ++transitions;
        auto q = p;
        apply(q, move);
        path.push_back(for_replay(move));
        r = visit(q, depth - 1);
        if (r == Result::found) return true;
        path.pop_back();
        return r == Result::budget;
    }

    Result visit(const Word& p, int depth) {
        const Order order(p.data(), n);
        const Graph g(order);
        if (terminal(p, g, depth)) return Result::found;
        const int adj = adjacency_count(g);
        const int need = needed_adjacencies();
        if (!depth || adj + 3 * depth < need) return Result::excluded;
        const auto reflected = mirror_word(order);
        const auto key = std::min(state_key(order), state_key(Order(reflected.data(), n)));
        if (auto it = failures.find(key); it != failures.end() && it->second >= depth)
            return Result::excluded;
        auto status = Result::excluded;
        if (depth == 1 && need - adj >= 2) {
            if (any_large_gain(g, need - adj, [&](const auto& m) {
                if (positive && (changed_cuts(m) & ~g.breakpoint_mask)) return false;
                return consider_child(p, m, depth, status);
            })) return status;
        } else {
            const auto simple = positive ? positive_moves(g) : std::vector<Cuts>{};
            const auto& options = positive ? simple : moves;
            for (const auto& m : options) {
                const int delta = gain(g, m);
                if (positive && delta <= 0) continue;
                if (adj + delta + 3 * (depth - 1) < need) continue;
                if (consider_child(p, m, depth, status)) return status;
            }
        }
        if (failures.size() < (1u << 19)) failures[key] = depth;
        return Result::excluded;
    }

public:
    uint64_t transitions = 0;
    std::vector<Move> path;

    ShortCertificate(const Projections& db, const Diametral& diameter, int size,
                     int steps, int limit, uint64_t cap, bool restrict)
        : database(db), diam(diameter), moves(generators((1u << (size + 1)) - 1)),
          n(size), horizon(steps), distance_cap(limit), budget(cap), positive(restrict) {}

    Result run(const Word& p) { return visit(p, horizon); }
};

std::vector<Move> lift_suffix(Word p, int n, const std::vector<Move>& reduced) {
    std::vector<Move> witness;
    const auto shared = adjacency_mask(p, n);
    std::vector<int> cuts, lengths;
    for (int i = 0; i <= n; ++i) if (!(shared & (1u << i))) cuts.push_back(i);
    if (cuts.empty()) {
        check(reduced.empty(), "identity has a nonempty suffix");
        return witness;
    }
    for (int i = 1; i < int(cuts.size()); ++i) lengths.push_back(cuts[i] - cuts[i-1]);
    for (const auto& m : reduced) {
        std::partial_sum(lengths.begin(), lengths.end(), cuts.begin() + 1);
        for (int i = 1; i < int(cuts.size()); ++i) cuts[i] += cuts[0];
        const int a = m.i, b = m.type ? m.j : m.j + 1, c = m.k;
        check(a >= 0 && a < b && (m.type ? c : b) < int(cuts.size()), "invalid suffix cut");
        const Cuts lifted{uint8_t(cuts[a]), uint8_t(cuts[b]),
                          m.type ? uint8_t(cuts[c]) : uint8_t(0)};
        apply(p, lifted);
        if (m.type) std::rotate(lengths.begin() + a, lengths.begin() + b, lengths.begin() + c);
        else std::reverse(lengths.begin() + a, lengths.begin() + b);
        witness.push_back(for_replay(lifted));
    }
    check(adjacency_mask(p, n) == (1u << (n + 1)) - 1, "lifted suffix failed to sort");
    return witness;
}

} // namespace
