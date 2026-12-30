// Compile with the include paths for round6/src and round6/src/dam.
#include "round4_search.hpp"
#include "orbit6.hpp"

namespace {

using Signature = std::vector<int>;
using OrbitSet = std::map<Key, Word>;

Key dihedral_key(const Word& word, int n) {
    return cyclic_core_key(Graph(Order(word.data(), n)));
}

Key orbit_key(const Word& word, int n) {
    return std::min(dihedral_key(word, n), dihedral_key(inverse_word(Order(word.data(), n)), n));
}

Signature sorted_lengths(const Graph& graph) {
    Signature result(graph.length.begin(), graph.length.begin() + graph.c);
    std::sort(result.begin(), result.end());
    return result;
}

Word expand(const Word& seed, int n, uint32_t adjacency_values) {
    std::array<int, rt::max_n + 2> start{}, end{};
    int rank = 0;
    for (int value = 0; value <= n; ++value) {
        if (adjacency_values & (1u << value)) continue;
        end[rank++] = value;
        start[rank] = value + 1;
    }
    end[rank] = n + 1;
    Word result{};
    int index = 0;
    for (int i = 1; i <= end[0]; ++i) result[index++] = i;
    for (int index_in_seed = 0; index_in_seed < rank - 1; ++index_in_seed) {
        const int x = seed[index_in_seed];
        if (x > 0) {
            for (int j = start[x]; j <= end[x]; ++j) result[index++] = j;
        } else {
            for (int j = end[-x]; j >= start[-x]; --j) result[index++] = -j;
        }
    }
    for (int i = start[rank]; i <= n; ++i) result[index++] = i;
    check(index == n, "invalid expansion");
    return result;
}

// These three signed block orders are closed under taking inverses.
constexpr std::array<std::array<int, 3>, 3> inverse_block_orders{{
    {3, 2, 1},
    {-2, -3, 1},
    {3, -1, -2},
}};

Word reorder(const Word& word, const std::array<int, 4>& cuts,
             const std::array<int, 3>& order) {
    Word result = word;
    int index = cuts.front();
    for (const int block : order) {
        if (block > 0) {
            for (int i = cuts[block - 1]; i < cuts[block]; ++i) result[index++] = word[i];
        } else {
            for (int i = cuts[-block]; i > cuts[-block - 1]; --i) result[index++] = -word[i - 1];
        }
    }
    return result;
}

template <class Certificate>
bool two_cycle_prefix(const Word& p, const Graph& graph, const Certificate& check_tail) {
    const int n = graph.cuts - 1;
    for (int a = 0; a <= n; ++a) {
        const int b = graph.gray[2 * a] / 2;
        if (a >= b || graph.gray[2 * a] != 2 * b + 1 || graph.gray[2 * a + 1] != 2 * b)
            continue;
        for (int c = a + 1; c < b; ++c) {
            for (int u = 2 * c; u <= 2 * c + 1; ++u) {
                const int v = graph.gray[u];
                const int d = v / 2;
                if (a <= d && d <= b) continue;
                const auto& order = inverse_block_orders[((u ^ v) & 1) ? 0 : d < a ? 1 : 2];
                const std::array<int, 4> cuts = d < a ? std::array{d, a, c, b}
                                                      : std::array{a, c, b, d};
                const auto q = reorder(p, cuts, order);
                check(std::popcount(adjacency_mask(q, n)) >= 3, "2-cycle prefix failed replay");
                if (check_tail(q)) return true;
            }
        }
    }
    return false;
}

template <class OneMove, class TwoMoves>
int short_proof(const Word& p, int n, const OneMove& one, const TwoMoves& two, bool generic) {
    const Graph graph(Order(p.data(), n));
    check(adjacency_count(graph) == 0, "short filters expect a reduced word");
    if (any_large_gain(graph, 2, [&](const Cuts& move) {
        auto q = p;
        apply(q, move);
        return one(q);
    })) return 1;
    if (two_cycle_prefix(p, graph, two)) return 2;
    if (!generic) return 0;

    for (const Cuts& first : positive_moves(graph)) {
        auto middle = p;
        apply(middle, first);
        const Graph next(Order(middle.data(), n));
        const auto tail = [&](const Cuts& second) {
            auto q = middle;
            apply(q, second);
            return two(q);
        };
        if (adjacency_count(next) == 1) {
            if (any_large_gain(next, 2, tail)) return 3;
        } else {
            if (one(middle)) return 1;
            for (const Cuts& second : positive_moves(next))
                if (tail(second)) return 3;
        }
    }
    return 0;
}

class ShortCuts {
    const Projections& tables;
    const Diametral& diametral10;

    bool one(const Word& q) const {
        constexpr int n = 12;
        const uint32_t shared = adjacency_mask(q, n);
        const int adj = std::popcount(shared);
        if (adj >= 3) return true;  // 1 + D(9) = 8
        if (adj != 2) return false;
        return non_diametral_contracted(q, n, ((1u << (n + 1)) - 1) ^ shared, diametral10);
    }

    bool two(const Word& q) const {
        constexpr int n = 12;
        const uint32_t shared = adjacency_mask(q, n);
        const int adj = std::popcount(shared);
        if (adj >= 4) return true;  // 2 + D(8) = 8
        if (adj != 3) return false;
        return tables.bound(Order(q.data(), n), ((1u << (n + 1)) - 1) ^ shared, 9) <= 6;
    }

public:
    ShortCuts(const Projections& db, const Diametral& d10) : tables(db), diametral10(d10) {}

    int proof(const Word& p, bool generic) const {
        return short_proof(p, 12, [this](const Word& q) { return one(q); },
                           [this](const Word& q) { return two(q); }, generic);
    }
};

int filter12(const std::string& input, const std::string& table_path, const std::string& root_path,
             std::string_view choice, int shard, int shards, bool generic) {
    const Projections tables(table_path);
    const auto diametral10 = load_diametral(root_path);
    const ShortCuts verify(tables, diametral10);
    std::ifstream file(input);
    check(file.good(), "cannot open candidate file");
    std::map<std::string, std::array<size_t, 4>> counts;
    size_t eligible = 0;
    for (std::string line; std::getline(file, line);) {
        const auto first = line.find(' ');
        const auto second = line.find(' ', first + 1);
        const std::string sig = line.substr(first + 1, second - first - 1);
        if (choice != "all" && sig != choice) continue;
        if (eligible++ % shards != size_t(shard)) continue;
        std::istringstream values(line.substr(second + 1));
        Word p{};
        for (int i = 0, x; i < 12; ++i) {
            values >> x;
            check(bool(values), "invalid candidate row");
            p[i] = x;
        }
        const int reason = verify.proof(p, generic);
        ++counts[sig][reason];
        if (!reason) std::cout << line << '\n';
    }
    for (const auto& [sig, reasons] : counts) {
        std::cerr << sig;
        for (const auto count : reasons) std::cerr << ',' << count;
        std::cerr << '\n';
    }
    return 0;
}

int filter15(const std::string& input, const std::string& roots, bool generic) {
    constexpr int n = 15;
    std::set<Key> known;
    for (const auto& inst : load(roots)) {
        check(inst.p.size() == 12, "incorrect core size");
        known.insert(orbit_key(to_word(inst.p), 12));
    }
    const auto one = [](const Word& q) {
        return std::popcount(adjacency_mask(q, n)) >= 2;  // 1 + D(13) = 10
    };
    const auto two = [&](const Word& q) {
        const uint32_t shared = adjacency_mask(q, n);
        const int adj = std::popcount(shared);
        if (adj >= 4) return true;  // 2 + D(11) = 10
        if (adj != 3) return false;
        int reduced = 0;
        const Word core = reduced_word(Order(q.data(), n), ((1u << (n + 1)) - 1) ^ shared, reduced);
        check(reduced == 12, "expected a size-twelve contraction");
        const auto sig = sorted_lengths(Graph(Order(core.data(), reduced)));
        // The size-twelve census covers only the five specified signatures.
        return (sig == Signature{2, 11} || sig == Signature{2, 2, 9} ||
                sig == Signature{2, 3, 8} || sig == Signature{2, 4, 7} ||
                sig == Signature{2, 5, 6}) && !known.contains(orbit_key(core, reduced));
    };
    std::map<std::string, std::array<size_t, 4>> counts;
    for (const auto& inst : load(input)) {
        check(inst.p.size() == n, "incorrect candidate size");
        const int reason = short_proof(to_word(inst.p), n, one, two, generic);
        ++counts[inst.panel][reason];
        if (!reason) {
            std::cout << inst.id << ' ' << inst.panel;
            for (const int x : inst.p) std::cout << ' ' << x;
            std::cout << '\n';
        }
    }
    for (const auto& [sig, reasons] : counts) {
        std::cerr << sig;
        for (const auto count : reasons) std::cerr << ',' << count;
        std::cerr << '\n';
    }
    return 0;
}

std::vector<int> positions(uint32_t mask) {
    std::vector<int> result;
    for (; mask; mask &= mask - 1) result.push_back(std::countr_zero(mask));
    return result;
}

std::set<Signature> targets(std::string_view scope) {
    if (scope == "core12") return {{2, 11}, {2, 2, 9}, {2, 3, 8}, {2, 4, 7}, {2, 5, 6}};
    if (scope == "extra12") return {{2, 2, 3, 6}, {2, 2, 4, 5}};
    if (scope == "two15") return {{2, 2, 12}, {2, 2, 3, 9}, {2, 2, 4, 8},
                                  {2, 2, 5, 7}, {2, 2, 6, 6}};
    check(scope == "all", "unknown target scope");
    return {};
}

void print_signature(std::ostream& out, const Signature& sig) {
    for (size_t i = 0; i < sig.size(); ++i) {
        if (i) out << '-';
        out << sig[i];
    }
}

int run(int n, const std::string& one_move_seeds, const std::string& two_move_seeds,
        const std::set<Signature>& wanted, const std::string& output) {
    const uint32_t all = (1u << (n + 1)) - 1;
    std::map<Signature, OrbitSet> candidates;
    const auto admit = [&](const Word& word) {
        if (adjacency_mask(word, n)) return;
        const Graph graph(Order(word.data(), n));
        const auto sig = sorted_lengths(graph);
        if (sig.front() != 2 || (!wanted.empty() && !wanted.contains(sig))) return;
        candidates[sig].try_emplace(orbit_key(word, n), word);
    };
    for (const int added : {2, 3}) {
        const auto& path = added == 2 ? one_move_seeds : two_move_seeds;
        if (path == "-") continue;
        OrbitSet seeds;
        for (const auto& entry : load(path)) {
            check(int(entry.p.size()) == n - added, "invalid seed size");
            const Word word = to_word(entry.p);
            check(!adjacency_mask(word, n - added), "seed must be reduced");
            // Inversion preserves distance but does not commute with a positional move.
            // Generate from both dihedral orbits when the input lists full symmetry classes.
            const Word inv = inverse_word(Order(word.data(), n - added));
            seeds.try_emplace(dihedral_key(word, n - added), word);
            seeds.try_emplace(dihedral_key(inv, n - added), inv);
        }
        std::vector<uint32_t> masks;
        for (uint32_t mask = 0; mask < all; ++mask)
            if (std::popcount(mask) == added) masks.push_back(mask);
        size_t expanded = 0;
        size_t tried = 0;
        for (const auto& [key, seed] : seeds) {
            const auto root_sig = sorted_lengths(Graph(Order(seed.data(), n - added)));
            bool relevant = wanted.empty();
            for (auto sig : wanted) {
                sig.erase(sig.begin());
                if (added == 2) relevant |= sig == root_sig;
                else for (size_t i = 0; i < sig.size(); ++i) {
                    if (sig[i] <= 2) continue;
                    auto shortened = sig;
                    --shortened[i];
                    std::sort(shortened.begin(), shortened.end());
                    relevant |= shortened == root_sig;
                }
            }
            if (!relevant) continue;
            for (const uint32_t mask : masks) {
                const Word large = expand(seed, n, mask);
                const uint32_t shared = adjacency_mask(large, n);
                check(std::popcount(shared) == added, "expansion changed a breakpoint");
                ++expanded;
                if (added == 2) {
                    const auto cuts = positions(shared);
                    auto prior = large;
                    const Cuts reverse{uint8_t(cuts[0]), uint8_t(cuts[1]), 0};
                    apply(prior, reverse);
                    admit(prior);
                    ++tried;
                } else {
                    const auto adj = positions(shared);
                    for (const int outside : positions(all ^ shared)) {
                        std::array<int, 4> cuts{adj[0], adj[1], adj[2], outside};
                        std::sort(cuts.begin(), cuts.end());
                        for (const auto& order : inverse_block_orders) {
                            admit(reorder(large, cuts, order));
                            ++tried;
                        }
                    }
                }
            }
        }
        std::cerr << "adjacencies=" << added << ", roots=" << seeds.size()
                  << ", expansions=" << expanded << ", rearrangements=" << tried << '\n';
    }
    std::ofstream stream(output);
    check(bool(stream), "failed to open output");
    size_t index = 0;
    for (const auto& [sig, words] : candidates) {
        print_signature(std::cerr, sig);
        std::cerr << ',' << words.size() << '\n';
        for (const auto& [key, word] : words) {
            stream << "s" << index++ << ' ';
            print_signature(stream, sig);
            for (int i = 0; i < n; ++i) stream << ' ' << int(word[i]);
            stream << '\n';
        }
    }
    std::cerr << "total=" << index << '\n';
    return 0;
}

}  // namespace

#ifndef RT_TWO_CYCLE_EMBEDDED
int main(int argc, char** argv) {
    try {
        if (argc == 5 && std::string_view(argv[1]) == "filter15")
            return filter15(argv[2], argv[3], std::stoi(argv[4]) == 1);
        if (argc == 9 && std::string_view(argv[1]) == "filter12")
            return filter12(argv[2], argv[3], argv[4], argv[5], std::stoi(argv[6]),
                            std::stoi(argv[7]), std::stoi(argv[8]) == 1);
        check(argc == 6, "usage: two_cycle_cut N ROOTS_ONE_MOVE ROOTS_TWO_MOVES SCOPE OUTPUT");
        return run(std::stoi(argv[1]), argv[2], argv[3], targets(argv[4]), argv[5]);
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
#endif
