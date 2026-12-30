#include "supports346.hpp"

namespace {

const Signature sig346{3, 4, 6};
const Signature sig337{3, 3, 7};
const Signature sig247{2, 4, 7};
const Signature sig2347{2, 3, 4, 7};

std::vector<Layout> layouts346() {
    const auto triples = masks_by_size(3), quadruples = masks_by_size(4);
    std::vector<Layout> cells;
    for (const auto a : triples)
        for (const auto b : quadruples)
            if (!(a & b) && ordered_layout(a, b) == Layout{a, b}) cells.emplace_back(a, b);
    check(cells.size() == 2340, "incomplete support census");
    return cells;
}

struct Compatibility {
    uint32_t before_local_filter = 0;
    std::vector<uint16_t> retained;
};

void complement(const Projections& tables, const Diametral& d10, const std::string& output_path,
                int first, int last, bool audit) {
    const auto layouts = layouts346();
    check(0 <= first && first < last && last <= int(layouts.size()), "invalid layout interval");
    const auto triangles = blocked_triangles();
    const auto four = cycle_matchings<4>();
    const auto six = cycle_matchings<6>();
    const auto cheap4 = closures<4>(tables, 2);
    const auto cheap6 = closures<6>(tables, 3);
    check(four.size() == 48 && six.size() == 3840 && cheap4.size() == 16 && cheap6.size() == 672,
          "incomplete cycle template census");
    std::vector<uint8_t> keep6;
    for (const auto& g : six) keep6.push_back(!cheap6.contains(g));
    const ShortCuts tests(tables, d10);
    std::map<Paths6, Compatibility> cache;
    std::ofstream output(output_path);
    check(bool(output), "failed to open residual output");
    std::cout << "layout,first_mask,second_mask,sealed,connected,after_local_filter,"
                 "unresolved,one,two,generic,distinct_unresolved\n";
    for (int i = first; i < last; ++i) {
        const auto [a, b] = layouts[i];
        const auto c3 = positions(a), c4 = positions(b), c6 = positions(full12 ^ (a | b));
        Collector12 collector(tests);
        uint64_t sealed = 0, before = 0, after = 0;
        for (const auto& x : triangles) {
            Gray12 gray;
            gray.fill(255);
            install<3>(gray, x, c3);
            for (const auto& y : four) {
                install<4>(gray, y, c4);
                for (const int cut : c6) gray[2 * cut] = gray[2 * cut + 1] = 255;
                const auto links = paths(gray, c6);
                if (!links) {
                    ++sealed;
                    if (audit) {
                        for (const auto& z : six) {
                            install<6>(gray, z, c6);
                            Word w{};
                            check(!word_from_matching(gray, w), "a sealed path admitted a full traversal");
                        }
                    }
                    continue;
                }
                auto [entry, fresh] = cache.try_emplace(*links);
                auto& row = entry->second;
                if (fresh) {
                    for (size_t j = 0; j < six.size(); ++j) {
                        if (!connected(six[j], *links)) continue;
                        ++row.before_local_filter;
                        if (keep6[j]) row.retained.push_back(j);
                    }
                }
                before += row.before_local_filter;
                if (audit) {
                    uint32_t realized = 0, survived = 0;
                    for (size_t j = 0; j < six.size(); ++j) {
                        install<6>(gray, six[j], c6);
                        Word word{};
                        const bool is_word = word_from_matching(gray, word);
                        check(is_word == connected(six[j], *links), "path test disagrees with literal traversal");
                        if (is_word) {
                            ++realized;
                            survived += keep6[j];
                        }
                    }
                    check(realized == row.before_local_filter && survived == row.retained.size(),
                          "bad cached count");
                }
                if (cheap4.contains(y)) continue;
                after += row.retained.size();
                for (const auto j : row.retained) {
                    install<6>(gray, six[j], c6);
                    Word word{};
                    check(word_from_matching(gray, word), "invalid retained permutation");
                    collector.consider(word);
                }
            }
        }
        write_words(output, collector.survivors, 12, "b" + std::to_string(i) + "_", "3-4-6");
        output.flush();
        std::cout << i << ',' << a << ',' << b << ',' << sealed << ',' << before << ',' << after;
        for (const auto count : collector.counts) std::cout << ',' << count;
        std::cout << ',' << collector.survivors.size() << std::endl;
    }
    check(bool(output), "failed writing residual words");
}

void merge_words(int argc, char** argv, int n, const Signature& wanted, std::string_view label,
                 const std::string& prefix) {
    check(argc >= 4, "usage: round14 merge12|merge15 OUT INPUT...");
    OrbitSet words;
    size_t retained = 0;
    for (int i = 3; i < argc; ++i) {
        for (const auto& row : load(argv[i])) {
            check(int(row.p.size()) == n, "invalid merge word length");
            const auto word = to_word(row.p);
            check(sorted_lengths(Graph(Order(word.data(), n))) == wanted, "invalid merge signature");
            words.try_emplace(orbit_key(word, n), word);
            ++retained;
        }
    }
    write_words(argv[2], words, n, prefix, label);
    std::cout << "before_merge,distinct\n" << retained << ',' << words.size() << '\n';
}

class Certificates15 {
    std::set<Key> catalogue;

    static bool one(const Word& word) {
        return std::popcount(adjacency_mask(word, 15)) >= 2;
    }

    bool two(const Word& word) const {
        constexpr uint32_t full = (1u << 16) - 1;
        const uint32_t shared = adjacency_mask(word, 15);
        const int adj = std::popcount(shared);
        if (adj >= 4) return true;
        if (adj != 3) return false;
        int n = 0;
        const auto core = reduced_word(Order(word.data(), 15), full ^ shared, n);
        check(n == 12, "expected core size twelve");
        const auto sig = sorted_lengths(Graph(Order(core.data(), 12)));
        if (sig.size() >= 5 || sig == sig247) return true;
        return (sig == sig337 || sig == sig346) && !catalogue.contains(orbit_key(core, 12));
    }

public:
    explicit Certificates15(const OrbitSet& seeds) {
        for (const auto& [key, word] : seeds) catalogue.insert(orbit_key(word, 12));
    }

    int proof(const Word& word) const {
        return short_proof(word, 15, one, [this](const Word& q) { return two(q); }, true);
    }
};

void enumerate_n15(const std::string& path337, const std::string& path346,
                   int shard, int shards, const std::string& output_path) {
    constexpr uint32_t full = (1u << 16) - 1;
    const auto masks = masks_with_three(full);
    OrbitSet seeds;
    for (const auto& path : {path337, path346})
        for (const auto& row : load(path)) {
            check(row.p.size() == 12, "wrong catalogue length");
            const auto word = to_word(row.p);
            const auto sig = sorted_lengths(Graph(Order(word.data(), 12)));
            check(sig == sig337 || sig == sig346, "wrong catalogue signature");
            const auto inv = inverse_word(Order(word.data(), 12));
            seeds.try_emplace(dihedral_key(word, 12), word);
            seeds.try_emplace(dihedral_key(inv, 12), inv);
        }
    const Certificates15 tests(seeds);
    OrbitSet survivors;
    size_t ix = 0, selected = 0, expanded = 0, generated = 0, valid = 0;
    std::array<uint64_t, 4> counts{};
    for (const auto& [key, seed] : seeds) {
        if (ix++ % shards != size_t(shard)) continue;
        ++selected;
        const auto sig = sorted_lengths(Graph(Order(seed.data(), 12)));
        const int affected_length = sig == sig337 ? 3 : 6;
        for (const uint32_t mask : masks) {
            const Word q = expand(seed, 15, mask);
            const Graph g(Order(q.data(), 15));
            const auto adj = positions(full ^ g.breakpoint_mask);
            check(adj.size() == 3, "invalid expansion");
            ++expanded;
            for (const int outside : positions(g.breakpoint_mask)) {
                if (g.length[g.cycle[outside]] != affected_length) continue;
                std::array<int, 4> cuts{adj[0], adj[1], adj[2], outside};
                std::sort(cuts.begin(), cuts.end());
                for (const auto& order : inverse_block_orders) {
                    const auto word = reorder(q, cuts, order);
                    ++generated;
                    if (sorted_lengths(Graph(Order(word.data(), 15))) != sig2347) continue;
                    ++valid;
                    const int reason = tests.proof(word);
                    ++counts[reason];
                    if (!reason) survivors.try_emplace(orbit_key(word, 15), word);
                }
            }
        }
    }
    write_words(output_path, survivors, 15, "p15_" + std::to_string(shard) + "_", "2-3-4-7");
    std::cout << "shard,seeds,expanded,generated,valid_signature,unresolved,one,two,generic,distinct_unresolved\n";
    std::cout << shard << ',' << selected << ',' << expanded << ',' << generated << ',' << valid;
    for (const auto count : counts) std::cout << ',' << count;
    std::cout << ',' << survivors.size() << '\n';
}

}  // namespace

int main(int argc, char** argv) {
    try {
        check(argc >= 2, "provide a mode");
        const std::string_view mode(argv[1]);
        if (mode == "merge12") {
            merge_words(argc, argv, 12, sig346, "3-4-6", "c12_");
        } else if (mode == "merge15") {
            merge_words(argc, argv, 15, sig2347, "2-3-4-7", "c15_");
        } else if (mode == "layouts") {
            const auto cells = layouts346();
            std::cout << "layout,first_mask,second_mask\n";
            for (size_t i = 0; i < cells.size(); ++i)
                std::cout << i << ',' << cells[i].first << ',' << cells[i].second << '\n';
        } else if (mode == "size15") {
            check(argc == 7, "usage: round14 size15 CATALOG337 CATALOG346 SHARD SHARDS OUT");
            const int shard = std::stoi(argv[4]), shards = std::stoi(argv[5]);
            check(0 <= shard && shard < shards, "invalid shard");
            enumerate_n15(argv[2], argv[3], shard, shards, argv[6]);
        } else {
            check(argc >= 4, "provide BFS tables and the full catalogue of size ten");
            const Projections tables(argv[2]);
            const auto d10 = load_diametral(argv[3]);
            if (mode == "local") {
                check(argc == 8, "usage: round14 local TABLES D10 D9 SHARD SHARDS OUT");
                const int shard = std::stoi(argv[5]), shards = std::stoi(argv[6]);
                check(0 <= shard && shard < shards, "invalid shard");
                const ShortCuts tests(tables, d10);
                enumerate_local(argv[4], shard, shards, tests, argv[7]);
            } else if (mode == "blocked") {
                check(argc == 8, "usage: round14 blocked TABLES D10 FIRST LAST OUT AUDIT");
                complement(tables, d10, argv[6], std::stoi(argv[4]), std::stoi(argv[5]),
                           std::stoi(argv[7]) == 1);
            } else {
                check(false, "unknown mode");
            }
        }
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
