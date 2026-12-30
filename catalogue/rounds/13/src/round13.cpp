#define RT_TWO_CYCLE_EMBEDDED
#include "two_cycle_cut.cpp"
#undef RT_TWO_CYCLE_EMBEDDED

#include <optional>

namespace {

constexpr int number_of_cuts = 13;
constexpr uint32_t full12 = (1u << number_of_cuts) - 1;

template <size_t K>
using Matching = std::array<uint8_t, 2 * K>;

using Gray12 = Matching<number_of_cuts>;
using Layout = std::pair<uint32_t, uint32_t>;

template <size_t K>
std::vector<Matching<K>> cycle_matchings() {
    std::array<int, K> order{};
    std::iota(order.begin(), order.end(), 0);
    std::vector<Matching<K>> result;
    do {
        for (uint32_t signs = 0; signs < (1u << K); signs += 2) {
            Matching<K> gray{};
            for (size_t i = 0; i < K; ++i) {
                const int a = order[i];
                const int b = order[(i + 1) % K];
                const int u = 2 * a + ((signs >> a) & 1);
                const int v = (2 * b + ((signs >> b) & 1)) ^ 1;
                gray[u] = v;
                gray[v] = u;
            }
            result.push_back(gray);
        }
    } while (std::next_permutation(order.begin() + 1, order.end()));
    return result;
}

std::vector<Matching<3>> blocked_triangles() {
    std::set<Matching<3>> feasible;
    for (const Word macros : {Word{2, 1}, Word{-1, -2}, Word{-2, 1}, Word{2, -1}}) {
        const Graph graph(Order(macros.data(), 2));
        check(graph.c == 1 && graph.length[0] == 3, "a local template is not a 3-cycle");
        Matching<3> gray{};
        std::copy_n(graph.gray.begin(), gray.size(), gray.begin());
        feasible.insert(gray);
    }
    std::vector<Matching<3>> blocked;
    for (const auto& pattern : cycle_matchings<3>())
        if (!feasible.contains(pattern)) blocked.push_back(pattern);
    check(feasible.size() == 4 && blocked.size() == 4, "incorrect local classification");
    return blocked;
}

std::vector<uint32_t> masks_with_three(uint32_t full) {
    std::vector<uint32_t> result;
    for (uint32_t mask = 0; mask < full; ++mask)
        if (std::popcount(mask) == 3) result.push_back(mask);
    return result;
}

Layout layout_key(uint32_t a, uint32_t b) {
    Layout best{a, b};
    uint32_t reflected_a = 0, reflected_b = 0;
    for (int i = 0; i < number_of_cuts; ++i) {
        const int j = (number_of_cuts - i) % number_of_cuts;
        reflected_a |= ((a >> i) & 1) << j;
        reflected_b |= ((b >> i) & 1) << j;
    }
    const auto rotate = [](uint32_t x) {
        return ((x << 1) & full12) | (x >> (number_of_cuts - 1));
    };
    for (int i = 0; i < number_of_cuts; ++i) {
        best = std::min(best, Layout{std::min(a, b), std::max(a, b)});
        best = std::min(best, Layout{std::min(reflected_a, reflected_b), std::max(reflected_a, reflected_b)});
        a = rotate(a);
        b = rotate(b);
        reflected_a = rotate(reflected_a);
        reflected_b = rotate(reflected_b);
    }
    return best;
}

std::vector<Layout> all_layouts() {
    const auto masks = masks_with_three(full12);
    std::vector<Layout> result;
    for (const uint32_t a : masks)
        for (const uint32_t b : masks)
            if (a < b && !(a & b) && layout_key(a, b) == Layout{a, b}) result.emplace_back(a, b);
    check(result.size() == 700, "incomplete table of triangle supports");
    return result;
}

int marker_of(int end) {
    const int marker = end / 2 + (end & 1);
    return marker == number_of_cuts ? 0 : marker;
}

template <size_t K>
void install(Gray12& gray, const Matching<K>& relative, const std::vector<int>& support) {
    for (size_t i = 0; i < 2 * K; ++i) {
        const int j = relative[i];
        gray[2 * support[i / 2] + (i & 1)] = 2 * support[j / 2] + (j & 1);
    }
}

std::optional<Matching<7>> join_marker_paths(const Gray12& partial, const std::vector<int>& seven) {
    std::array<uint8_t, number_of_cuts> parent{};
    std::iota(parent.begin(), parent.end(), 0);
    const auto root = [&](int marker) {
        while (marker != parent[marker]) marker = parent[marker];
        return marker;
    };
    for (size_t a = 0; a < partial.size(); ++a) {
        const int b = partial[a];
        if (b <= int(a) || b >= int(partial.size())) continue;
        const int u = root(marker_of(a)), v = root(marker_of(b));
        if (u == v) return std::nullopt;
        parent[u] = v;
    }
    std::array<int, number_of_cuts> first{};
    first.fill(-1);
    Matching<7> links{};
    links.fill(255);
    for (int e = 0; e < 14; ++e) {
        const int component = root(marker_of(2 * seven[e / 2] + (e & 1)));
        const int other = first[component];
        if (other < 0) {
            first[component] = e;
        } else {
            check(links[other] == 255, "a marker path has more than two ends");
            links[other] = e;
            links[e] = other;
        }
    }
    check(std::find(links.begin(), links.end(), 255) == links.end(), "a marker path has a missing end");
    return links;
}

bool joins_all_paths(const Matching<7>& gray, const Matching<7>& links) {
    int position = 0;
    for (int j = 1; j < 7; ++j) {
        position = links[gray[position]];
        if (position == 0) return false;
    }
    return links[gray[position]] == 0;
}

bool word_from_matching(const Gray12& gray, Word& word) {
    constexpr int ends = 2 * number_of_cuts;
    std::array<uint8_t, ends> labels{};
    uint32_t seen = 0;
    int position = 0;
    for (int j = 0; j < ends; j += 2) {
        if (seen & (1u << position)) return false;
        const int mate = gray[position];
        labels[position] = j;
        labels[mate] = j + 1;
        seen |= (1u << position) | (1u << mate);
        position = mate & 1 ? mate + 1 : mate - 1;
        if (position == ends) position = 0;
        if (position == -1) position = ends - 1;
    }
    check(position == 0 && std::popcount(seen) == ends, "invalid alternating traversal");
    for (int i = 0; i < 12; ++i) {
        const int a = labels[2 * i + 1], b = labels[2 * i + 2];
        word[i] = a < b ? (a + 1) / 2 : -(a / 2);
    }
    return true;
}

class Collector12 {
    const ShortCuts& short_cuts;

public:
    std::array<uint64_t, 4> counts{};
    OrbitSet survivors;

    explicit Collector12(const ShortCuts& tests) : short_cuts(tests) {}

    void consider(const Word& word) {
        const int reason = short_cuts.proof(word, true);
        ++counts[reason];
        if (!reason) survivors.try_emplace(orbit_key(word, 12), word);
    }
};

void write_words(std::ostream& out, const OrbitSet& words, int n, const std::string& prefix,
                 std::string_view signature_label) {
    size_t index = 0;
    for (const auto& [key, word] : words) {
        out << prefix << index++ << ' ' << signature_label;
        for (int i = 0; i < n; ++i) out << ' ' << int(word[i]);
        out << '\n';
    }
}

void write_words(const std::string& path, const OrbitSet& words, int n, const std::string& prefix,
                 std::string_view signature_label) {
    std::ofstream out(path);
    check(bool(out), "failed to open output");
    write_words(out, words, n, prefix, signature_label);
    check(bool(out), "failed to write words");
}

Word inverse_triangle_order(const Word& expanded, const std::vector<int>& cuts,
                            const std::array<int, 2>& blocks) {
    Word result = expanded;
    int index = cuts[0];
    for (const int block : blocks) {
        if (block > 0) {
            for (int i = cuts[block - 1]; i < cuts[block]; ++i) result[index++] = expanded[i];
        } else {
            for (int i = cuts[-block]; i > cuts[-block - 1]; --i) result[index++] = -expanded[i - 1];
        }
    }
    return result;
}

void enumerate_local(const std::string& catalog, int shard, int shards,
                     const ShortCuts& tests, const std::string& result_path) {
    const auto masks = masks_with_three(full12);
    OrbitSet seeds;
    for (const auto& row : load(catalog)) {
        check(row.p.size() == 9, "invalid seed");
        const auto word = to_word(row.p);
        if (sorted_lengths(Graph(Order(word.data(), 9))) == Signature{3, 7})
            seeds.try_emplace(dihedral_key(word, 9), word);
    }
    check(seeds.size() == 1178, "incomplete set of size-nine seeds");
    const std::array<std::array<int, 2>, 3> orders{{{-1, -2}, {-2, 1}, {2, -1}}};
    Collector12 collector(tests);
    size_t position = 0, selected = 0;
    for (const auto& [key, seed] : seeds) {
        if (position++ % shards != size_t(shard)) continue;
        ++selected;
        for (const uint32_t mask : masks) {
            const auto expanded = expand(seed, 12, mask);
            const auto cuts = positions(adjacency_mask(expanded, 12));
            check(cuts.size() == 3, "incorrect expansion");
            for (const auto& order : orders) collector.consider(inverse_triangle_order(expanded, cuts, order));
        }
    }
    write_words(result_path, collector.survivors, 12, "l" + std::to_string(shard) + "_", "3-3-7");
    std::cout << "shard,seeds,expanded,generated,unresolved,one,two,generic,distinct_unresolved\n";
    std::cout << shard << ',' << selected << ',' << selected * masks.size() << ','
              << selected * masks.size() * 3;
    for (const auto value : collector.counts) std::cout << ',' << value;
    std::cout << ',' << collector.survivors.size() << '\n';
}

void enumerate_blocked(int shard, int shards, int first, int last, const ShortCuts& tests,
                       const std::string& result_path, bool audit) {
    const auto layouts = all_layouts();
    check(first >= 0 && first <= last && last <= int(layouts.size()), "invalid interval of layouts");
    const auto triangles = blocked_triangles();
    const auto long_variants = cycle_matchings<7>();
    check(long_variants.size() == 46080, "incomplete list of 7-cycles");
    std::map<Matching<7>, std::vector<uint16_t>> compatibility;
    std::ofstream output(result_path);
    check(bool(output), "failed to open output");
    std::cout << "layout,first_mask,second_mask,sealed,connected,unresolved,one,two,generic,distinct_unresolved\n";
    for (int i = first; i < last; ++i) {
        if (i % shards != shard) continue;
        const auto [a, b] = layouts[i];
        const auto p = positions(a), q = positions(b), seven = positions(full12 ^ (a | b));
        Collector12 collector(tests);
        uint64_t connected = 0, sealed = 0;
        for (const auto& first_cycle : triangles) {
            Gray12 gray;
            gray.fill(255);
            install<3>(gray, first_cycle, p);
            for (const auto& second_cycle : triangles) {
                install<3>(gray, second_cycle, q);
                for (const int cut : seven) gray[2 * cut] = gray[2 * cut + 1] = 255;
                const auto links = join_marker_paths(gray, seven);
                if (!links) {
                    ++sealed;
                    continue;
                }
                auto [entry, fresh] = compatibility.try_emplace(*links);
                auto& good = entry->second;
                if (fresh) {
                    for (size_t variant = 0; variant < long_variants.size(); ++variant)
                        if (joins_all_paths(long_variants[variant], *links)) good.push_back(variant);
                }
                connected += good.size();
                if (audit) {
                    size_t actual = 0;
                    for (const auto& variant : long_variants) {
                        install<7>(gray, variant, seven);
                        Word word{};
                        const bool linked = word_from_matching(gray, word);
                        check(linked == joins_all_paths(variant, *links), "marker-path filter disagrees with literal traversal");
                        actual += linked;
                    }
                    check(actual == good.size(), "invalid cache of admissible 7-cycles");
                }
                for (const auto ix : good) {
                    install<7>(gray, long_variants[ix], seven);
                    Word word{};
                    check(word_from_matching(gray, word), "a retained graph is unrealizable");
                    collector.consider(word);
                }
            }
        }
        write_words(output, collector.survivors, 12, "b" + std::to_string(i) + "_", "3-3-7");
        std::cout << i << ',' << a << ',' << b << ',' << sealed << ',' << connected;
        for (const auto value : collector.counts) std::cout << ',' << value;
        std::cout << ',' << collector.survivors.size() << std::endl;
    }
    check(bool(output), "failed to write residual search instances");
}

void merge12(int argc, char** argv) {
    check(argc >= 4, "usage: round13 merge12 OUT INPUT...");
    OrbitSet words;
    size_t retained = 0;
    for (int i = 3; i < argc; ++i) {
        for (const auto& row : load(argv[i])) {
            check(row.p.size() == 12, "wrong size in merge12");
            const auto word = to_word(row.p);
            check(sorted_lengths(Graph(Order(word.data(), 12))) == Signature{3, 3, 7}, "wrong signature in merge12");
            words.try_emplace(orbit_key(word, 12), word);
            ++retained;
        }
    }
    write_words(argv[2], words, 12, "c12_", "3-3-7");
    std::cout << "before_merge,distinct\n" << retained << ',' << words.size() << '\n';
}

class Certificates15 {
    std::set<Key> known;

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
        check(n == 12, "expected a core of size twelve");
        const auto sig = sorted_lengths(Graph(Order(core.data(), 12)));
        if (sig.size() >= 5) return true;  // WDM bound 13 - c
        return (sig == Signature{3, 3, 7} || sig == Signature{2, 3, 8}) &&
               !known.contains(orbit_key(core, 12));
    }

public:
    explicit Certificates15(const OrbitSet& seeds) {
        for (const auto& [key, seed] : seeds) known.insert(orbit_key(seed, 12));
    }

    int proof(const Word& word) const {
        return short_proof(word, 15, one, [this](const Word& q) { return two(q); }, true);
    }
};

void enumerate_n15(const std::string& three_seeds, const std::string& two_seeds,
                   int shard, int shards, const std::string& result_path) {
    constexpr uint32_t full = (1u << 16) - 1;
    const auto masks = masks_with_three(full);
    OrbitSet seeds;
    for (const auto& path : {three_seeds, two_seeds})
        for (const auto& row : load(path)) {
            check(row.p.size() == 12, "wrong seed size for n=15");
            const auto word = to_word(row.p);
            const auto sig = sorted_lengths(Graph(Order(word.data(), 12)));
            check(sig == Signature{3, 3, 7} || sig == Signature{2, 3, 8}, "wrong n=15 seed signature");
            const auto inv = inverse_word(Order(word.data(), 12));
            seeds.try_emplace(dihedral_key(word, 12), word);
            seeds.try_emplace(dihedral_key(inv, 12), inv);
        }
    const Certificates15 certificates(seeds);
    const Signature wanted{2, 3, 3, 8};
    OrbitSet survivors;
    size_t index = 0, selected = 0, expanded_count = 0, generated = 0, valid_signature = 0;
    std::array<uint64_t, 4> counts{};
    for (const auto& [key, seed] : seeds) {
        if (index++ % shards != size_t(shard)) continue;
        ++selected;
        const auto sig = sorted_lengths(Graph(Order(seed.data(), 12)));
        const int affected_length = sig.front() == 2 ? 2 : 7;
        for (const uint32_t mask : masks) {
            const Word expanded = expand(seed, 15, mask);
            const Graph g(Order(expanded.data(), 15));
            const auto adj = positions(full ^ g.breakpoint_mask);
            check(adj.size() == 3, "invalid three-adjacency expansion");
            ++expanded_count;
            for (const int outside : positions(g.breakpoint_mask)) {
                if (g.length[g.cycle[outside]] != affected_length) continue;
                std::array<int, 4> cuts{adj[0], adj[1], adj[2], outside};
                std::sort(cuts.begin(), cuts.end());
                for (const auto& order : inverse_block_orders) {
                    const auto word = reorder(expanded, cuts, order);
                    ++generated;
                    if (sorted_lengths(Graph(Order(word.data(), 15))) != wanted) continue;
                    ++valid_signature;
                    const int reason = certificates.proof(word);
                    ++counts[reason];
                    if (!reason) survivors.try_emplace(orbit_key(word, 15), word);
                }
            }
        }
    }
    write_words(result_path, survivors, 15, "p15_" + std::to_string(shard) + "_", "2-3-3-8");
    std::cout << "shard,seeds,expanded,generated,valid_signature,unresolved,one,two,generic,distinct_unresolved\n";
    std::cout << shard << ',' << selected << ',' << expanded_count << ',' << generated << ',' << valid_signature;
    for (const auto value : counts) std::cout << ',' << value;
    std::cout << ',' << survivors.size() << '\n';
}

void merge15(int argc, char** argv) {
    check(argc >= 4, "usage: round13 merge15 OUT INPUT...");
    OrbitSet words;
    size_t retained = 0;
    for (int i = 3; i < argc; ++i) {
        for (const auto& row : load(argv[i])) {
            check(row.p.size() == 15, "wrong size in merge15");
            const auto word = to_word(row.p);
            check(sorted_lengths(Graph(Order(word.data(), 15))) == Signature{2, 3, 3, 8}, "wrong signature in merge15");
            words.try_emplace(orbit_key(word, 15), word);
            ++retained;
        }
    }
    write_words(argv[2], words, 15, "c15_", "2-3-3-8");
    std::cout << "before_merge,distinct\n" << retained << ',' << words.size() << '\n';
}

}  // namespace

int main(int argc, char** argv) {
    try {
        check(argc >= 2, "provide a mode");
        const std::string_view mode(argv[1]);
        if (mode == "merge12") {
            merge12(argc, argv);
            return 0;
        }
        if (mode == "merge15") {
            merge15(argc, argv);
            return 0;
        }
        if (mode == "size15") {
            check(argc == 7, "usage: round13 size15 SEEDS_337 SEEDS_238 SHARD SHARDS OUT");
            const int shard = std::stoi(argv[4]), shards = std::stoi(argv[5]);
            check(0 <= shard && shard < shards, "invalid shard");
            enumerate_n15(argv[2], argv[3], shard, shards, argv[6]);
            return 0;
        }
        if (mode == "layouts") {
            const auto layouts = all_layouts();
            std::cout << "layout,first_mask,second_mask\n";
            for (size_t i = 0; i < layouts.size(); ++i)
                std::cout << i << ',' << layouts[i].first << ',' << layouts[i].second << '\n';
            return 0;
        }
        check(argc >= 4, "provide tables and the full size-ten catalog");
        const Projections tables(argv[2]);
        const auto d10 = load_diametral(argv[3]);
        const ShortCuts tests(tables, d10);
        if (mode == "local") {
            check(argc == 8, "usage: round13 local TABLES D10 D9 SHARD SHARDS OUT");
            const int shard = std::stoi(argv[5]), shards = std::stoi(argv[6]);
            check(0 <= shard && shard < shards, "invalid shard");
            enumerate_local(argv[4], shard, shards, tests, argv[7]);
        } else if (mode == "blocked") {
            check(argc == 10, "usage: round13 blocked TABLES D10 SHARD SHARDS FIRST LAST OUT AUDIT");
            const int shard = std::stoi(argv[4]), shards = std::stoi(argv[5]);
            check(0 <= shard && shard < shards, "invalid shard");
            enumerate_blocked(shard, shards, std::stoi(argv[6]), std::stoi(argv[7]), tests,
                              argv[8], std::stoi(argv[9]) == 1);
        } else {
            check(false, "unknown mode");
        }
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
