#include "common15.hpp"

namespace {

const Signature sig238{2, 3, 8}, sig337{3, 3, 7}, sig346{3, 4, 6};
const Signature sig355{3, 5, 5}, sig445{4, 4, 5};
const std::array<Signature, 3> targets15{{{2, 3, 5, 6}, {2, 4, 4, 6}, {2, 4, 5, 5}}};
const std::set<Signature> empty_catalogues{{2, 11}, {2, 4, 7}, {2, 5, 6}};

using Partition = std::array<uint32_t, 3>;
using Paths5 = Matching<5>;

std::vector<uint32_t> supports_of_size(int k) {
    std::vector<uint32_t> masks;
    for (uint32_t mask = 0; mask <= full12; ++mask)
        if (std::popcount(mask) == k) masks.push_back(mask);
    return masks;
}

std::array<uint32_t, 26> support_images(uint32_t mask) {
    std::array<uint32_t, 26> images{};
    for (int j = 0; j < 13; ++j)
        for (int s = 0; s < 2; ++s)
            for (int cut : positions(mask)) {
                const int k = (j + (s ? -cut : cut) + 13) % 13;
                images[2 * j + s] |= 1u << k;
            }
    return images;
}

template <size_t A, size_t B>
std::vector<Partition> layouts() {
    const auto first = supports_of_size(A), second = supports_of_size(B);
    std::vector<std::array<uint32_t, 26>> images(full12 + 1);
    for (const size_t k : std::set<size_t>{A, B, 5})
        for (const auto mask : supports_of_size(k)) images[mask] = support_images(mask);
    std::set<Partition> unique;
    for (const auto a : first) {
        for (const auto b : second) {
            if (a & b) continue;
            const auto c = full12 ^ (a | b);
            Partition best{full12, full12, full12};
            for (int j = 0; j < 26; ++j) {
                Partition p{images[a][j], images[b][j], images[c][j]};
                if constexpr (A == B) {
                    if (p[0] > p[1]) std::swap(p[0], p[1]);
                } else {
                    if (p[1] > p[2]) std::swap(p[1], p[2]);
                }
                best = std::min(best, p);
            }
            unique.insert(best);
        }
    }
    check(unique.size() == (A == 3 ? 1434 : 1815), "incomplete placement census");
    return {unique.begin(), unique.end()};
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
            const Graph graph(order);
            if (graph.c != 1 || tables.bound(order, graph.breakpoint_mask, limit) > limit) continue;
            Matching<K> m{};
            std::copy_n(graph.gray.begin(), m.size(), m.begin());
            result.insert(m);
        }
    } while (std::next_permutation(p.begin(), p.end()));
    return result;
}

template <size_t K>
std::vector<Matching<K>> without_cheap_closures(const Projections& tables) {
    auto all = cycle_matchings<K>();
    const auto cheap = closures<K>(tables, 2);
    check(cheap.size() == (K == 4 ? 16 : 7), "bad local closure census");
    std::erase_if(all, [&](const auto& g) { return cheap.contains(g); });
    return all;
}

std::optional<Paths5> partial_paths(const Gray12& gray, const std::vector<int>& tail) {
    std::array<int, 13> parent{};
    std::iota(parent.begin(), parent.end(), 0);
    const auto root = [&](int x) {
        while (x != parent[x]) x = parent[x];
        return x;
    };
    for (size_t u = 0; u < gray.size(); ++u) {
        const auto v = gray[u];
        if (v <= u || v >= gray.size()) continue;
        const auto x = root(marker_of(u)), y = root(marker_of(v));
        if (x == y) return std::nullopt;
        parent[x] = y;
    }
    std::array<int, 13> first{};
    first.fill(-1);
    Paths5 paths{};
    paths.fill(255);
    for (int j = 0; j < int(paths.size()); ++j) {
        const int x = root(marker_of(2 * tail[j / 2] + (j & 1)));
        if (first[x] < 0) first[x] = j;
        else {
            check(paths[first[x]] == 255, "too many free endpoints");
            paths[first[x]] = j;
            paths[j] = first[x];
        }
    }
    check(std::find(paths.begin(), paths.end(), 255) == paths.end(), "missing free endpoint");
    return paths;
}

bool joins_all_paths(const Paths5& g, const Paths5& p) {
    int x = 0;
    for (int j = 1; j < 5; ++j) {
        x = p[g[x]];
        if (!x) return false;
    }
    return p[g[x]] == 0;
}

std::string signature_label(const Signature& sig) {
    std::ostringstream out;
    print_signature(out, sig);
    return out.str();
}

template <size_t A, size_t B>
void show_layouts() {
    const auto rows = layouts<A, B>();
    std::cout << "layout,first_mask,second_mask,third_mask\n";
    for (size_t i = 0; i < rows.size(); ++i)
        std::cout << i << ',' << rows[i][0] << ',' << rows[i][1] << ',' << rows[i][2] << '\n';
}

template <size_t A, size_t B>
void dense(const Projections& tables, const Diametral& d10, int first, int last,
           const std::string& output_path, bool audit) {
    const auto rows = layouts<A, B>();
    check(0 <= first && first < last && last <= int(rows.size()), "invalid layout range");
    const auto patternsA = [&] {
        if constexpr (A == 3) return blocked_triangles();
        else return without_cheap_closures<4>(tables);
    }();
    const auto patternsB = without_cheap_closures<B>(tables);
    const auto patternsC = without_cheap_closures<5>(tables);
    const Signature sig{A, B, 5};
    const auto label = signature_label(sig);
    const ShortCuts tests(tables, d10);
    std::map<Paths5, std::vector<uint16_t>> compatible;
    std::ofstream output(output_path);
    check(bool(output), "failed to open residual output");
    std::cout << "layout,first_mask,second_mask,third_mask,sealed,connected,"
                 "unresolved,one,two,generic,distinct_unresolved\n";
    for (int i = first; i < last; ++i) {
        const auto [a, b, c] = rows[i];
        const auto ca = positions(a), cb = positions(b), cc = positions(c);
        Collector12 collector(tests);
        uint64_t sealed = 0, connected = 0;
        for (const auto& x : patternsA) {
            Gray12 gray;
            gray.fill(255);
            install<A>(gray, x, ca);
            for (const auto& y : patternsB) {
                install<B>(gray, y, cb);
                for (const int cut : cc) gray[2 * cut] = gray[2 * cut + 1] = 255;
                const auto paths = partial_paths(gray, cc);
                if (audit) {
                    for (const auto& z : patternsC) {
                        install<5>(gray, z, cc);
                        Word word{};
                        const bool valid = word_from_matching(gray, word);
                        check(valid == (paths && joins_all_paths(z, *paths)),
                              "path test disagrees with literal traversal");
                        if (valid)
                            check(sorted_lengths(Graph(Order(word.data(), 12))) == sig,
                                  "wrong completed signature");
                    }
                }
                if (!paths) {
                    ++sealed;
                    continue;
                }
                auto [it, fresh] = compatible.try_emplace(*paths);
                auto& indices = it->second;
                if (fresh)
                    for (size_t j = 0; j < patternsC.size(); ++j)
                        if (joins_all_paths(patternsC[j], *paths)) indices.push_back(j);
                connected += indices.size();
                for (const auto j : indices) {
                    install<5>(gray, patternsC[j], cc);
                    Word word{};
                    check(word_from_matching(gray, word), "invalid completed permutation");
                    collector.consider(word);
                }
            }
        }
        write_words(output, collector.survivors, 12, "b" + std::to_string(i) + "_", label);
        output.flush();
        std::cout << i << ',' << a << ',' << b << ',' << c << ',' << sealed << ',' << connected;
        for (const auto count : collector.counts) std::cout << ',' << count;
        std::cout << ',' << collector.survivors.size() << std::endl;
    }
    check(bool(output), "failed writing residual words");
}

const Signature& target_sig(std::string_view label) {
    for (const auto& sig : targets15)
        if (signature_label(sig) == label) return sig;
    if (label == "3-5-5") return sig355;
    if (label == "4-4-5") return sig445;
    throw std::runtime_error("unexpected target");
}

void merge(int argc, char** argv) {
    check(argc >= 5, "usage: round15 merge SIG OUT INPUT...");
    const auto& sig = target_sig(argv[2]);
    const int n = std::accumulate(sig.begin(), sig.end(), 0) - 1;
    size_t before = 0;
    OrbitSet kept;
    for (int i = 4; i < argc; ++i) {
        for (const auto& row : load(argv[i])) {
            check(int(row.p.size()) == n, "wrong permutation length in merge");
            const auto word = to_word(row.p);
            check(sorted_lengths(Graph(Order(word.data(), n))) == sig, "wrong merge signature");
            kept.try_emplace(orbit_key(word, n), word);
            ++before;
        }
    }
    write_words(argv[3], kept, n, n == 12 ? "c12_" : "c15_", argv[2]);
    std::cout << "before_merge,distinct\n" << before << ',' << kept.size() << '\n';
}

class Certificates15 {
    std::map<Signature, std::set<Key>> catalogues;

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
        const auto sig = sorted_lengths(Graph(Order(core.data(), n)));
        if (sig.size() >= 5 || std::count(sig.begin(), sig.end(), 2) >= 2 ||
            empty_catalogues.contains(sig)) return true;
        const auto it = catalogues.find(sig);
        return it != catalogues.end() && !it->second.contains(orbit_key(core, n));
    }

public:
    void add(const std::string& path, const Signature& sig) {
        auto& catalogue = catalogues[sig];
        for (const auto& row : load(path)) {
            check(row.p.size() == 12, "wrong catalogue length");
            const auto word = to_word(row.p);
            check(sorted_lengths(Graph(Order(word.data(), 12))) == sig, "wrong catalogue signature");
            check(catalogue.insert(orbit_key(word, 12)).second, "repeated catalogue entry");
        }
    }

    int proof(const Word& word) const {
        return short_proof(word, 15, one, [this](const Word& q) { return two(q); }, true);
    }
};

Signature split_cycle(const Signature& sig, int length) {
    auto target = sig;
    ++*std::find(target.begin(), target.end(), length);
    target.push_back(2);
    std::sort(target.begin(), target.end());
    return target;
}

void enumerate15(char** argv) {
    constexpr uint32_t full = (1u << 16) - 1;
    const auto& target = target_sig(argv[2]);
    check(target.size() == 4, "expected a size-fifteen target");
    const auto masks = masks_with_three(full);
    const int shard = std::stoi(argv[8]), shards = std::stoi(argv[9]);
    check(0 <= shard && shard < shards, "invalid shard");
    const std::array<Signature, 5> signatures{sig238, sig337, sig346, sig355, sig445};
    Certificates15 tests;
    std::map<Signature, OrbitSet> sources;
    for (size_t i = 0; i < signatures.size(); ++i) {
        const auto& sig = signatures[i];
        tests.add(argv[3 + i], sig);
        if (std::none_of(sig.begin(), sig.end(), [&](int k) { return split_cycle(sig, k) == target; })) continue;
        auto& seeds = sources[sig];
        for (const auto& row : load(argv[3 + i])) {
            const auto word = to_word(row.p), inv = inverse_word(Order(word.data(), 12));
            seeds.try_emplace(dihedral_key(word, 12), word);
            seeds.try_emplace(dihedral_key(inv, 12), inv);
        }
    }
    std::set<Signature> expected;
    for (size_t i = 1; i < target.size(); ++i) {
        Signature core(target.begin() + 1, target.end());
        --core[i - 1];
        std::sort(core.begin(), core.end());
        if (!empty_catalogues.contains(core)) expected.insert(core);
    }
    for (const auto& sig : expected) check(sources.contains(sig), "uncertified predecessor source");
    check(sources.size() == expected.size(), "spurious predecessor source");
    OrbitSet survivors;
    size_t ix = 0;
    std::cout << "shard,source,seeds,expanded,generated,unresolved,one,two,generic\n";
    for (const auto& [sig, seeds] : sources) {
        std::set<int> eligible;
        for (const int length : sig)
            if (split_cycle(sig, length) == target) eligible.insert(length);
        uint64_t selected = 0, expanded = 0, generated = 0;
        std::array<uint64_t, 4> counts{};
        for (const auto& [key, word] : seeds) {
            if (ix++ % shards != size_t(shard)) continue;
            ++selected;
            for (const auto mask : masks) {
                const auto q = expand(word, 15, mask);
                const Graph graph(Order(q.data(), 15));
                const auto adj = positions(full ^ graph.breakpoint_mask);
                check(adj.size() == 3, "invalid expansion");
                ++expanded;
                for (const int outside : positions(graph.breakpoint_mask)) {
                    if (!eligible.contains(graph.length[graph.cycle[outside]])) continue;
                    std::array<int, 4> cuts{adj[0], adj[1], adj[2], outside};
                    std::sort(cuts.begin(), cuts.end());
                    for (const auto& order : inverse_block_orders) {
                        const auto p = reorder(q, cuts, order);
                        ++generated;
                        check(sorted_lengths(Graph(Order(p.data(), 15))) == target,
                              "incorrect reverse extension");
                        const int reason = tests.proof(p);
                        ++counts[reason];
                        if (!reason) survivors.try_emplace(orbit_key(p, 15), p);
                    }
                }
            }
        }
        std::cout << shard << ',' << signature_label(sig) << ',' << selected << ',' << expanded << ',' << generated;
        for (const auto count : counts) std::cout << ',' << count;
        std::cout << '\n';
    }
    write_words(argv[10], survivors, 15, "p15_" + std::to_string(shard) + "_", argv[2]);
}

}  // namespace

int main(int argc, char** argv) {
    try {
        check(argc >= 2, "provide a mode");
        const std::string_view mode(argv[1]);
        if (mode == "merge") {
            merge(argc, argv);
        } else if (mode == "size15") {
            check(argc == 11, "usage: round15 size15 SIG C238 C337 C346 C355 C445 SHARD SHARDS OUT");
            enumerate15(argv);
        } else if (mode == "layouts") {
            check(argc == 3, "usage: round15 layouts SIG");
            const auto& sig = target_sig(argv[2]);
            check(sig.size() == 3, "expected a size-twelve placement");
            if (sig == sig355) show_layouts<3, 5>();
            else show_layouts<4, 4>();
        } else {
            check(argc >= 4, "provide exact tables and size-ten catalogue");
            const Projections tables(argv[2]);
            const auto d10 = load_diametral(argv[3]);
            if (mode == "local") {
                check(argc == 8, "usage: round15 local TABLES D10 D9 SHARD SHARDS OUT");
                const int shard = std::stoi(argv[5]), shards = std::stoi(argv[6]);
                check(0 <= shard && shard < shards, "invalid shard");
                const ShortCuts tests(tables, d10);
                enumerate_local(argv[4], shard, shards, tests, argv[7]);
            } else if (mode == "dense") {
                check(argc == 9, "usage: round15 dense TABLES D10 SIG FIRST LAST OUT AUDIT");
                const auto& sig = target_sig(argv[4]);
                check(sig.size() == 3, "expected a size-twelve signature");
                const int first = std::stoi(argv[5]), last = std::stoi(argv[6]);
                const bool audit = std::stoi(argv[8]) == 1;
                if (sig == sig355) dense<3, 5>(tables, d10, first, last, argv[7], audit);
                else dense<4, 4>(tables, d10, first, last, argv[7], audit);
            } else {
                check(false, "unknown mode");
            }
        }
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
