#include "patterns16.hpp"

namespace {

Signature parse_signature(std::string_view text) {
    std::istringstream input{std::string(text)};
    Signature result;
    for (std::string item; std::getline(input, item, '-');) result.push_back(std::stoi(item));
    return result;
}

void two_adjacencies(const Projections& tables, const std::string& path, const std::string& dest) {
    const Signature c38{3,8}, c310{3,10}, c58{5,8};
    const auto d10 = load_diametral(path);
    const ShortCuts proof(tables, d10);
    std::map<Signature, OrbitSet> by_signature;
    std::map<Signature, uint64_t> generated;
    size_t seeds = 0;
    for (const auto& row : load(path)) {
        const auto seed = to_word(row.p);
        if (sorted_lengths(Graph(Order(seed.data(), 10))) != c38) continue;
        ++seeds;
        for (int a = 0; a < 13; ++a)
            for (int b = a + 1; b < 13; ++b) {
                const auto q = expand(seed, 12, (1u << a) | (1u << b));
                const Graph g(Order(q.data(), 12));
                const auto adj = positions(full12 ^ g.breakpoint_mask);
                check(adj.size() == 2, "expected two shared adjacencies");
                for (const int cut : positions(g.breakpoint_mask)) {
                    const auto& target = g.length[g.cycle[cut]] == 8 ? c310 : c58;
                    std::array<int,3> cuts{adj[0],adj[1],cut};
                    std::sort(cuts.begin(), cuts.end());
                    auto w = q;
                    const Cuts move{uint8_t(cuts[0]),uint8_t(cuts[1]),uint8_t(cuts[2])};
                    apply(w, move);
                    if (adjacency_mask(w, 12) || sorted_lengths(Graph(Order(w.data(), 12))) != target) continue;
                    ++generated[target];
                    by_signature[target].try_emplace(orbit_key(w,12), w);
                }
            }
    }
    check(seeds == 22, "incomplete size-ten seeds");
    std::cout << "signature,seeds,generated,distinct,short,unresolved\n";
    for (const auto& [sig, words] : by_signature) {
        const std::string label = sig == c310 ? "3-10" : "5-8";
        OrbitSet rest;
        for (const auto& [key, w] : words)
            if (!proof.proof(w, true)) rest.emplace(key,w);
        std::cout << label << ',' << seeds << ',' << generated[sig] << ',' << words.size() << ','
                  << words.size() - rest.size() << ',' << rest.size() << '\n';
        write_words(dest + "/two_" + label + "_pending.tsv", rest, 12, "r12_", label);
    }
}

class UnsignedCycle {
    std::array<int, 13> order{0};
    Collector12 collector;
    uint64_t patterns = 0, connected = 0;

    void visit(size_t used, uint32_t mask) {
        if (used == order.size()) {
            if (clockwise(order[11], order[12], 0) || clockwise(order[12], 0, order[1])) return;
            ++patterns;
            const auto gray = signed_cycle(order, 0);
            Word p{};
            if (!word_from_matching(gray, p)) return;
            check(std::all_of(p.begin(), p.begin() + 12, [](int x) { return x > 0; }), "negative marker");
            ++connected;
            collector.consider(p);
            return;
        }
        const int a = order[used - 2], b = order[used - 1];
        for (uint32_t free = full12 ^ mask; free; free &= free - 1) {
            const int c = std::countr_zero(free);
            if (clockwise(a, b, c)) continue;
            order[used] = c;
            visit(used + 1, mask | (1u << c));
        }
    }

public:
    explicit UnsignedCycle(const ShortCuts& proof) : collector(proof) {}

    void run(int second, const std::string& out) {
        check(1 <= second && second < 13, "invalid second cut");
        order[1] = second;
        visit(2, 1u | (1u << second));
        write_words(out, collector.survivors, 12, "u" + std::to_string(second) + "_", "13");
        std::cout << "second,patterns,connected,unresolved,one,two,generic,distinct_unresolved\n";
        std::cout << second << ',' << patterns << ',' << connected;
        for (const auto count : collector.counts) std::cout << ',' << count;
        std::cout << ',' << collector.survivors.size() << '\n';
    }
};

const std::set<Signature> empty12{{2,11}, {2,4,7}, {2,5,6}, {4,4,5}};

std::map<Signature, std::set<int>> dependencies(const Signature& target) {
    check(!target.empty() && target.front() == 2 && std::count(target.begin(), target.end(), 2) == 1
          && std::accumulate(target.begin(), target.end(), 0) == 16, "invalid size-fifteen target");
    std::map<Signature, std::set<int>> answer;
    for (size_t i = 1; i < target.size(); ++i) {
        Signature core(target.begin() + 1, target.end());
        --core[i - 1];
        std::sort(core.begin(), core.end());
        if (!empty12.contains(core)) answer[core].insert(target[i] - 1);
    }
    return answer;
}

class Certificates15 {
    std::map<Signature, std::set<Key>> catalogues;

    bool two(const Word& p) const {
        const uint32_t adj = adjacency_mask(p, 15);
        const int gains = std::popcount(adj);
        if (gains >= 4) return true;
        if (gains != 3) return false;
        int n = 0;
        const auto core = reduced_word(Order(p.data(), 15), ((1u << 16) - 1) ^ adj, n);
        check(n == 12, "unexpected core size");
        const auto sig = sorted_lengths(Graph(Order(core.data(), n)));
        if (sig.size() >= 5 || std::count(sig.begin(), sig.end(), 2) >= 2 || empty12.contains(sig))
            return true;
        const auto found = catalogues.find(sig);
        return found != catalogues.end() && !found->second.contains(orbit_key(core, n));
    }

public:
    void include(const Signature& sig, const std::vector<Instance>& words) {
        check(!catalogues.contains(sig), "duplicate catalogue");
        auto& keys = catalogues[sig];
        for (const auto& entry : words) {
            check(entry.p.size() == 12, "wrong catalogue size");
            const auto p = to_word(entry.p);
            check(sorted_lengths(Graph(Order(p.data(), 12))) == sig, "wrong catalogue signature");
            check(keys.insert(orbit_key(p, 12)).second, "repeated catalogue orbit");
        }
    }

    int proof(const Word& p) const {
        const auto one = [](const Word& q) { return std::popcount(adjacency_mask(q, 15)) >= 2; };
        return short_proof(p, 15, one, [this](const Word& q) { return two(q); }, true);
    }
};

void size15(int argc, char** argv) {
    check(argc >= 8 && (argc - 6) % 2 == 0, "usage: routes16 size15 TARGET SHARD SHARDS OUT SIG FILE...");
    const auto target = parse_signature(argv[2]);
    const int shard = std::stoi(argv[3]), shards = std::stoi(argv[4]);
    check(0 <= shard && shard < shards, "invalid shard");
    const auto required = dependencies(target);
    Certificates15 proof;
    std::map<Signature, OrbitSet> sources;
    for (int i = 6; i < argc; i += 2) {
        const auto sig = parse_signature(argv[i]);
        const auto words = load(argv[i + 1]);
        proof.include(sig, words);
        if (!required.contains(sig)) continue;
        auto& seeds = sources[sig];
        for (const auto& row : words) {
            const auto p = to_word(row.p), q = inverse_word(Order(p.data(),12));
            seeds.try_emplace(dihedral_key(p,12), p);
            seeds.try_emplace(dihedral_key(q,12), q);
        }
    }
    check(sources.size() == required.size(), "incomplete dependencies");
    constexpr uint32_t full = (1u << 16) - 1;
    const auto masks = masks_with_three(full);
    OrbitSet unresolved;
    size_t index = 0;
    std::cout << "shard,source,seeds,expanded,generated,unresolved,one,two,generic\n";
    for (const auto& [sig, seeds] : sources) {
        const auto& affected = required.at(sig);
        uint64_t selected = 0, expanded = 0, generated = 0;
        std::array<uint64_t,4> counts{};
        for (const auto& [key, p] : seeds) {
            if (index++ % shards != size_t(shard)) continue;
            ++selected;
            for (const auto mask : masks) {
                const auto q = expand(p, 15, mask);
                const Graph graph(Order(q.data(), 15));
                const auto adj = positions(full ^ graph.breakpoint_mask);
                check(adj.size() == 3, "invalid expansion");
                ++expanded;
                for (const int cut : positions(graph.breakpoint_mask)) {
                    if (!affected.contains(graph.length[graph.cycle[cut]])) continue;
                    std::array<int,4> cuts{adj[0],adj[1],adj[2],cut};
                    std::sort(cuts.begin(), cuts.end());
                    for (const auto& order : inverse_block_orders) {
                        const auto w = reorder(q, cuts, order);
                        check(sorted_lengths(Graph(Order(w.data(),15))) == target, "wrong predecessor signature");
                        ++generated;
                        const int reason = proof.proof(w);
                        ++counts[reason];
                        if (!reason) unresolved.try_emplace(orbit_key(w,15), w);
                    }
                }
            }
        }
        std::cout << shard << ',';
        print_signature(std::cout, sig);
        std::cout << ',' << selected << ',' << expanded << ',' << generated;
        for (const auto count : counts) std::cout << ',' << count;
        std::cout << '\n';
    }
    write_words(argv[5], unresolved, 15, "p15_" + std::to_string(shard) + "_", argv[2]);
}

}  // namespace

int main(int argc, char** argv) {
    try {
        check(argc >= 2, "provide a mode");
        const std::string_view mode(argv[1]);
        if (mode == "size15") {
            size15(argc, argv);
        } else {
            check(argc >= 5, "provide exact tables and output path");
            const Projections tables(argv[2]);
            if (mode == "two") {
                check(argc == 5, "usage: routes16 two TABLES D10 OUTPUT_DIR");
                two_adjacencies(tables, argv[3], argv[4]);
            } else if (mode == "unsigned") {
                check(argc == 6, "usage: routes16 unsigned TABLES D10 SECOND OUT");
                const auto d10 = load_diametral(argv[3]);
                const ShortCuts proof(tables, d10);
                UnsignedCycle(proof).run(std::stoi(argv[4]), argv[5]);
            } else {
                check(false, "unknown mode");
            }
        }
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
