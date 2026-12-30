#include "patterns16.hpp"

namespace {

constexpr int N = 11, K = 12;
constexpr uint32_t full = (1u << K) - 1;
using CycleOrder = std::array<int,K>;

// Mod out translations and reflections of cut labels and traversal reversal.
bool canonical_order(const CycleOrder& cuts) {
    CycleOrder d{};
    int smallest = K;
    for (int i = 0; i < K; ++i) {
        d[i] = (cuts[(i + 1) % K] - cuts[i] + K) % K;
        smallest = std::min({smallest, d[i], K - d[i]});
    }
    if (d[0] != smallest) return false;
    for (int anchor = 0; anchor < K; ++anchor)
        for (bool complement : {false,true}) {
            if ((complement ? K - d[anchor] : d[anchor]) != smallest) continue;
            for (int direction : {1,-1})
                for (int j = 1; j < K; ++j) {
                    const int k = (anchor + j * direction + K) % K;
                    const int value = complement ? K - d[k] : d[k];
                    if (value < d[j]) return false;
                    if (value > d[j]) break;
                }
        }
    return true;
}

class Filter11 {
    const Projections& tables;

    bool tail(const Word& p, int limit) const {
        const auto adj = adjacency_mask(p, N);
        return std::popcount(adj) >= 2 &&
               tables.bound(Order(p.data(), N), full ^ adj, limit) <= limit;
    }

public:
    explicit Filter11(const Projections& tables) : tables(tables) {}
    int proof(const Word& p, bool try_single) const {
        const Graph g(Order(p.data(), N));
        if (try_single && any_large_gain(g, 2, [&](const Cuts& m) {
            auto q = p;
            apply(q, m);
            return tail(q, 6);
        })) return 1;
        for (const auto& first : positive_moves(g)) {
            auto q = p;
            apply(q, first);
            const Graph next(Order(q.data(), N));
            const auto after_two = [&](const Cuts& second) {
                auto w = q;
                apply(w, second);
                return tail(w, 5);
            };
            if (any_large_gain(next, 2, after_two)) return 2;
            for (const auto& second : positive_moves(next))
                if (gain(next, second) == 1 && after_two(second)) return 2;
        }
        return 0;
    }
};

class Collector11 {
    const Filter11 tests;

public:
    std::array<uint64_t,3> counts{};
    OrbitSet kept;
    explicit Collector11(const Projections& tables) : tests(tables) {}
    void consider(const Word& p, bool try_single) {
        const auto reason = tests.proof(p, try_single);
        ++counts[reason];
        if (!reason) kept.try_emplace(orbit_key(p, N), p);
    }
};

void from9(const Projections& tables, const std::string& catalog, int shard, int shards, const std::string& out) {
    OrbitSet seeds;
    for (const auto& row : load(catalog)) {
        const auto p = to_word(row.p);
        if (sorted_lengths(Graph(Order(p.data(),9))) == Signature{10})
            seeds.try_emplace(dihedral_key(p,9), p);
    }
    check(seeds.size() == 858, "incomplete size-nine catalogue");
    Collector11 collector(tables);
    size_t index = 0, selected = 0, generated = 0;
    for (const auto& [key, p] : seeds) {
        if (index++ % shards != size_t(shard)) continue;
        ++selected;
        for (int a = 0; a < K; ++a)
            for (int b = a + 1; b < K; ++b) {
                const auto q = expand(p, N, (1u << a) | (1u << b));
                const auto shared = adjacency_mask(q, N);
                const auto adj = positions(shared);
                check(adj.size() == 2, "invalid expansion");
                for (const int cut : positions(full ^ shared)) {
                    std::array<int,3> cuts{adj[0],adj[1],cut};
                    std::sort(cuts.begin(),cuts.end());
                    auto w = q;
                    const Cuts op{uint8_t(cuts[0]),uint8_t(cuts[1]),uint8_t(cuts[2])};
                    apply(w, op);
                    check(sorted_lengths(Graph(Order(w.data(),N))) == Signature{12}, "wrong predecessor");
                    ++generated;
                    collector.consider(w, true);
                }
            }
    }
    write_words(out, collector.kept, N, "a11_", "12");
    std::cout << "shard,seeds,generated,unresolved,one,two,distinct_unresolved\n";
    std::cout << shard << ',' << selected << ',' << generated;
    for (const auto count : collector.counts) std::cout << ',' << count;
    std::cout << ',' << collector.kept.size() << '\n';
}

void complement(const Projections& tables, int second, int third, int fourth, const std::string& out) {
    check(1 <= second && second <= 6 && 1 <= third && third < K && second != third
          && (fourth == 0 || (0 < fourth && fourth < K && fourth != second && fourth != third)),
          "invalid fixed prefix");
    const auto allowed = sign_masks<K>(false);
    CycleOrder cuts{0,second,third};
    const int fixed = fourth ? 4 : 3;
    if (fourth) cuts[3] = fourth;
    int at = fixed;
    for (int x = 1; x < K; ++x)
        if (x != second && x != third && x != fourth) cuts[at++] = x;
    check(at == K, "invalid complement domain");
    Collector11 collector(tables);
    uint64_t orders = 0, patterns = 0, connected = 0;
    do {
        if (!canonical_order(cuts)) continue;
        ++orders;
        const auto& signs = allowed[triplet_orders(cuts)];
        patterns += signs.size();
        for (const size_t mask : signs) {
            const auto gray = signed_cycle(cuts, mask);
            Word p{};
            if (!local_word<K>(gray, p)) continue;
            ++connected;
            collector.consider(p, false);
        }
    } while (std::next_permutation(cuts.begin() + fixed, cuts.end()));
    write_words(out, collector.kept, N, "b11_", "12");
    std::cout << "second,third,fourth,orders,patterns,connected,unresolved,one,two,distinct_unresolved\n";
    std::cout << second << ',' << third << ',' << fourth << ',' << orders << ',' << patterns << ',' << connected;
    for (const auto count : collector.counts) std::cout << ',' << count;
    std::cout << ',' << collector.kept.size() << '\n';
}

// It suffices to take a superset of the distance-eight kernels. Every other
// kernel already has an upper certificate of cost seven.
void extend(const Projections& tables, const Diametral& d10, const std::string& catalog,
            const std::string& out) {
    const ShortCuts proof(tables, d10);
    Collector12 collector(proof);
    uint64_t loaded = 0, seeds = 0, generated = 0;
    for (const auto& row : load(catalog)) {
        const auto p = to_word(row.p), q = inverse_word(Order(p.data(), N));
        check(row.p.size() == N, "invalid size-eleven predecessor");
        const std::array<Word,2> orientations{p,q};
        const int count = dihedral_key(p,N)==dihedral_key(q,N) ? 1 : 2;
        ++loaded;
        for (int s = 0; s < count; ++s) {
            ++seeds;
            for (int a = 0; a < 13; ++a) {
                const auto middle = expand(orientations[s], 12, 1u << a);
                const auto shared = adjacency_mask(middle, 12);
                check(std::popcount(shared) == 1, "invalid one-adjacency expansion");
                const int i = std::countr_zero(shared);
                for (const int j : positions(full12 ^ shared)) {
                    auto word = middle;
                    const Cuts op{uint8_t(std::min(i,j)), uint8_t(std::max(i,j)), 0};
                    apply(word, op);
                    ++generated;
                    collector.consider(word);
                }
            }
        }
    }
    write_words(out, collector.survivors, 12, "s13_", "13");
    std::cout << "classes,seeds,generated,unresolved,one,two,generic,distinct_unresolved\n";
    std::cout << loaded << ',' << seeds << ',' << generated;
    for (const auto count : collector.counts) std::cout << ',' << count;
    std::cout << ',' << collector.survivors.size() << '\n';
}

}  // namespace

int main(int argc, char** argv) {
    try {
        check(argc >= 3, "provide mode and exact tables");
        const Projections tables(argv[2]);
        const std::string_view mode(argv[1]);
        if (mode == "from9") {
            check(argc == 7, "usage: single11 from9 TABLES D9 SHARD SHARDS OUT");
            const int shard=std::stoi(argv[4]), shards=std::stoi(argv[5]);
            check(0 <= shard && shard < shards, "invalid shard");
            from9(tables, argv[3], shard, shards, argv[6]);
        } else if (mode == "dense") {
            check(argc == 7, "usage: single11 dense TABLES SECOND THIRD FOURTH OUT");
            complement(tables, std::stoi(argv[3]), std::stoi(argv[4]), std::stoi(argv[5]), argv[6]);
        } else if (mode == "extend") {
            check(argc == 6, "usage: single11 extend TABLES D10 INPUT OUTPUT");
            extend(tables, load_diametral(argv[3]), argv[4], argv[5]);
        } else {
            check(false, "unknown mode");
        }
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
