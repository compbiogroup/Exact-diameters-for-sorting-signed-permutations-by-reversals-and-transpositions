#include "round4_search.hpp"

namespace {

constexpr int n = 13;
constexpr uint32_t all_cuts = (1u << (n + 1)) - 1;

Word expansion(Order small, uint32_t selected) {
    std::array<int, 12> starts{}, ends{};
    int current = 0;
    for (int edge = 0; edge <= n; ++edge) {
        if ((selected >> edge) & 1) continue;
        ends[current++] = edge;
        starts[current] = edge + 1;
    }
    check(current == 11, "invalid expansion mask");
    ends[current] = n + 1;
    Word large{};
    int i = 0;
    for (int x = 1; x <= ends[0]; ++x) large[i++] = x;
    for (const int x : small) {
        const int rank = std::abs(x);
        if (x > 0) for (int j = starts[rank]; j <= ends[rank]; ++j) large[i++] = j;
        else for (int j = ends[rank]; j >= starts[rank]; --j) large[i++] = -j;
    }
    for (int x = starts[11]; x <= n; ++x) large[i++] = x;
    check(i == n, "invalid expanded length");
    return large;
}

void generate(const std::vector<Instance>& seeds, int shard, int shards, const std::string& output) {
    check(seeds.size() == 198, "expected 198 seeds");
    const auto full = generators(all_cuts);
    std::array<std::vector<Cuts>, n + 1> incident;
    for (const auto& m : full) for (int a = 0; a <= n; ++a)
        if (changed_cuts(m) & (1u << a)) incident[a].push_back(m);
    uint64_t scanned_seeds = 0, expansions = 0, reverse1 = 0, reverse2 = 0;
    uint64_t reducible = 0, by_cycle = 0, by_one = 0;
    std::vector<uint64_t> possible;
    for (std::size_t ix = shard; ix < seeds.size(); ix += shards) {
        ++scanned_seeds;
        const auto& seed = seeds[ix];
        check(seed.p.size() == 10, "invalid seed");
        const auto word = to_word(seed.p);
        const Order small(word.data(), 10);
        check(!adjacency_mask(word, 10), "the size-ten seed must be reduced");
        for (int a = 0; a <= n - 2; ++a) for (int b = a + 1; b <= n - 1; ++b) for (int c = b + 1; c <= n; ++c) {
            const auto stop = expansion(small, (1u << a) | (1u << b) | (1u << c));
            const auto shared = adjacency_mask(stop, n);
            check(std::popcount(shared) == 3, "expanded seed must have three adjacencies");
            int reduced = 0;
            const auto q = reduced_word(Order(stop.data(), n), all_cuts ^ shared, reduced);
            check(reduced == 10 && q == word, "expansion is not inverted by contraction");
            ++expansions;
            for (const auto& first : full) {
                if (std::popcount(changed_cuts(first) & shared) < 2) continue;
                ++reverse1;
                auto middle = stop;
                apply(middle, first);
                const auto left = adjacency_mask(middle, n);
                if (std::popcount(left) > 1) continue;
                for (const auto& second : (left ? incident[std::countr_zero(left)] : full)) {
                    ++reverse2;
                    auto p = middle;
                    apply(p, second);
                    if (adjacency_mask(p, n)) {
                        ++reducible;
                        continue;
                    }
                    const Order initial(p.data(), n);
                    const Graph g(initial);
                    if (g.c >= 5) {
                        ++by_cycle;
                        continue;
                    }
                    if (any_large_gain(g, 2, [&](const auto& m) {
                        auto q = p;
                        apply(q, m);
                        check(std::popcount(adjacency_mask(q, n)) >= 2, "one-move filter failed replay");
                        return true;
                    })) {
                        ++by_one;
                        continue;
                    }
                    possible.push_back(canonical13(initial));
                }
            }
        }
    }
    const auto occurrences = possible.size();
    std::sort(possible.begin(), possible.end());
    possible.erase(std::unique(possible.begin(), possible.end()), possible.end());
    std::ofstream out(output, std::ios::binary);
    check(bool(out), "failed to open output");
    out.write(reinterpret_cast<const char*>(possible.data()), possible.size() * sizeof(uint64_t));
    check(bool(out), "failed to write output");
    check(reverse2 == reducible + by_cycle + by_one + occurrences, "unclassified generated states");
    std::cout << "shard,seeds,expansions,first_moves,second_moves,reducible,cycle,"
                 "one_operation,residual_occurrences,residual_shard_classes\n"
              << shard << ',' << scanned_seeds << ',' << expansions << ',' << reverse1 << ','
              << reverse2 << ',' << reducible << ',' << by_cycle << ',' << by_one << ','
              << occurrences << ',' << possible.size() << std::endl;
}

std::vector<uint64_t> read_keys(const std::string& file) {
    std::ifstream input(file, std::ios::binary | std::ios::ate);
    check(input.good() && input.tellg() % sizeof(uint64_t) == 0, "invalid key file");
    std::vector<uint64_t> keys(input.tellg() / sizeof(uint64_t));
    input.seekg(0);
    input.read(reinterpret_cast<char*>(keys.data()), keys.size() * sizeof(uint64_t));
    check(input.good(), "invalid key payload");
    return keys;
}

void print_word(const Word& p) {
    for (int j = 0; j < n; ++j) std::cout << (j ? " " : "") << int(p[j]);
}

void filter(const std::vector<uint64_t>& keys, const Diametral& diam, const Projections& db,
            int shard, int shards, int phase, uint64_t cap) {
    BoundedSearch exact(db, n, true);
    const uint64_t short_cap = cap / 4;
    uint64_t total = 0, by_adjacencies = 0, by_one = 0, by_heuristic = 0, by_three = 0;
    uint64_t found = 0, unresolved = 0, candidate10 = 0;
    std::cout << "key,status,stage,transitions,scenario,permutation\n";
    for (std::size_t i = shard; i < keys.size(); i += shards) {
        ++total;
        const auto key = keys[i];
        const auto p = decode13(key);
        const Order order(p.data(), n);
        check(key == canonical13(order) && !adjacency_mask(p, n), "bad reduced key");
        std::vector<Move> witness;
        if (two_adj_certificate(p, Graph(order), diam, witness, true)) {
            ++by_adjacencies;
            by_one += witness.size() == 1;
            continue;
        }
        const std::vector<int> source(order.begin(), order.end());
        witness = candidate(source);
        if (witness.size() <= 9) {
            ++by_heuristic;
            continue;
        }
        if (phase == 0) {
            ++unresolved;
            std::cout << key << ",budget,first_filter,0,";
        } else {
            ShortCertificate prefix(db, diam, n, 3, 9, short_cap, false);
            if (prefix.run(p) == Result::found) {
                ++by_three;
                std::cout << key << ",found,adjacency_and_contraction," << prefix.transitions << ',';
                witness = prefix.path;
            } else {
                const auto out = exact.run(p, 9, cap);
                found += out == Result::found;
                unresolved += out == Result::budget;
                candidate10 += out == Result::excluded;
                std::cout << key << ',' << status_name(out) << ",horizon9," << exact.counts.transitions << ',';
                if (out == Result::found) witness = exact.path;
            }
        }
        write_witness(std::cout, witness);
        std::cout << ',';
        print_word(p);
        std::cout << '\n';
    }
    std::cout.flush();
    std::cerr << shard << ',' << total << ',' << by_adjacencies << ',' << by_heuristic << ','
              << by_three << ',' << found << ',' << unresolved << ',' << candidate10 << ','
              << by_one << '\n';
}

void audit_gain() {
    std::mt19937_64 random(2026112641);
    int comparisons = 0;
    for (int length : {3, 6, 9, 13, 17}) {
        const auto full = generators((1u << (length + 1)) - 1);
        for (int t = 0; t < 800; ++t) {
            Word p{};
            std::iota(p.begin(), p.begin() + length, 1);
            std::shuffle(p.begin(), p.begin() + length, random);
            for (int i = 0; i < length; ++i) if (random() & 1) p[i] = -p[i];
            const Graph g(Order(p.data(), length));
            check(adjacency_mask(p, length) == (((1u << (length + 1)) - 1) ^ g.breakpoint_mask),
                  "adjacency methods disagree");
            int largest = 0;
            for (const auto& m : full) {
                auto q = p;
                apply(q, m);
                const auto delta = std::popcount(adjacency_mask(q, length)) - adjacency_count(g);
                check(gain(g, m) == delta, "gain and literal replay disagree");
                largest = std::max(largest, delta);
                ++comparisons;
            }
            check(can_gain_two(g) == (largest >= 2) &&
                  any_large_gain(g, 3, [](const auto&) { return true; }) == (largest >= 3),
                  "fast gain predicate is incomplete");
            if (length == 13) {
                const auto key = encode13(Order(p.data(), 13));
                check(decode13(key) == p, "bad permutation code");
            }
        }
    }
    std::cout << "gain comparisons=" << comparisons << '\n';
}

} // namespace

int main(int argc, char** argv) {
    try {
        const std::string mode = argc > 1 ? argv[1] : "";
        if (mode == "audit" && argc == 2) audit_gain();
        else if (mode == "generate" && argc == 6) {
            const int shard = std::stoi(argv[3]), shards = std::stoi(argv[4]);
            check(0 <= shard && shard < shards, "invalid shard");
            generate(load(argv[2]), shard, shards, argv[5]);
        } else if (mode == "filter" && argc == 9) {
            const int shard = std::stoi(argv[5]), shards = std::stoi(argv[6]);
            check(0 <= shard && shard < shards, "invalid shard");
            filter(read_keys(argv[4]), load_diametral(argv[2]), Projections(argv[3]),
                   shard, shards, std::stoi(argv[7]), std::stoull(argv[8]));
        } else {
            check(false, "usage: reverse13 audit | generate DIAMETRALS SHARD SHARDS OUTPUT | "
                         "filter DIAMETRALS TABLES KEY_FILE SHARD SHARDS PHASE CAP");
        }
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 2;
    }
}
