#define RT_DIAMETER_EMBEDDED
#include "diameter_search.cpp"
#undef RT_DIAMETER_EMBEDDED

namespace {

int adjacency_count(const Graph& g) {
    return g.cuts - std::popcount(g.breakpoint_mask);
}

int gain(const Graph& g, Cuts m) {
    const int a = 2 * m[0], b = 2 * m[1], c = 2 * m[2];
    const auto shared = [&](int i, int j) { return int(g.gray[i] == j); };
    const int before = shared(a, a + 1) + shared(b, b + 1) + (c ? shared(c, c + 1) : 0);
    if (!c) return shared(a, b) + shared(a + 1, b + 1) - before;
    return shared(a, b + 1) + shared(b, c + 1) + shared(c, a + 1) - before;
}

std::vector<Cuts> positive_moves(const Graph& g) {
    std::vector<Cuts> moves;
    for (int u = 0; u < 2 * g.cuts; ++u) {
        int v = g.gray[u];
        if (u >= v || u / 2 == v / 2) continue;
        const int a = u / 2, b = v / 2;
        if ((u % 2) == (v % 2)) {
            moves.push_back({uint8_t(a), uint8_t(b), 0});
        } else if ((u % 2) == 0) {
            for (int k = 0; k < a; ++k)
                if ((g.breakpoint_mask >> k) & 1) moves.push_back({uint8_t(k), uint8_t(a), uint8_t(b)});
            for (int k = b + 1; k < g.cuts; ++k)
                if ((g.breakpoint_mask >> k) & 1) moves.push_back({uint8_t(a), uint8_t(b), uint8_t(k)});
        } else {
            for (int k = a + 1; k < b; ++k)
                if ((g.breakpoint_mask >> k) & 1) moves.push_back({uint8_t(a), uint8_t(k), uint8_t(b)});
        }
    }
    std::sort(moves.begin(), moves.end());
    moves.erase(std::unique(moves.begin(), moves.end()), moves.end());
    return moves;
}

int best_gain(const Graph& g) {
    int best = 0;
    for (auto move : positive_moves(g)) best = std::max(best, gain(g, move));
    return best;
}

class Progress {
    int n;
    int target = 0;
    bool positive = true;
    uint64_t cap = 0;

    Result visit(const Word& p, int depth) {
        const Graph g(Order(p.data(), n));
        const int adj = adjacency_count(g);
        if (adj >= target) return Result::found;
        if (depth == 0 || adj + 3 * depth < target) return Result::excluded;
        const auto moves = positive ? positive_moves(g) : generators((1u << g.cuts) - 1);
        std::array<std::vector<Cuts>, 7> eligible;
        for (const auto& m : moves) {
            if (transitions == cap) return Result::budget;
            ++transitions;
            const int added = gain(g, m);
            if (adj + added >= target) {
                path.push_back(for_replay(m));
                return Result::found;
            }
            if (adj + added + 3 * (depth - 1) >= target)
                eligible[added + 3].push_back(m);
        }
        for (int i = 6; i >= 0; --i) {
            for (const auto& m : eligible[i]) {
                Word q = p;
                apply(q, m);
                path.push_back(for_replay(m));
                auto result = visit(q, depth - 1);
                if (result != Result::excluded) return result;
                path.pop_back();
            }
        }
        return Result::excluded;
    }

public:
    uint64_t transitions = 0;
    std::vector<Move> path;

    explicit Progress(int size) : n(size) {}

    Result run(const Word& p, int moves, int adjacencies, uint64_t budget, bool use_positive) {
        positive = use_positive;
        cap = budget;
        target = adjacencies;
        transitions = 0;
        path.clear();
        return visit(p, moves);
    }
};

void row(const Instance& instance, int one, uint64_t cap) {
    const int n = instance.p.size();
    const auto p = to_word(instance.p);
    const Graph g(Order(p.data(), n));
    Progress probe(n);
    for (int k : {2, 3, 4}) {
        auto result = probe.run(p, k, k + 1, cap, true);
        bool used_all = result != Result::found;
        uint64_t transitions = probe.transitions;
        if (used_all) {
            result = probe.run(p, k, k + 1, cap, false);
            transitions += probe.transitions;
        }
        std::vector<Move> moves;
        auto q = instance.p;
        if (result == Result::found) {
            moves = probe.path;
            for (const auto& m : moves) apply_move(q, m);
        }
        const Word end = to_word(q);
        const int final_adjacencies = adjacency_count(Graph(Order(end.data(), n)));
        check(result != Result::found ||
              (moves.size() <= static_cast<std::size_t>(k) && final_adjacencies >= k + 1),
              "adjacency certificate fails C++ replay");
        std::cout << instance.id << ',' << signature(g) << ',' << g.c << ',' << one << ','
                  << k << ',' << k + 1 << ',' << status_name(result) << ','
                  << (used_all ? "all" : "positive") << ',' << transitions << ','
                  << moves.size() << ',' << final_adjacencies << ',';
        write_witness(std::cout, moves);
        std::cout << ',';
        for (int j = 0; j < n; ++j) {
            if (j) std::cout << ' ';
            std::cout << instance.p[j];
        }
        std::cout << '\n';
        if (result == Result::found) break;
    }
}

void sample(const std::vector<Instance>& old, int per_signature, uint64_t seed) {
    std::unordered_set<Key, KeyHash> seen;
    for (const auto& item : old) {
        check(item.p.size() == 13, "expected n=13 in prior panel");
        const auto word = to_word(item.p);
        seen.insert(canonical_key(Order(word.data(), 13)));
    }
    std::map<std::string, int> count;
    count["14"] = 0;
    for (int a = 2; a <= 7; ++a) count[std::to_string(a) + "-" + std::to_string(14 - a)] = 0;
    for (int a = 2; a <= 4; ++a) for (int b = a; b <= (14 - a) / 2; ++b)
        count[std::to_string(a) + "-" + std::to_string(b) + "-" + std::to_string(14 - a - b)] = 0;
    std::mt19937_64 random(seed);
    const std::size_t target = per_signature * count.size();
    uint64_t draws = 0, accepted = 0;
    while (accepted < target) {
        check(++draws <= 100'000'000, "sampling quotas did not fill");
        std::array<int8_t, 13> p;
        std::iota(p.begin(), p.end(), 1);
        std::shuffle(p.begin(), p.end(), random);
        for (auto& x : p) if (random() & 1) x = -x;
        const Graph g(p);
        if (g.c > 3 || adjacency_count(g)) continue;
        const auto name = signature(g);
        if (count.at(name) >= per_signature || best_gain(g) >= 2) continue;
        if (!seen.insert(canonical_key(p)).second) continue;
        std::cout << "critical_" << name << '_' << ++count.at(name) << ' ' << name;
        for (const auto x : p) std::cout << ' ' << int(x);
        std::cout << '\n';
        ++accepted;
    }
    std::cerr << "draws=" << draws << " retained=" << accepted << " signatures=" << count.size() << '\n';
}

void audit() {
    std::mt19937_64 random(2026112611);
    uint64_t comparisons = 0;
    for (int n = 2; n <= 20; ++n) {
        for (int t = 0; t < 80; ++t) {
            Word p{};
            std::iota(p.begin(), p.begin() + n, 1);
            std::shuffle(p.begin(), p.begin() + n, random);
            for (int i = 0; i < n; ++i) if (random() & 1) p[i] = -p[i];
            const Graph g(Order(p.data(), n));
            const auto fast = positive_moves(g);
            for (const auto& m : generators((1u << (n + 1)) - 1)) {
                Word q = p;
                apply(q, m);
                check(gain(g, m) == adjacency_count(Graph(Order(q.data(), n))) - adjacency_count(g),
                      "incorrect gain");
                const uint32_t mc = (1u << m[0]) | (1u << m[1]) | (m[2] ? (1u << m[2]) : 0);
                if ((mc & g.breakpoint_mask) == mc) {
                    check((gain(g, m) > 0) == std::binary_search(fast.begin(), fast.end(), m),
                          "positive generator incomplete");
                }
                ++comparisons;
            }
        }
    }
    std::cout << "gain comparisons=" << comparisons << '\n';
}

} // namespace

#ifndef RT_PROGRESS_EMBEDDED
int main(int argc, char** argv) {
    try {
        if (argc == 2 && std::string_view(argv[1]) == "audit") {
            audit();
        } else if (argc == 5 && std::string_view(argv[1]) == "sample") {
            const int count = std::stoi(argv[3]);
            check(count > 0, "signature quota must be positive");
            sample(load(argv[2]), count, std::stoull(argv[4]));
        } else {
            check(argc == 3, "usage: n13_progress audit | sample PRIOR COUNT SEED | INPUT CAP");
            const uint64_t cap = std::stoull(argv[2]);
            std::cout << "id,signature,cycles,max_gain_one,depth,target,status,search,transitions,"
                         "moves,final_adjacencies,scenario,permutation\n";
            for (const auto& item : load(argv[1])) {
                const auto p = to_word(item.p);
                check(item.p.size() == 13, "expected n=13");
                const Graph g(Order(p.data(), 13));
                if (g.c > 3 || adjacency_count(g)) continue;
                const int one = best_gain(g);
                if (one < 2) row(item, one, cap);
            }
        }
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 2;
    }
}
#endif
