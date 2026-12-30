#include "round4_search.hpp"

namespace {

constexpr std::array<int, 16> diameter_upper{0, 1, 2, 3, 4, 4, 5, 6, 6, 7, 8, 8, 9, 9, 10, 11};

struct EndOfCertificate {
    const char* method = "";
    int bound = -1;
};

class Decisions {
    const Projections& tables;
    const Diametral& diametral10;
    const int n;
    const bool positive;
    const uint64_t cap;
    Failures failed;

    Result branch(const Word& word, const Cuts& move, int depth, int steps) {
        if (transitions == cap) return Result::budget;
        ++transitions;
        auto next = word;
        apply(next, move);
        prefix.push_back(for_replay(move));
        const auto result = visit(next, depth - 1, steps - 1);
        if (result != Result::found) prefix.pop_back();
        return result;
    }

    Result visit(const Word& word, int depth, int steps) {
        const Order order(word.data(), n);
        const Graph graph(order);
        const uint32_t cuts = graph.breakpoint_mask;
        const int small = cuts ? std::popcount(cuts) - 1 : 0;
        if (small <= 9) {
            const int d = tables.bound(order, cuts, depth);
            if (d > depth) return Result::excluded;
            tail = {"bfs", d};
            return Result::found;
        }
        if (diameter_upper[small] <= depth) {
            tail = {"diameter", diameter_upper[small]};
            return Result::found;
        }
        if (graph.cuts - graph.c <= depth) {
            tail = {"wdm", graph.cuts - graph.c};
            return Result::found;
        }
        if (!steps || base_bound(order, graph) > depth) return Result::excluded;
        if (small == 10) {
            int ignored = 0;
            const auto q = reduced_word(order, cuts, ignored);
            const bool diametral = diametral10.contains(state_key(Order(q.data(), 10)));
            if (diametral) return Result::excluded; // D(10) = 8, tested above.
            if (depth == 7) {
                tail = {"catalog10", 7};
                return Result::found;
            }
        }

        Key key{};
        if (!positive) {
            if (depth < 7 && tables.bound(order, cuts, depth) > depth)
                return Result::excluded;
            if (depth < 10 && excluded_by_family_projection(order, depth))
                return Result::excluded;
            key = reduced_key(order, cuts);
            if (failed.excludes(key, depth)) return Result::excluded;
        }

        std::array<std::vector<Cuts>, 4> groups;
        if (positive) {
            for (const auto& move : positive_moves(graph)) {
                const int added = gain(graph, move);
                check(added >= 1 && added <= 3, "invalid positive move");
                groups[added].push_back(move);
            }
        } else {
            for (const auto& move : generators(cuts)) {
                if (!could_pass_odd_bound(graph, move, depth)) continue;
                const int added = gain(graph, move);
                check(0 <= added && added <= 3, "a breakpoint move destroyed an adjacency");
                groups[added].push_back(move);
            }
        }
        for (int i = 3; i >= 0; --i)
            for (const auto& move : groups[i]) {
                const auto result = branch(word, move, depth, steps);
                if (result != Result::excluded) return result;
            }
        if (!positive) failed.remember(key, depth);
        return Result::excluded;
    }

public:
    std::vector<Move> prefix;
    EndOfCertificate tail;
    uint64_t transitions = 0;

    Decisions(const Projections& db, const Diametral& d10, int size, bool only_positive, uint64_t budget)
        : tables(db), diametral10(d10), n(size), positive(only_positive), cap(budget) {}

    Result run(const Word& word, int limit, int steps) {
        prefix.clear();
        tail = {};
        transitions = 0;
        const auto result = visit(word, limit, steps);
        if (result == Result::found) {
            auto q = word;
            for (const auto& m : prefix) {
                const Cuts move{uint8_t(m.i), uint8_t(m.type ? m.j : m.j + 1),
                                m.type ? uint8_t(m.k) : uint8_t(0)};
                apply(q, move);
            }
            const Order order(q.data(), n);
            const Graph g(order);
            const int small = g.breakpoint_mask ? std::popcount(g.breakpoint_mask) - 1 : 0;
            const std::string_view method(tail.method);
            check(small == n - std::popcount(adjacency_mask(q, n)) || small == 0, "inconsistent contraction");
            check(int(prefix.size()) + tail.bound <= limit && tail.bound >= 0, "incorrect positive certificate");
            if (method == "bfs") check(small <= 9 && tables.bound(order, g.breakpoint_mask, limit) == tail.bound, "invalid BFS lookup");
            if (method == "wdm") check(g.cuts - g.c == tail.bound, "invalid WDM upper bound");
            if (method == "diameter") check(diameter_upper[small] == tail.bound, "invalid diameter lookup");
            if (method == "catalog10") {
                int ignored = 0;
                const auto s = reduced_word(order, g.breakpoint_mask, ignored);
                check(small == 10 && tail.bound == 7 && !diametral10.contains(state_key(Order(s.data(), 10))),
                      "invalid size-ten catalog lookup");
            }
        }
        return result;
    }
};

void campaign(const std::vector<Instance>& entries, const Projections& tables, const Diametral& d10,
              int n, int limit, int steps, uint64_t budget, int shard, int shards, bool positive) {
    Decisions decisions(tables, d10, n, positive, budget);
    std::cout << "id,limit,status,transitions,method,bound,prefix\n";
    for (size_t i = shard; i < entries.size(); i += shards) {
        const auto& row = entries[i];
        check(int(row.p.size()) == n, "invalid size in the input");
        const auto result = decisions.run(to_word(row.p), limit, steps);
        const auto status = positive && result != Result::found ? "deferred" : status_name(result);
        std::cout << row.id << ',' << limit << ',' << status << ',' << decisions.transitions
                  << ',' << decisions.tail.method << ',' << decisions.tail.bound << ',';
        write_witness(std::cout, decisions.prefix);
        std::cout << std::endl;
    }
}

}  // namespace

int main(int argc, char** argv) {
    try {
        check(argc == 11, "usage: decisions TABLES D10 INPUT N LIMIT MAX_PREFIX CAP SHARD SHARDS positive|exact");
        const auto n = std::stoi(argv[4]), limit = std::stoi(argv[5]), steps = std::stoi(argv[6]);
        const auto shard = std::stoi(argv[8]), shards = std::stoi(argv[9]);
        const std::string_view mode(argv[10]);
        check(10 <= n && n <= 15 && limit > 0 && 0 < steps && steps <= limit, "invalid search size or horizon");
        check(0 <= shard && shard < shards && (mode == "exact" || mode == "positive"), "invalid shard or mode");
        check(mode != "exact" || limit == steps, "exhaustive search requires the full horizon");
        const Projections tables(argv[1]);
        const auto d10 = load_diametral(argv[2]);
        campaign(load(argv[3]), tables, d10, n, limit, steps, std::stoull(argv[7]),
                 shard, shards, mode == "positive");
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
