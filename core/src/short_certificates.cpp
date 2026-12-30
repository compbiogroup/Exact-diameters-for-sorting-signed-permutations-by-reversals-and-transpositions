#define RT_PROGRESS_EMBEDDED
#include "n13_progress.cpp"
#undef RT_PROGRESS_EMBEDDED
#include <ctime>

namespace {

using Edge = std::array<int, 2>;

std::vector<Edge> black_changes(const Word& p, int n) {
    std::array<int, 2 * rt::max_cuts> ends{};
    ends[2 * n + 1] = 2 * n + 1;
    for (int i = 0; i < n; ++i) {
        const int x = p[i], left = 2 * std::abs(x) - 1;
        ends[2 * i + 1] = left + (x < 0);
        ends[2 * i + 2] = left + (x > 0);
    }
    std::vector<Edge> changes;
    for (int i = 0; i <= n; ++i) {
        int a = ends[2 * i], b = ends[2 * i + 1];
        if (a / 2 == b / 2) continue;
        if (a > b) std::swap(a, b);
        changes.push_back({a, b});
    }
    return changes;
}

std::array<int, 6> sorted_ids(std::span<const Edge> edges, int ends,
                              std::span<const int> positions) {
    std::array<int, 6> ids{};
    check(edges.size() <= ids.size(), "maximum clause width exceeded");
    for (std::size_t i = 0; i < edges.size(); ++i) {
        const int a = 2 * positions[edges[i][0] / 2] + edges[i][0] % 2;
        const int b = 2 * positions[edges[i][1] / 2] + edges[i][1] % 2;
        ids[i] = a * (2 * ends - a - 1) / 2 + b - a - 1;
    }
    std::sort(ids.begin(), ids.begin() + edges.size());
    return ids;
}

template <class Callback>
void combinations(int n, int k, const Callback& f) {
    if (k > n) return;
    std::array<int, 14> indices{};
    std::iota(indices.begin(), indices.begin() + k, 0);
    for (;;) {
        f(std::span<const int>(indices.data(), k));
        int i = k - 1;
        while (i >= 0 && indices[i] == n - k + i) --i;
        if (i < 0) break;
        ++indices[i];
        for (int j = i + 1; j < k; ++j) indices[j] = indices[j - 1] + 1;
    }
}

uint64_t pack(std::span<const int> ids) {
    uint64_t code = 0;
    for (int i : ids) code = (code << 9) | uint64_t(i);
    return code;
}

class Clauses {
    int ends;
    std::array<std::unordered_set<uint64_t>, 7> clauses;

    void add(std::span<const Edge> edges, std::span<const int> positions) {
        const auto ids = sorted_ids(edges, ends, positions);
        const int length = edges.size();
        const auto key = pack(std::span(ids.data(), length));
        auto& collection = clauses[length];
        if (collection.contains(key)) return;
        for (int len = 2; len < length; ++len) {
            if (clauses[len].empty()) continue;
            bool redundant = false;
            combinations(length, len, [&](auto which) {
                if (redundant) return;
                uint64_t c = 0;
                for (int i : which) c = (c << 9) | uint64_t(ids[i]);
                redundant = clauses[len].contains(c);
            });
            if (redundant) return;
        }
        collection.insert(key);
    }

public:
    explicit Clauses(int n) : ends(2 * (n + 1)) {}

    void from_word(const Word& p, int size, int target, bool all_embeddings) {
        const auto edges = black_changes(p, size);
        combinations(edges.size(), target, [&](auto pick) {
            std::array<Edge, 6> pattern{};
            for (int i = 0; i < target; ++i) pattern[i] = edges[pick[i]];
            if (all_embeddings) {
                int initial_mask = 0;
                for (int i = 0; i < target; ++i)
                    for (int e : pattern[i]) initial_mask |= 1 << (e / 2);
                if (initial_mask != (1 << (size + 1)) - 1) return;
                combinations(ends / 2, size + 1, [&](auto pos) {
                    add(std::span(pattern.data(), target), pos);
                });
            } else {
                std::array<int, 14> pos{};
                std::iota(pos.begin(), pos.end(), 0);
                add(std::span(pattern.data(), target), std::span(pos.data(), size + 1));
            }
        });
    }

    void export_all() const {
        for (std::size_t k = 2; k < clauses.size(); ++k) {
            const auto& group = clauses[k];
            if (group.empty()) continue;
            std::vector<uint64_t> sorted(group.begin(), group.end());
            std::sort(sorted.begin(), sorted.end());
            for (auto key : sorted) {
                for (int shift = int(k) - 1; shift >= 0; --shift) {
                    if (shift != int(k) - 1) std::cout << ' ';
                    std::cout << ((key >> (9 * shift)) & 511);
                }
                std::cout << '\n';
            }
            std::cerr << "width=" << k << " clauses=" << group.size() << '\n';
        }
    }
};

void generate(int n, int one, int two, int three, int fixed_cuts) {
    Word identity{};
    std::iota(identity.begin(), identity.begin() + n, 1);
    const auto moves = generators((1u << (n + 1)) - 1);
    Clauses formula(n);
    for (const auto& a : moves) {
        Word q = identity;
        apply(q, a);
        formula.from_word(q, n, one, false);
    }
    for (const auto& a : moves) {
        Word q = identity;
        apply(q, a);
        for (const auto& b : moves) {
            Word r = q;
            apply(r, b);
            formula.from_word(r, n, two, false);
        }
    }
    if (fixed_cuts > 0) {
        const int size = fixed_cuts - 1;
        const auto local_moves = generators((1u << (size + 1)) - 1);
        Word start{};
        std::iota(start.begin(), start.begin() + size, 1);
        std::vector<Word> layer{start};
        std::unordered_set<Key, KeyHash> visited{state_key(Order(start.data(), size))};
        for (int depth = 1; depth <= 3; ++depth) {
            std::vector<Word> next;
            for (const auto& p : layer) for (const auto& move : local_moves) {
                Word q = p;
                apply(q, move);
                if (!visited.insert(state_key(Order(q.data(), size))).second) continue;
                next.push_back(q);
                formula.from_word(q, size, three, true);
            }
            layer = std::move(next);
        }
        std::cerr << "local_cuts=" << fixed_cuts << " local_states=" << visited.size() << '\n';
    }
    formula.export_all();
}

void evaluate(int n, const std::string& tables, uint64_t cap, bool prioritize_distance) {
    const Projections database(tables);
    BoundedSearch search(database, n, true);
    for (std::string line; std::getline(std::cin, line);) {
        std::istringstream input(line);
        std::vector<int> source;
        for (int x; input >> x;) source.push_back(x);
        check(int(source.size()) == n, "wrong input size");
        const auto p = to_word(source);
        const Order order(p.data(), n);
        const Graph g(order);
        check(adjacency_count(g) == 0, "expected reduced permutation");
        std::vector<Move> exact_path;
        Result exact_status = Result::budget;
        uint64_t exact_work = 0;
        if (prioritize_distance) {
            exact_path = candidate(source);
            if (exact_path.size() <= 9) exact_status = Result::found;
            else {
                exact_status = search.run(p, 9, cap);
                exact_work = search.counts.transitions;
                if (exact_status == Result::found) exact_path = search.path;
            }
            check(verify_sorted(source, exact_path), "invalid ordering witness");
            if (exact_status == Result::excluded) {
                std::cout << "excluded,9,0,distance_first," << exact_work << ',';
                write_witness(std::cout, exact_path);
                std::cout << std::endl;
                continue;
            }
        }
        bool covered = false;
        uint64_t progress_cost = exact_work;
        std::string progress3;
        for (int k : {3, 4}) {
            const int target = k == 3 ? n - 8 : n - 6;
            Progress probe(n);
            auto result = probe.run(p, k, target, 150'000, true);
            progress_cost += probe.transitions;
            if (result != Result::found) {
                result = probe.run(p, k, target, k == 3 ? 80'000'000 : 3'000'000, false);
                progress_cost += probe.transitions;
            }
            if (k == 3) progress3 = status_name(result);
            if (result != Result::found) continue;
            auto q = source;
            for (const auto& move : probe.path) apply_move(q, move);
            const auto end = to_word(q);
            check(adjacency_count(Graph(Order(end.data(), n))) >= target, "invalid adjacency witness");
            std::cout << "pattern," << k << ',' << target << ',' << progress3 << ',' << progress_cost << ',';
            write_witness(std::cout, probe.path);
            std::cout << std::endl;
            covered = true;
            break;
        }
        if (covered) continue;
        if (prioritize_distance) {
            std::cout << status_name(exact_status) << ",9,0," << progress3 << ',' << progress_cost << ',';
            write_witness(std::cout, exact_path);
            std::cout << std::endl;
            continue;
        }
        auto path = candidate(source);
        int limit = 9;
        auto outcome = path.size() <= 9 ? Result::found : search.run(p, limit, cap);
        auto transitions = path.size() <= 9 ? 0 : search.counts.transitions;
        if (outcome == Result::found && path.size() > 9) path = search.path;
        if (outcome == Result::excluded && path.size() > 10) {
            const auto status10 = search.run(p, 10, cap);
            transitions += search.counts.transitions;
            if (status10 == Result::found) path = search.path;
            if (status10 == Result::excluded) limit = 10;
        }
        check(verify_sorted(source, path), "invalid ordering witness");
        std::cout << status_name(outcome) << ',' << limit << ",0," << progress3 << ',' << progress_cost + transitions << ',';
        write_witness(std::cout, path);
        std::cout << std::endl;
    }
}

} // namespace

int main(int argc, char** argv) {
    try {
        if (argc == 7 && std::string_view(argv[1]) == "clauses") {
            const int n = std::stoi(argv[2]), one = std::stoi(argv[3]), two = std::stoi(argv[4]),
                three = std::stoi(argv[5]), cuts = std::stoi(argv[6]);
            check((n == 12 || n == 13) && one == 2 && (two == 3 || two == 4) &&
                  (three == 4 || three == 5) && cuts >= 0 && cuts <= 7, "invalid clause arguments");
            generate(n, one, two, three, cuts);
        } else if (argc == 5 && (std::string_view(argv[1]) == "evaluate" || std::string_view(argv[1]) == "distance-first")) {
            const int n = std::stoi(argv[2]);
            check(n == 12 || n == 13, "unsupported marker count");
            evaluate(n, argv[3], std::stoull(argv[4]), std::string_view(argv[1]) == "distance-first");
        } else {
            check(false, "usage: short_certificates clauses N ONE TWO THREE LOCAL_CUTS | evaluate N TABLES CAP");
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 2;
    }
}
