#include "breakpoint.hpp"
#include "vendor/heuristicas_v12.hpp"

#include <fstream>
#include <iomanip>
#include <sstream>
#include <unordered_map>
#include <unordered_set>

namespace {
using rt::Graph;
using rt::Order;
using Word = std::array<int8_t, rt::max_n>;
using Cuts = std::array<uint8_t, 3>;
using Clock = std::chrono::steady_clock;

void check(bool success, const char* message) {
    if (!success) throw std::runtime_error(message);
}

Word to_word(const vector<int>& input) {
    check(input.size() <= rt::max_n, "more than 30 markers");
    Word result{};
    uint32_t seen = 0;
    for (std::size_t j = 0; j < input.size(); ++j) {
        const int value = std::abs(input[j]);
        check(1 <= value && value <= static_cast<int>(input.size()), "invalid value");
        check((seen & (1u << value)) == 0, "duplicate value");
        seen |= 1u << value;
        result[j] = input[j];
    }
    return result;
}

uint32_t exact_key(Order p, uint32_t values) {
    uint32_t available = values, rank = 0, sign = 0;
    int remain = p.size();
    for (int a : p) {
        const unsigned x = 1u << (std::abs(a) - 1);
        rank = rank * remain + std::popcount(available & (x - 1));
        available &= ~x;
        sign = (sign >> 1) | (uint32_t(a < 0) << (p.size() - 1));
        --remain;
    }
    return (rank << p.size()) | sign;
}

class Projections {
    std::array<std::vector<uint8_t>, 10> table;

    int lookup(Order p, uint32_t values) const {
        const auto rank = exact_key(p, values);
        return table[p.size()][rank];
    }

public:
    explicit Projections(const std::string& folder) {
        std::size_t count = 1;
        for (int n = 1; n <= 9; ++n) {
            count *= 2 * n;
            std::ifstream file(folder + "/dist_" + std::to_string(n) + ".bin", std::ios::binary | std::ios::ate);
            check(file.good() && file.tellg() == static_cast<std::streamoff>(count), "missing or invalid BFS table");
            file.seekg(0);
            table[n].resize(count);
            file.read(reinterpret_cast<char*>(table[n].data()), count);
            check(file.good(), "cannot read BFS table");
        }
    }

    int bound(Order p, uint32_t cuts, int limit) const {
        if (cuts == 0) return 0;
        Word strip;
        int size = 0;
        uint32_t values = 0;
        for (; (cuts & (cuts - 1)) != 0; cuts &= cuts - 1) {
            int x = p[std::countr_zero(cuts)];
            strip[size++] = x;
            values |= 1u << (std::abs(x) - 1);
        }

        if (size <= 9) return lookup(Order(strip.data(), size), values);
        int best = 0;
        uint32_t here = 0;
        for (int j = 0; j < 8; ++j) here |= 1u << (std::abs(strip[j]) - 1);
        for (int j = 0; j + 9 <= size; ++j) {
            here |= 1u << (std::abs(strip[j + 8]) - 1);
            best = std::max(best, lookup(Order(strip.data() + j, 9), here));
            if (best > limit) return best;
            here ^= 1u << (std::abs(strip[j]) - 1);
        }

        std::array<uint32_t, rt::max_n> ranks;
        uint32_t remaining = values;
        for (int j = 0; j < size; ++j) {
            ranks[j] = remaining & -remaining;
            remaining -= ranks[j];
        }
        here = 0;
        for (int j = 0; j < 8; ++j) here |= ranks[j];
        Word window;
        for (int start = 0; start + 9 <= size; ++start) {
            here |= ranks[start + 8];
            int count = 0;
            for (int j = 0; j < size; ++j) {
                const int x = strip[j];
                if (here & (1u << (std::abs(x) - 1))) window[count++] = x;
            }
            best = std::max(best, lookup(Order(window.data(), count), here));
            if (best > limit) return best;
            here ^= ranks[start];
        }
        return best;
    }
};

std::vector<Cuts> generators(uint32_t b) {
    std::array<uint8_t, rt::max_cuts> cuts;
    int size = 0;
    while (b) {
        cuts[size++] = std::countr_zero(b);
        b &= b - 1;
    }
    std::vector<Cuts> result;
    result.reserve(size * (size - 1) * (size + 1) / 6);
    // Lexicographic order within each operation type.
    for (int i = 0; i < size; ++i)
        for (int j = i + 1; j < size; ++j)
            result.push_back({cuts[i], cuts[j], 0});
    for (int i = 0; i < size; ++i)
        for (int j = i + 1; j < size; ++j)
            for (int k = j + 1; k < size; ++k)
                result.push_back({cuts[i], cuts[j], cuts[k]});
    return result;
}

void apply(Word& p, const Cuts& m) {
    if (m[2]) {
        std::rotate(p.begin() + m[0], p.begin() + m[1], p.begin() + m[2]);
    } else {
        std::reverse(p.begin() + m[0], p.begin() + m[1]);
        for (auto at = m[0]; at < m[1]; ++at) p[at] = -p[at];
    }
}

Move for_replay(const Cuts& m) {
    return m[2] ? Move{1, m[0], m[1], m[2]} : Move{0, m[0], m[1] - 1, 0};
}

using Key = std::array<uint64_t, 3>;
struct KeyHash {
    size_t operator()(const Key& x) const {
        return (x[0] * 0x9e3779b97f4a7c15ULL) ^
               (x[1] * 0xbf58476d1ce4e5b9ULL) ^ (x[2] * 0x94d049bb133111ebULL);
    }
};

Key state_key(Order p) {
    Key words{};
    for (std::size_t j = 0; j < p.size(); ++j)
        words[j / 10] |= static_cast<uint64_t>(p[j] + 30) << ((j % 10) * 6);
    return words;
}

int base_bound(Order p, const Graph& g) {
    return std::max({g.odd_bound(), g.breakpoint_bound(), rt::negative_runs(p)});
}

enum class Rule { basic, cover, ahead };
const std::array<const char*, 3> names{"base", "cover", "ahead"};
enum class Result { excluded, found, budget };

struct Stats {
    uint64_t expanded = 0, transitions = 0, cover_calls = 0, cover_prunes = 0;
    uint64_t inspections = 0, ahead_prunes = 0, cache_prunes = 0;
};

struct Outcome {
    int lower = 0, upper = 0;
    Stats stats;
    std::vector<Move> witness;
};

class Search {
    const Projections& database;
    int n;
    Rule rule;
    uint64_t budget;
    std::unordered_map<Key, int, KeyHash> failed;
    std::vector<Move> path;
    Stats stats;

    bool charge() {
        if (stats.transitions >= budget) return false;
        ++stats.transitions;
        return true;
    }

    int bound_cover(const Graph& g) {
        ++stats.cover_calls;
        return rt::residual_prime(g);
    }

    Result visit(const Word& p, int depth, int seen_cover = -1) {
        const Order order(p.data(), n);
        const Graph g(order);
        if (g.breakpoint_mask == 0) return Result::found;
        if (base_bound(order, g) > depth) return Result::excluded;
        const auto key = state_key(order);
        if (const auto it = failed.find(key); it != failed.end() && it->second >= depth) {
            ++stats.cache_prunes;
            return Result::excluded;
        }
        if (database.bound(order, g.breakpoint_mask, depth) > depth) return Result::excluded;

        int cover = 0;
        if (rule != Rule::basic) {
            cover = seen_cover >= 0 ? seen_cover : bound_cover(g);
            if (cover > depth) {
                ++stats.cover_prunes;
                return Result::excluded;
            }
        }
        const auto moves = generators(g.breakpoint_mask);
        std::vector<int> inspected;
        if (rule == Rule::ahead && cover >= depth - 1) {
            for (const auto& m : moves) {
                if (!charge()) return Result::budget;
                Word q = p;
                apply(q, m);
                ++stats.inspections;
                inspected.push_back(bound_cover(Graph(Order(q.data(), n))));
                if (inspected.back() <= depth - 1) break;
            }
            if (!inspected.empty() && inspected.size() == moves.size() && inspected.back() >= depth) {
                ++stats.ahead_prunes;
                if (failed.size() < 1'000'000) failed[key] = depth;
                return Result::excluded;
            }
        }

        ++stats.expanded;
        for (std::size_t j = 0; j < moves.size(); ++j) {
            int next_cover = -1;
            if (j < inspected.size()) {
                next_cover = inspected[j];
                if (next_cover >= depth) continue;
            } else if (!charge()) {
                return Result::budget;
            }
            Word q = p;
            apply(q, moves[j]);
            path.push_back(for_replay(moves[j]));
            const auto status = visit(q, depth - 1, next_cover);
            if (status == Result::found) return status;
            path.pop_back();
            if (status == Result::budget) return status;
        }
        if (failed.size() < 1'000'000) failed[key] = depth;
        return Result::excluded;
    }

public:
    Search(const Projections& pdb, int size, Rule setting, uint64_t cap)
        : database(pdb), n(size), rule(setting), budget(cap) {}

    Outcome run(const Word& p, const std::vector<Move>& candidate) {
        const Order order(p.data(), n);
        const Graph g(order);
        const int upper = candidate.size();
        int depth = std::max(base_bound(order, g), database.bound(order, g.breakpoint_mask, upper));
        if (rule != Rule::basic) depth = std::max(depth, bound_cover(g));
        check(depth <= upper, "the root bound exceeds the replayed scenario");
        for (; depth < upper; ++depth) {
            const auto status = visit(p, depth);
            if (status == Result::budget) return {depth, upper, stats, candidate};
            if (status == Result::found) {
                check(static_cast<int>(path.size()) == depth, "found scenario shorter than the current lower bound");
                return {depth, depth, stats, path};
            }
            check(path.empty(), "nonempty path on failure");
        }
        return {upper, upper, stats, candidate};
    }
};

std::vector<Move> candidate(const vector<int>& p) {
    auto result = solve_WDM(p);
    for (const auto& attempt : {solve_BRP(p, true), solve_BRP(p, false), solve_A_plus(p)}) {
        if (attempt.size() < result.size() && verify_sorted(p, attempt)) result = attempt;
    }
    check(verify_sorted(p, result), "invalid upper-bound scenario");
    return result;
}

struct Instance {
    std::string id, panel;
    std::vector<int> p;
};

std::vector<Instance> load(const std::string& file) {
    std::ifstream in(file);
    check(in.good(), "cannot open instances");
    std::vector<Instance> cases;
    for (std::string line; std::getline(in, line);) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream record(line);
        Instance sample;
        record >> sample.id >> sample.panel;
        for (int x; record >> x;) sample.p.push_back(x);
        check(!sample.p.empty(), "missing permutation");
        cases.push_back(std::move(sample));
    }
    return cases;
}

void generate(const std::string& output, int per_cell, uint64_t seed) {
    std::ofstream out(output);
    check(out.good(), "cannot write sample");
    out << "# uniform signed candidates, first unique draws in each stratum, seed " << seed << '\n';
    std::mt19937_64 rng(seed);
    for (int n : {11, 12, 14, 16}) {
        const std::array<int, 4> target_count{per_cell, per_cell, per_cell, per_cell};
        std::array<int, 4> count{}, potential{};
        std::unordered_set<Key, KeyHash> selected;
        vector<int> raw(n);
        for (int i = 0; count != target_count; ++i) {
            check(i < 2'000'000, "stratification has not filled");
            std::iota(raw.begin(), raw.end(), 1);
            std::shuffle(raw.begin(), raw.end(), rng);
            for (int& x : raw) if (rng() & 1) x = -x;
            const auto p = to_word(raw);
            const Order order(p.data(), n);
            const Graph graph(order);
            if (graph.breakpoint_mask == 0) continue;
            const rt::Components components(graph);
            const int coverage = components.coverage(false);
            const bool high = (coverage >= 2 && 4 * coverage >= graph.odd_bound());
            const int cell = 2 * int(graph.even_oriented()) + int(high);
            ++potential[cell];
            if (count[cell] >= per_cell || !selected.insert(state_key(order)).second) continue;
            ++count[cell];
            out << "S" << n << '_' << cell << '_' << count[cell] << " stratified";
            for (int x : raw) out << ' ' << x;
            out << '\n';
        }
        std::cerr << n << " candidates " << std::accumulate(potential.begin(), potential.end(), 0) << '\n';
    }
}

void write_witness(std::ostream& out, const std::vector<Move>& scenario) {
    for (std::size_t j = 0; j < scenario.size(); ++j) {
        if (j) out << ';';
        const auto m = scenario[j];
        if (m.type) out << 'T' << m.i << ':' << m.j << ':' << m.k;
        else out << 'R' << m.i << ':' << m.j + 1;
    }
}

void run(const Projections& database, const std::vector<Instance>& cases,
         uint64_t cap, int repeats, int shard, int shards) {
    std::cout << "id,panel,n,e,even_oriented,q,qprime,lodd,root_base,root_cover,upper0,"
        "mode,rep,depth_lo,depth_hi,expanded,transitions,cover_calls,cover_prunes,"
        "inspections,ahead_prunes,cache_prunes,time_ms,scenario\n";
    for (std::size_t i = shard; i < cases.size(); i += shards) {
        const auto& sample = cases[i];
        const auto p = to_word(sample.p);
        const int n = sample.p.size();
        const Order order(p.data(), n);
        const Graph g(order);
        const rt::Components components(g);
        const int q = components.coverage(true), qp = components.coverage(false);
        const auto upper = candidate(sample.p);
        const int h = std::max(base_bound(order, g), database.bound(order, g.breakpoint_mask, upper.size()));
        const int bc = rt::residual_prime(g);
        int best_lower = h, best_upper = upper.size();
        for (int r = 0; r < repeats; ++r) {
            for (int j = 0; j < 3; ++j) {
                const int method = (i + r + j) % 3;
                const auto start = Clock::now();
                const auto result = Search(database, n, static_cast<Rule>(method), cap).run(p, upper);
                const auto ms = std::chrono::duration<double, std::milli>(Clock::now() - start).count();
                const auto& t = result.stats;
                check(result.upper == int(result.witness.size()) &&
                      verify_sorted(sample.p, result.witness), "invalid output scenario");
                best_lower = std::max(best_lower, result.lower);
                best_upper = std::min(best_upper, result.upper);
                check(best_lower <= best_upper, "conflicting distance intervals");
                std::cout << sample.id << ',' << sample.panel << ',' << n << ',' << g.even << ','
                          << g.even_oriented() << ',' << q << ',' << qp << ',' << g.odd_bound() << ','
                          << h << ',' << bc << ',' << upper.size() << ',' << names[method] << ',' << r + 1
                          << ',' << result.lower << ',' << result.upper << ',' << t.expanded
                          << ',' << t.transitions << ',' << t.cover_calls << ',' << t.cover_prunes
                          << ',' << t.inspections << ',' << t.ahead_prunes << ',' << t.cache_prunes
                          << ',' << std::fixed << std::setprecision(6) << ms << ',';
                write_witness(std::cout, result.witness);
                std::cout << std::endl;
            }
        }
    }
}
}  // namespace

int main(int argc, char** argv) {
    try {
        if (argc == 5 && std::string(argv[1]) == "generate") {
            generate(argv[2], std::stoi(argv[3]), std::stoull(argv[4]));
        } else if (argc == 8 && std::string(argv[1]) == "run") {
            const int shard = std::stoi(argv[6]), shards = std::stoi(argv[7]);
            check(std::stoull(argv[4]) > 0 && std::stoi(argv[5]) > 0, "nonpositive cap or repeat count");
            check(shard >= 0 && shard < shards, "invalid shard");
            run(Projections(argv[2]), load(argv[3]), std::stoull(argv[4]), std::stoi(argv[5]), shard, shards);
        } else {
            std::cerr << "Usage: ida_ablation generate OUTPUT PER_CELL SEED\n"
                      << "       ida_ablation run PDB_DIR INSTANCES CAP REPEATS SHARD SHARDS\n";
            return 2;
        }
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
