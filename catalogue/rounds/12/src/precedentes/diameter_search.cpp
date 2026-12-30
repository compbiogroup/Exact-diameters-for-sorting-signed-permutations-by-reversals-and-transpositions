// Reuse the graph, projection tables, and move conventions of the DAM artifact.
#define main dam_ablation_main
#include "ida_ablation.cpp"
#undef main

#include <map>
#include <set>
#include <bitset>
#include <string_view>

namespace {

Word reduced_word(Order p, uint32_t breakpoints, int& size) {
    Word result{};
    uint32_t values = 0;
    size = 0;
    while (breakpoints & (breakpoints - 1)) {
        const int x = p[std::countr_zero(breakpoints)];
        result[size++] = x;
        values |= 1u << (std::abs(x) - 1);
        breakpoints &= breakpoints - 1;
    }
    for (int i = 0; i < size; ++i) {
        const int x = result[i];
        const uint32_t below = (1u << (std::abs(x) - 1)) - 1;
        const int rank = 1 + std::popcount(values & below);
        result[i] = x < 0 ? -rank : rank;
    }
    return result;
}

Key canonical_key(Order p) {
    // The caller limits n to 20, so signed entries in state_key are nonzero.
    // Padding therefore distinguishes different lengths after contraction.
    const int size = p.size();
    Word inverse{}, mirror{}, mirror_inverse{};
    for (int i = 0; i < size; ++i) {
        const int x = p[i];
        const int sign = x < 0 ? -1 : 1;
        inverse[std::abs(x) - 1] = sign * (i + 1);
        mirror[size - i - 1] = sign * (size + 1 - std::abs(x));
        mirror_inverse[size - std::abs(x)] = sign * (size - i);
    }
    return std::min({state_key(p), state_key(Order(inverse.data(), size)),
                     state_key(Order(mirror.data(), size)),
                     state_key(Order(mirror_inverse.data(), size))});
}

Key reduced_key(Order p, uint32_t breakpoints) {
    int size = 0;
    const Word word = reduced_word(p, breakpoints, size);
    return canonical_key(Order(word.data(), size));
}

class Failures {
    static constexpr std::size_t slots = 1u << 20;
    struct Entry {
        Key state{};
        int depth = -1;
        uint32_t generation = 0;
    };
    std::vector<Entry> table = std::vector<Entry>(slots);
    uint32_t generation = 1;

    static std::size_t index(const Key& state) {
        uint64_t h = KeyHash{}(state);
        h ^= h >> 27;
        h *= 0x94d049bb133111ebULL;
        return (h ^ (h >> 31)) & (slots - 1);
    }

public:
    bool excludes(const Key& state, int depth) const {
        const auto& entry = table[index(state)];
        return entry.generation == generation && entry.depth >= depth && entry.state == state;
    }

    void remember(const Key& state, int depth) {
        auto& entry = table[index(state)];
        if (entry.generation != generation || entry.state != state || entry.depth < depth)
            entry = {state, depth, generation};
    }

    void clear() {
        if (++generation) return;
        std::fill(table.begin(),table.end(),Entry{});
        generation = 1;
    }
};

bool could_pass_odd_bound(const Graph& g, const Cuts& m, int depth) {
    const int slack = depth - g.odd_bound();
    if (slack >= 2) return true;
    const int a = g.cycle[m[0]], b = g.cycle[m[1]];
    if (!m[2]) return slack > 0 || a == b;
    const int c = g.cycle[m[2]];
    if (a == b && b == c) return true;
    if (a != b && a != c && b != c) {
        const int even = (g.length[a] % 2 == 0) + (g.length[b] % 2 == 0)
                       + (g.length[c] % 2 == 0);
        return slack > 0 && even >= 2;
    }
    if (slack > 0) return true;
    // A recombination of two cycles can add two odd cycles only if both
    // cut cycles are even. A merger of two cycles adds no odd cycles.
    const int other = a == b ? c : b;
    return g.length[a] % 2 == 0 && g.length[other] % 2 == 0;
}

bool contains_negative_pattern(Order p, int length, uint32_t negative) {
    int nneg = 0;
    for (int x : p) nneg += x < 0;
    const int want_neg = std::popcount(negative);
    const int size = p.size();
    if (nneg < want_neg || size - nneg < length - want_neg) return false;
    std::array<uint32_t, rt::max_n> prefixes{};
    for (int i = 0; i < size; ++i) {
        uint32_t reach = 0;
        for (int j = 0; j < i; ++j) {
            if (std::abs(p[j]) < std::abs(p[i])) reach |= prefixes[j];
        }
        prefixes[i] = (1u | (reach << 1)) & (p[i] < 0 ? negative : ~negative);
        if (prefixes[i] & (1u << (length - 1))) return true;
    }
    return false;
}

constexpr uint32_t beta_negative(int size) {
    uint32_t mask = 0;
    for (int i = 0; i < size; ++i) if (i % 3 != 2) mask |= 1u << i;
    return mask;
}

bool excluded_by_family_projection(Order p, int depth) {
    // Exact distances already independently certified in v16. A monotone
    // subsequence with the specified signs projects to this signed pattern.
    if (depth < 8 && contains_negative_pattern(p, 11, beta_negative(11))) return true;
    if (depth < 9 && contains_negative_pattern(p, 12, beta_negative(11) | (1u << 11))) return true;
    return depth < 10 && contains_negative_pattern(p, 14, beta_negative(14));
}

struct SearchCounts {
    uint64_t transitions = 0;
    uint64_t expanded = 0;
    uint64_t cached = 0;
    uint64_t rejected_by_family = 0;
};

using DistanceCatalog = std::unordered_map<Key, int, KeyHash>;

Word delete_values(Order p, uint32_t erased, int& retained) {
    Word q{};
    retained = 0;
    for (int x : p) {
        const uint32_t bit = 1u << (std::abs(x) - 1);
        if (erased & bit) continue;
        const int rank = std::abs(x) - std::popcount(erased & (bit - 1));
        q[retained++] = x < 0 ? -rank : rank;
    }
    return q;
}

class BoundedSearch {
public:
    static constexpr int max_projection_groups = 256;
    using LossMask = std::bitset<max_projection_groups>;
private:
    const Projections& database;
    const int n;
    const bool use_family_projections;
    Failures failures;
    uint64_t budget = 0;
    std::clock_t cpu_deadline = 0;
    const std::vector<uint32_t>* projection_groups;
    const DistanceCatalog* catalog;
    const std::array<int,12>* adjacency_ceiling;
    bool circular_removal = false;

    LossMask lost_projections(const Word& p, Cuts m) const {
        const auto block = [&](int a, int b) {
            if (b - a > 3) return LossMask{};
            uint32_t members = 0;
            for (int i = a; i < b; ++i) members |= 1u << (std::abs(p[i]) - 1);
            return subset_masks[members];
        };
        if (!projection_groups) return {};
        LossMask lost = block(m[0], m[1]);
        if (m[2]) lost |= block(m[1], m[2]);
        const int last = m[2] ? m[2] : m[1];
        if (circular_removal && m[0] + n - last + 1 <= 3) {
            uint32_t members = 1u << n;
            for (int i = 0; i < m[0]; ++i) members |= 1u << (std::abs(p[i])-1);
            for (int i = last; i < n; ++i) members |= 1u << (std::abs(p[i])-1);
            lost |= subset_masks[members];
        }
        return lost;
    }

    std::vector<LossMask> subset_masks;

    Result visit(const Word& p, int depth, LossMask losses) {
        const Order order(p.data(), n);
        const Graph g(order);
        if (!g.breakpoint_mask) return Result::found;
        if (adjacency_ceiling && depth >= 0 && depth < 12 && (*adjacency_ceiling)[depth] >= 0
            && g.cuts - std::popcount(g.breakpoint_mask) > (*adjacency_ceiling)[depth])
            return Result::excluded;
        if (base_bound(order, g) > depth) return Result::excluded;

        if (depth < 7 && database.bound(order, g.breakpoint_mask, depth) > depth)
            return Result::excluded;
        if (use_family_projections && depth < 10 && excluded_by_family_projection(order, depth)) {
            ++counts.rejected_by_family;
            return Result::excluded;
        }
        const Key key = reduced_key(order, g.breakpoint_mask);
        if (failures.excludes(key, depth)) {
            ++counts.cached;
            return Result::excluded;
        }
        if (catalog && depth >= 8) {
            for (std::size_t i = 0; i < projection_groups->size(); ++i) {
                int size = 0;
                const auto q = delete_values(order, (*projection_groups)[i], size);
                const Order projected(q.data(), size);
                const auto item = catalog->find(reduced_key(projected, Graph(projected).breakpoint_mask));
                if (item == catalog->end()) continue;
                if (item->second > depth) {
                    ++catalog_prunes;
                    return Result::excluded;
                }
                if (item->second == depth) losses.set(i);
            }
        }

        ++counts.expanded;
        const int need = std::popcount(g.breakpoint_mask)-3*(depth-1);
        for (const auto& m : generators(g.breakpoint_mask)) {
            if (counts.transitions == budget) return Result::budget;
            if (cpu_deadline && !(counts.transitions & 1023u) && std::clock() >= cpu_deadline)
                return Result::budget;
            ++counts.transitions;
            if (projection_groups && need > 0) {
                const int a = 2*m[0], b = 2*m[1], c = 2*m[2];
                const int made = c ? (g.gray[a] == b+1) + (g.gray[b] == c+1) + (g.gray[c] == a+1)
                                   : (g.gray[a] == b) + (g.gray[a+1] == b+1);
                if (made < need) continue;
            }
            if (!could_pass_odd_bound(g, m, depth)) continue;
            const auto lost = lost_projections(p, m);
            if ((lost & losses).any()) {
                ++loss_prunes;
                continue;
            }
            Word next = p;
            apply(next, m);
            path.push_back(for_replay(m));
            const Result result = visit(next, depth - 1, losses | lost);
            if (result == Result::found) return result;
            path.pop_back();
            if (result == Result::budget) return result;
        }
        failures.remember(key, depth);
        return Result::excluded;
    }

public:
    SearchCounts counts;
    std::vector<Move> path;
    uint64_t loss_prunes = 0;
    uint64_t catalog_prunes = 0;

    BoundedSearch(const Projections& db, int size, bool use_patterns,
                  const std::vector<uint32_t>* groups = nullptr, const DistanceCatalog* known = nullptr,
                  const std::array<int,12>* ceiling = nullptr)
        : database(db), n(size), use_family_projections(use_patterns),
          projection_groups(groups), catalog(known), adjacency_ceiling(ceiling) {
        check(!catalog || groups, "a distance catalog requires projections");
        if (!groups) return;
        check(n <= 20 && groups->size() <= max_projection_groups, "projection loss table is too large");
        for (const auto mask : *groups) circular_removal |= bool(mask & (1u << n));
        const auto mask_bits = n + int(circular_removal);
        subset_masks.resize(1u << mask_bits);
        for (std::size_t i = 0; i < groups->size(); ++i) {
            const uint32_t mask = (*groups)[i];
            check(mask && std::popcount(mask) <= 3 && mask < (1u << mask_bits), "unexpected deletion size");
            for (uint32_t sub = mask; sub; sub = (sub - 1) & mask)
                subset_masks[sub].set(i);
        }
    }

    LossMask losses_for(const Word& p, Cuts m) const { return lost_projections(p, m); }
    void reset_failures() { failures.clear(); }

    Result run(const Word& p, int depth, uint64_t cap, LossMask losses = {}, std::clock_t deadline = 0) {
        counts = {};
        loss_prunes = 0;
        catalog_prunes = 0;
        path.clear();
        budget = cap;
        cpu_deadline = deadline;
        return visit(p, depth, losses);
    }
};

const char* status_name(Result r) {
    if (r == Result::found) return "found";
    if (r == Result::excluded) return "excluded";
    return "budget";
}

struct RootMove {
    Cuts cuts;
    int members;
};

std::vector<RootMove> root_representatives(const Word& p, int n) {
    const Graph g(Order(p.data(), n));
    std::vector<RootMove> representatives;
    std::map<Key, std::size_t> groups;
    for (const Cuts& move : generators(g.breakpoint_mask)) {
        Word q = p;
        apply(q, move);
        const Order child(q.data(), n);
        const Key key = reduced_key(child, Graph(child).breakpoint_mask);
        const auto [found, fresh] = groups.emplace(key, representatives.size());
        if (fresh) representatives.push_back({move, 0});
        ++representatives[found->second].members;
    }
    return representatives;
}

void focus(const Projections& db, const std::vector<Instance>& cases, int depth,
           int shard, int shards, uint64_t cap, bool use_patterns) {
    std::cout << "id,n,depth,index,representatives,class_size,move,status,transitions,"
                 "expanded,cache_prunes,family_prunes,time_ms,scenario\n";
    for (const auto& instance : cases) {
        const int n = instance.p.size();
        check(n <= 20, "the focused search supports at most 20 markers");
        const Word p = to_word(instance.p);
        const auto first = root_representatives(p, n);
        BoundedSearch engine(db, n, use_patterns);
        for (int ix = shard; ix < static_cast<int>(first.size()); ix += shards) {
            Word q = p;
            apply(q, first[ix].cuts);
            const auto start = Clock::now();
            const auto outcome = engine.run(q, depth - 1, cap);
            const auto millis = std::chrono::duration<double, std::milli>(Clock::now() - start).count();
            const Move move = for_replay(first[ix].cuts);
            const auto& count = engine.counts;
            std::cout << instance.id << ',' << n << ',' << depth << ',' << ix << ',' << first.size()
                      << ',' << first[ix].members << ',';
            write_witness(std::cout, {move});
            std::cout << ',' << status_name(outcome) << ',' << count.transitions << ','
                      << count.expanded << ',' << count.cached << ',' << count.rejected_by_family
                      << ',' << std::fixed << std::setprecision(6) << millis << ',';
            if (outcome == Result::found) {
                engine.path.insert(engine.path.begin(), move);
                check(verify_sorted(instance.p, engine.path), "scenario from branched search fails replay");
                write_witness(std::cout, engine.path);
            }
            std::cout << std::endl;
        }
    }
}

std::string signature(const Graph& g) {
    std::vector<int> lengths(g.length.begin(), g.length.begin() + g.c);
    std::sort(lengths.begin(), lengths.end());
    std::ostringstream result;
    for (int i = 0; i < g.c; ++i) {
        if (i) result << '-';
        result << lengths[i];
    }
    return result.str();
}

void generate13(int per_group, uint64_t seed) {
    std::map<std::string, int> needs{
        {"3-3-4-4", per_group}, {"7-7", per_group}, {"14", per_group},
        {"3-3-3-5", per_group}, {"3-3-8", per_group}, {"4-10", per_group},
        {"5-9", per_group}, {"6-8", per_group}, {"3-4-7", per_group},
        {"2-3-9", per_group}, {"2-2-5-5", per_group}, {"2-2-2-8", per_group}
    };
    std::map<std::string, int> accepted;
    std::set<Key> seen;
    std::mt19937_64 random(seed);
    const std::size_t target = needs.size() * per_group;
    std::array<int8_t, 13> p;
    uint64_t draws = 0;
    while (seen.size() < target) {
        ++draws;
        check(draws <= 50'000'000, "signature quotas did not fill");
        std::iota(p.begin(), p.end(), 1);
        std::shuffle(p.begin(), p.end(), random);
        for (auto& x : p) if (random() & 1) x = -x;
        const Graph g(p);
        if (g.c > 4 || std::popcount(g.breakpoint_mask) != 14) continue;
        const std::string sig = signature(g);
        if (!needs.contains(sig) || !needs[sig] || !seen.insert(canonical_key(p)).second) continue;
        --needs[sig];
        std::cout << "n13_" << sig << '_' << ++accepted[sig] << ' ' << sig;
        for (const int x : p) std::cout << ' ' << x;
        std::cout << '\n';
    }
    std::cerr << "uniform_draws=" << draws << " accepted=" << seen.size() << '\n';
}

void generate_structured13(const std::vector<Instance>& parents) {
    std::set<Key> seen;
    std::map<std::string, int> counts;
    const auto emit = [&](std::string_view label, const Word& p) {
        const Order order(p.data(), 13);
        if (!seen.insert(canonical_key(order)).second) return;
        const std::string group(label);
        std::cout << "structured_" << group << '_' << ++counts[group] << ' ' << group;
        for (const int x : order) std::cout << ' ' << x;
        std::cout << '\n';
    };
    for (const auto& instance : parents) {
        const int n = instance.p.size();
        check(n >= 13 && n <= 17, "structured parents must have 13 to 17 markers");
        const Word p = to_word(instance.p);
        if (n == 13) {
            emit(instance.id + "_root", p);
            for (const auto& move : generators((1u << (n + 1)) - 1)) {
                Word child = p;
                apply(child, move);
                emit(instance.id + "_neighbor", child);
            }
            continue;
        }
        for (uint32_t keep = 0; keep < (1u << n); ++keep) {
            if (std::popcount(keep) != 13) continue;
            Word projection{};
            int i = 0;
            for (int x : instance.p) {
                const uint32_t bit = 1u << (std::abs(x) - 1);
                if (!(keep & bit)) continue;
                const int rank = 1 + std::popcount(keep & (bit - 1));
                projection[i++] = x < 0 ? -rank : rank;
            }
            emit(instance.id + "_projection", projection);
        }
    }
    for (const auto& [label, count] : counts) std::cerr << label << '=' << count << '\n';
}

void screen(const Projections& db, const std::vector<Instance>& cases,
            int limit, int shard, int shards, uint64_t cap) {
    std::cout << "id,signature,n,limit,status,scenario_length,transitions,expanded,time_ms,scenario\n";
    BoundedSearch engine(db, 13, true);
    for (int i = shard; i < static_cast<int>(cases.size()); i += shards) {
        const auto& instance = cases[i];
        check(instance.p.size() == 13, "candidate triage expects n=13");
        auto upper = candidate(instance.p);
        Result result = Result::found;
        const auto start = Clock::now();
        engine.counts = {};
        if (static_cast<int>(upper.size()) > limit) {
            result = engine.run(to_word(instance.p), limit, cap);
            if (result == Result::found) upper = engine.path;
        }
        check(verify_sorted(instance.p, upper), "candidate scenario fails replay");
        const auto millis = std::chrono::duration<double, std::milli>(Clock::now() - start).count();
        std::cout << instance.id << ',' << instance.panel << ",13," << limit << ',' << status_name(result)
                  << ',' << upper.size() << ',' << engine.counts.transitions << ','
                  << engine.counts.expanded << ',' << std::fixed << std::setprecision(6) << millis << ',';
        write_witness(std::cout, upper);
        std::cout << std::endl;
    }
}

void audit_odd_filter() {
    std::mt19937_64 random(2026112604);
    uint64_t comparisons = 0;
    for (int n = 2; n <= 20; ++n) {
        for (int trial = 0; trial < 150; ++trial) {
            Word p{};
            std::iota(p.begin(), p.begin() + n, 1);
            std::shuffle(p.begin(), p.begin() + n, random);
            for (int i = 0; i < n; ++i) if (random() & 1) p[i] = -p[i];
            const Graph g(Order(p.data(), n));
            for (const auto& m : generators(g.breakpoint_mask)) {
                Word q = p;
                apply(q, m);
                const Graph after(Order(q.data(), n));
                for (int t = g.odd_bound(); t <= g.odd_bound() + 1; ++t) {
                    check(could_pass_odd_bound(g, m, t) || after.odd_bound() >= t,
                          "pruning rule rejected an eligible odd-cycle bound");
                    ++comparisons;
                }
            }
        }
    }
    std::cout << "odd-bound filter comparisons=" << comparisons << '\n';
}

} // namespace

#ifndef RT_DIAMETER_EMBEDDED
int main(int argc, char** argv) {
    try {
        if (argc == 2 && std::string_view(argv[1]) == "audit") {
            audit_odd_filter();
        } else if (argc == 3 && std::string_view(argv[1]) == "structured13") {
            generate_structured13(load(argv[2]));
        } else if (argc == 4 && std::string_view(argv[1]) == "generate13") {
            const int count = std::stoi(argv[2]);
            check(count > 0, "the signature quota must be positive");
            generate13(count, std::stoull(argv[3]));
        } else {
            check(argc == 8 || argc == 9,
                  "usage: diameter_search focus|screen TABLES INPUT DEPTH SHARD SHARDS CAP [no-patterns]");
            const std::string_view mode = argv[1];
            const Projections db(argv[2]);
            const auto cases = load(argv[3]);
            const int depth = std::stoi(argv[4]), shard = std::stoi(argv[5]), shards = std::stoi(argv[6]);
            const uint64_t cap = std::stoull(argv[7]);
            check(depth >= 1 && shard >= 0 && shard < shards && cap > 0, "invalid search arguments");
            check(argc == 8 || std::string_view(argv[8]) == "no-patterns", "unknown optional argument");
            if (mode == "focus") focus(db, cases, depth, shard, shards, cap, argc == 8);
            else if (mode == "screen") screen(db, cases, depth, shard, shards, cap);
            else check(false, "unknown experiment");
        }
    } catch (const std::exception& exception) {
        std::cerr << exception.what() << '\n';
        return 2;
    }
}
#endif
