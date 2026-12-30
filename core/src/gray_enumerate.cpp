// Exact branch-and-bound over gray matchings of a signed linear permutation.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <functional>
#include <iostream>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace gray {
constexpr int cuts = 14;
constexpr int ends = 2 * cuts;
constexpr int edges = ends * (ends - 1) / 2;
constexpr uint32_t all_ends = (1u << ends) - 1;

using Edge = std::array<int, 2>;
using Clause = std::vector<int>;
int edge(int a, int b) {
    if (a > b) std::swap(a, b);
    return a * (2 * ends - a - 1) / 2 + b - a - 1;
}
int marker(int v) { return (v & 1) ? (v + 1) % ends : (v + ends - 1) % ends; }

int orbit_edge_score(int a, int b) {
    const int forward = (ends + b - a) % ends;
    const int backward = ends - forward;
    return std::min(a % 2 ? backward : forward, b % 2 ? forward : backward);
}

struct Chains {
    std::array<uint8_t, ends> other{}, size{};
    explicit Chains(bool in_marker_order) {
        for (int v = 0; v < ends; ++v) other[v] = in_marker_order ? marker(v) : v ^ 1;
        size.fill(1);
    }
    int cycle_size(int a, int b) const { return other[a] == b ? size[a] : 0; }
    int joined_size(int a, int b) const { return size[a] + size[b]; }
    void join(int a, int b) {
        const int c = other[a], d = other[b];
        if (c == b) return;
        other[c] = d;
        other[d] = c;
        size[c] = size[d] = size[a] + size[b];
    }
};

struct State {
    uint32_t free = all_ends;
    std::array<uint32_t, ends> domain{};
    std::array<int8_t, ends> mate{};
    std::array<int, cuts> assigned{};
    std::array<int, cuts + 1> remaining{};
    int depth = 0, max_cycle = 0;
    const bool use_signature;
    Chains black{false}, linear{true};

    State(const std::vector<int>& signature, int anchor_minimum) : use_signature(!signature.empty()) {
        mate.fill(-1);
        for (int v = 0; v < ends; ++v)
            domain[v] = all_ends & ~(1u << v | 1u << (v ^ 1) | 1u << marker(v));
        for (int v = 0; v < ends; ++v)
            for (int w = 0; w < ends; ++w)
                if (v != w && orbit_edge_score(v, w) < anchor_minimum) domain[v] &= ~(1u << w);
        for (int c : signature) ++remaining[c];
        if (use_signature) max_cycle = signature.back();
    }

    bool can_insert(int a, int b) const {
        const int circle = linear.cycle_size(a, b);
        if (circle && circle != cuts) return false;
        if (!use_signature) return true;
        const int cycle = black.cycle_size(a, b);
        return cycle ? remaining[cycle] > 0 : black.joined_size(a, b) <= max_cycle;
    }

    void insert(int a, int b) {
        if (const int cycle = use_signature ? black.cycle_size(a, b) : 0) {
            --remaining[cycle];
            while (max_cycle && !remaining[max_cycle]) --max_cycle;
        }
        black.join(a, b);
        linear.join(a, b);
        mate[a] = b;
        mate[b] = a;
        free &= ~(1u << a | 1u << b);
        assigned[depth++] = edge(a, b);
    }
};

class Filter {
    std::array<Edge, edges> ends_of{};
    std::array<std::array<uint32_t, ends>, edges> pairs{};
    std::vector<std::vector<int>> triples = std::vector<std::vector<int>>(edges * edges);
    std::array<std::vector<int>, edges> long_indices;
    std::vector<Clause> long_clauses;

    static void clear_edge(State& s, int a, int b) {
        s.domain[a] &= ~(1u << b);
        s.domain[b] &= ~(1u << a);
    }

public:
    Filter() {
        for (int a = 0; a < ends; ++a)
            for (int b = a + 1; b < ends; ++b) ends_of[edge(a, b)] = {a, b};
    }

    void add(Clause clause) {
        for (int e : clause)
            if (e < 0 || e >= edges) throw std::runtime_error("invalid clause edge");
        if (clause.size() == 2) {
            for (int i = 0; i < 2; ++i) {
                const auto [a, b] = ends_of[clause[1 - i]];
                pairs[clause[i]][a] |= 1u << b;
                pairs[clause[i]][b] |= 1u << a;
            }
        } else if (clause.size() == 3) {
            for (int i = 0; i < 3; ++i) {
                const int a = clause[(i + 1) % 3], b = clause[(i + 2) % 3];
                triples[std::min(a,b) * edges + std::max(a,b)].push_back(clause[i]);
            }
        } else {
            for (int e : clause) long_indices[e].push_back(long_clauses.size());
            long_clauses.push_back(std::move(clause));
        }
    }

    void load(const std::string& path) {
        std::ifstream input(path);
        if (!input) throw std::runtime_error("missing clause file");
        for (std::string line; std::getline(input, line);) {
            std::istringstream row(line);
            Clause clause;
            for (int e; row >> e;) clause.push_back(e);
            if (clause.size() < 2) throw std::runtime_error("invalid clause length");
            add(std::move(clause));
        }
    }

    bool assign(State& s, int a, int b) const {
        if (!(s.free & (1u << a)) || !(s.free & (1u << b)) ||
            !(s.domain[a] & (1u << b)) || !s.can_insert(a, b)) return false;
        const int e = edge(a, b);
        s.insert(a, b);
        for (int v = 0; v < ends; ++v) s.domain[v] &= ~pairs[e][v];
        for (int at = 0; at + 1 < s.depth; ++at) {
            const int f = s.assigned[at];
            for (int g : triples[std::min(e,f) * edges + std::max(e,f)]) {
                const auto [u, v] = ends_of[g];
                if (s.mate[u] == v) return false;
                clear_edge(s, u, v);
            }
        }
        for (int i : long_indices[e]) {
            int last = -1, misses = 0;
            for (int f : long_clauses[i]) {
                const auto [u, v] = ends_of[f];
                if (s.mate[u] == v) continue;
                if (s.mate[u] >= 0 || s.mate[v] >= 0 || !(s.domain[u] & (1u << v))) {
                    misses = 2;
                    break;
                }
                last = f;
                if (++misses == 2) break;
            }
            if (!misses) return false;
            if (misses == 1) clear_edge(s, ends_of[last][0], ends_of[last][1]);
        }
        return true;
    }
};

class Search {
    const Filter& filter;
    const uint64_t budget;
    const uint64_t models_budget;
    const bool output;
    const std::function<bool(const std::array<int, cuts - 1>&)> process;
    bool visit(const State& state) {
        if (nodes == budget || models == models_budget) return false;
        ++nodes;
        if (!state.free) {
            ++models;
            if (output || process) {
                int v = 0;
                for (int label = 1; label < ends; label += 2) {
                    const int u = state.mate[v];
                    if (label == ends - 1) {
                        if (u != ends - 1) throw std::runtime_error("invalid sentinel traversal");
                        break;
                    }
                    v = marker(u);
                    const int value = (label + 1) / 2;
                    position[std::min(u,v) / 2] = v > u ? value : -value;
                }
                if (output) {
                    for (int i = 0; i < cuts - 1; ++i) std::cout << (i ? " " : "") << position[i];
                    std::cout << '\n';
                }
                if (process && !process(position)) return false;
            }
            return true;
        }
        int a = -1, best = ends;
        uint32_t options = 0;
        for (auto free = state.free; free; free &= free - 1) {
            const int v = std::countr_zero(free);
            uint32_t domain = state.domain[v] & state.free;
            for (auto left = domain; left; left &= left - 1) {
                const int w = std::countr_zero(left);
                if (!state.can_insert(v, w)) domain ^= 1u << w;
            }
            const int count = std::popcount(domain);
            if (!count) return true;
            if (count < best) {
                a = v;
                best = count;
                options = domain;
                if (best == 1) break;
            }
        }
        for (; options; options &= options - 1) {
            const int b = std::countr_zero(options);
            State child = state;
            if (filter.assign(child, a, b) && !visit(child)) return false;
        }
        return true;
    }

    std::array<int, cuts - 1> position{};
public:
    uint64_t nodes = 0, models = 0;
    Search(const Filter& scope, uint64_t cap, uint64_t limit, bool print,
           std::function<bool(const std::array<int, cuts - 1>&)> visit_word = {})
        : filter(scope), budget(cap), models_budget(limit), output(print), process(std::move(visit_word)) {}
    bool run(const std::vector<int>& signature, std::vector<int> fixed, int anchor_minimum = 0) {
        State start(signature, anchor_minimum);
        for (std::size_t i = 0; i < fixed.size(); i += 2)
            if (!filter.assign(start, fixed[i], fixed[i+1])) return true;
        return visit(start);
    }
};

std::vector<int> parse_signature(std::string sig) {
    if (sig == "any") return {};
    std::replace(sig.begin(), sig.end(), '-', ' ');
    std::vector<int> signature;
    std::istringstream input(sig);
    for (int x; input >> x;) {
        if (x < 2 || x > cuts) throw std::runtime_error("invalid cycle size");
        signature.push_back(x);
    }
    if (std::accumulate(signature.begin(), signature.end(), 0) != cuts ||
        !std::is_sorted(signature.begin(), signature.end())) throw std::runtime_error("invalid signature");
    return signature;
}
}

#ifndef GRAY_EMBEDDED
int main(int argc, char** argv) {
    using namespace gray;
    try {
        if (argc < 6 || argc % 2 != 0) throw std::runtime_error(
            "usage: gray_enumerate CLAUSES SIGNATURE NODE_CAP MODEL_CAP PRINT [A B ...]");
        Filter filter;
        filter.load(argv[1]);
        const auto signature = parse_signature(argv[2]);
        std::vector<int> fixed;
        for (int i = 6; i < argc; ++i) {
            const int v = std::stoi(argv[i]);
            if (v < 0 || v >= ends) throw std::runtime_error("invalid endpoint");
            fixed.push_back(v);
        }
        Search search(filter, std::stoull(argv[3]), std::stoull(argv[4]), std::stoi(argv[5]) == 1);
        const bool complete = search.run(signature, fixed);
        std::cerr << (complete ? "complete" : "budget") << ',' << search.nodes << ',' << search.models << '\n';
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 2;
    }
}
#endif
