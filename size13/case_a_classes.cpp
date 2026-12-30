// Case A of the first proof that D(13) = 9: pairs of inverse moves, reduced
// results and classes of reduced results under inversion and reflection.
// This count precedes the filters of core/src/reverse13.cpp, shares no code
// with it, and is not used by the proof.
// usage: case_a_classes SIZE10_LAYER
#include <omp.h>

#include "../size15/signed_permutations.hpp"

constexpr int n = 13;

// Injective 64-bit code: the last absolute value is determined by the others.
uint64_t code(const Permutation& p) {
    uint64_t c = p.entry[n] < 0;
    for (int i = 1; i < n; ++i) c = c << 5 | uint64_t(2 * std::abs(p.entry[i]) + (p.entry[i] < 0));
    return c;
}

uint64_t class_code(const Permutation& p) {
    const Permutation q = inverse(p);
    return std::min({code(p), code(reflect(p)), code(q), code(reflect(q))});
}

void sort_unique(std::vector<uint64_t>& v) {
    std::sort(v.begin(), v.end());
    v.erase(std::unique(v.begin(), v.end()), v.end());
}

int main(int argc, char** argv) try {
    if (argc != 2) throw std::runtime_error("usage: case_a_classes SIZE10_LAYER");
    std::vector<Permutation> seeds;
    std::ifstream input(argv[1]);
    for (std::string line; std::getline(input, line);) {
        std::istringstream fields(line);
        std::string name, tag;
        if (!(fields >> name >> tag)) continue;
        Permutation p;
        for (int x; fields >> x;) p.entry[++p.size] = x;
        if (p.size != 10) throw std::runtime_error("a seed does not have size ten");
        seeds.push_back(p);
    }
    std::vector<Move> moves;
    for (int i = 0; i <= n; ++i)
        for (int j = i + 1; j <= n; ++j) {
            moves.push_back({i, j, -1});
            for (int k = j + 1; k <= n; ++k) moves.push_back({i, j, k});
        }
    // Number of adjacencies of g cut by a move.
    const auto cut = [](const Graph& g, Move m) {
        return g.adjacency(m.i) + g.adjacency(m.j) + (m.k >= 0 && g.adjacency(m.k));
    };

    constexpr int buckets = 64;
    std::vector<std::vector<std::vector<uint64_t>>> found(omp_get_max_threads(),
                                                          std::vector<std::vector<uint64_t>>(buckets));
    long expansions = 0, pairs = 0, reduced = 0;
#pragma omp parallel for schedule(dynamic, 1) reduction(+ : expansions, pairs, reduced)
    for (std::size_t s = 0; s < seeds.size(); ++s) {
        std::vector<uint64_t> local;
        for (uint32_t mask = 0; mask < 1u << (n + 1); ++mask) {
            if (std::popcount(mask) != 3) continue;
            ++expansions;
            const Permutation q = expand(seeds[s], mask);
            const Graph g = graph(q);
            for (const Move first : moves) {
                if (cut(g, first) < 2) continue;
                const Permutation r = apply_move(q, first);
                const Graph h = graph(r);
                const int left = adjacencies(h);
                for (const Move second : moves) {
                    if (cut(h, second) < left) continue;
                    ++pairs;
                    const Permutation p = apply_move(r, second);
                    if (adjacencies(graph(p))) continue;
                    ++reduced;
                    local.push_back(class_code(p));
                }
            }
        }
        sort_unique(local);
        for (const uint64_t c : local) found[omp_get_thread_num()][c % buckets].push_back(c);
    }
    long classes = 0;
#pragma omp parallel for schedule(dynamic, 1) reduction(+ : classes)
    for (int b = 0; b < buckets; ++b) {
        std::vector<uint64_t> all;
        for (auto& part : found) {
            all.insert(all.end(), part[b].begin(), part[b].end());
            std::vector<uint64_t>().swap(part[b]);
        }
        sort_unique(all);
        classes += all.size();
    }
    std::cout << "seeds," << seeds.size() << "\nexpansions," << expansions
              << "\ninverse_move_pairs," << pairs << "\nreduced_results," << reduced
              << "\nclasses_under_inversion_and_reflection," << classes << '\n';
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 2;
}
