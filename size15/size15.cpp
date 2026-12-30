// Proposition 10: a size-fifteen permutation at distance eleven has no 2-cycle.
// The program inserts three adjacencies in every catalog seed, applies the
// inverse of rule Q3 and certifies distance at most ten for every result.
// usage: size15 TABLES SIZE10_LAYER SIZE12_CATALOG
#include <map>
#include <set>
#include <unordered_set>

#include <omp.h>

#include "signed_permutations.hpp"

struct KeyHash {
    std::size_t operator()(Key code) const {
        uint64_t a = uint64_t(code) ^ uint64_t(code >> 64) * 0x9E3779B97F4A7C15ull;
        a = (a ^ a >> 31) * 0xBF58476D1CE4E5B9ull;
        return a ^ a >> 29;
    }
};
using KeySet = std::unordered_set<Key, KeyHash>;

std::vector<Permutation> read_list(const std::string& path) {
    std::ifstream input(path);
    if (!input) throw std::runtime_error("cannot open " + path);
    std::vector<Permutation> list;
    for (std::string line; std::getline(input, line);) {
        std::istringstream fields(line);
        std::string name, tag;
        if (!(fields >> name >> tag)) continue;
        Permutation p;
        for (int x; fields >> x;) p.entry[++p.size] = x;
        list.push_back(p);
    }
    return list;
}

// Exact distances through size nine, indexed as in Appendix A.1.
class ExactTables {
    std::array<std::vector<uint8_t>, 10> distance;

public:
    explicit ExactTables(const std::string& folder) {
        std::size_t states = 1;
        for (int n = 1; n <= 9; ++n) {
            distance[n].resize(states *= 2 * n);
            std::ifstream input(folder + "/dist_" + std::to_string(n) + ".bin", std::ios::binary);
            input.read(reinterpret_cast<char*>(distance[n].data()), distance[n].size());
            if (!input) throw std::runtime_error("missing distance table");
        }
    }
    int operator()(const Permutation& p) const {
        if (!p.size) return 0;
        std::size_t rank = 0;
        uint32_t available = (2u << p.size) - 2, signs = 0;
        for (int i = 1; i <= p.size; ++i) {
            const int a = std::abs(p.entry[i]);
            rank = rank * (p.size + 1 - i) + std::popcount(available & ((1u << a) - 1));
            available ^= 1u << a;
            signs |= uint32_t(p.entry[i] < 0) << (i - 1);
        }
        return distance[p.size][rank << p.size | signs];
    }
};

class Certifier {
    // D(0),...,D(14) and the bound D(15) <= D(14)+1.
    static constexpr std::array<int, 16> diameter{0, 1, 2, 3, 4, 4, 5, 6, 6, 7, 8, 8, 9, 9, 10, 11};
    const ExactTables& tables;
    const KeySet &layer10, &layer12;

    // Bound for a reduced permutation from the tables, the complete diameter
    // layers at sizes ten and twelve, the diameters and N-c.
    int bound(const Permutation& p) const {
        if (p.size <= 9) return tables(p);
        int d = diameter[p.size];
        if (p.size == 10 && !layer10.contains(key(p))) d = 7;
        if (p.size == 12 && !layer12.contains(key(p))) d = 8;
        return std::min(d, p.size + 1 - int(signature(graph(p)).size()));
    }

public:
    Certifier(const ExactTables& t, const KeySet& s10, const KeySet& s12)
        : tables(t), layer10(s10), layer12(s12) {}

    // True if a prefix of at most `prefix` moves, each creating an adjacency,
    // proves distance at most `budget`.
    bool certify(const Permutation& state, int budget, int prefix) const {
        const Permutation p = contract(state);
        if (bound(p) <= budget) return true;
        if (!prefix || !budget) return false;
        const Graph g = graph(p);
        std::vector<std::pair<int, Move>> moves;
        for (int i = 0; i < g.cuts; ++i)
            for (int j = i + 1; j < g.cuts; ++j) {
                if (const int a = gain(g, {i, j, -1})) moves.push_back({-a, {i, j, -1}});
                for (int k = j + 1; k < g.cuts; ++k)
                    if (const int a = gain(g, {i, j, k})) moves.push_back({-a, {i, j, k}});
            }
        std::stable_sort(moves.begin(), moves.end(),
                         [](const auto& a, const auto& b) { return a.first < b.first; });
        return std::any_of(moves.begin(), moves.end(), [&](const auto& m) {
            return certify(apply_move(p, m.second), budget - 1, prefix - 1);
        });
    }
};

bool some_move_creates_two(const Graph& g) {
    for (int i = 0; i < g.cuts; ++i)
        for (int j = i + 1; j < g.cuts; ++j) {
            if (gain(g, {i, j, -1}) >= 2) return true;
            for (int k = j + 1; k < g.cuts; ++k)
                if (gain(g, {i, j, k}) >= 2) return true;
        }
    return false;
}

int main(int argc, char** argv) try {
    if (argc != 4) throw std::runtime_error("usage: size15 TABLES SIZE10_LAYER SIZE12_CATALOG");
    const ExactTables tables(argv[1]);
    KeySet layer10, layer12;
    for (const auto& p : read_list(argv[2])) layer10.insert(key(p));

    // One seed for each dihedral orbit in a catalog class.
    std::vector<Permutation> seeds;
    for (const auto& p : read_list(argv[3])) {
        std::set<Key> orbit;
        for (const auto& q : dihedral_images(p)) orbit.insert(key(q));
        seeds.push_back(p);
        const Permutation q = inverse(p);
        if (!orbit.contains(key(q))) seeds.push_back(q);
        for (const auto& r : dihedral_images(q)) orbit.insert(key(r));
        layer12.insert(orbit.begin(), orbit.end());
    }
    std::vector<uint32_t> masks;
    for (uint32_t mask = 0; mask < 1u << 16; ++mask)
        if (std::popcount(mask) == 3) masks.push_back(mask);

    const int threads = omp_get_max_threads();
    std::vector<std::vector<Key>> pending(threads);
    std::vector<std::map<std::vector<int>, long>> by_signature(threads);
    long generated = 0, one_move = 0, unexpected = 0;
#pragma omp parallel for schedule(dynamic, 4) reduction(+ : generated, one_move, unexpected)
    for (std::size_t s = 0; s < seeds.size(); ++s) {
        const int me = omp_get_thread_num();
        for (uint32_t mask : masks) {
            const Permutation q = expand(seeds[s], mask);
            const Graph g = graph(q);
            std::vector<int> marked;
            for (int c = 0; c < g.cuts; ++c)
                if (g.adjacency(c)) marked.push_back(c);
            for (int fourth = 0; fourth < g.cuts; ++fourth) {
                if (g.adjacency(fourth)) continue;
                auto cuts = marked;
                cuts.push_back(fourth);
                std::sort(cuts.begin(), cuts.end());
                for (const auto& order : orders_q3) {
                    const Permutation p = rearrange(q, cuts, order);
                    const Graph h = graph(p);
                    const auto lengths = signature(h);
                    ++generated;
                    ++by_signature[me][lengths];
                    unexpected += lengths.back() != 2;  // reduced, with a 2-cycle
                    if (some_move_creates_two(h))
                        ++one_move;
                    else
                        pending[me].push_back(orbit_key(p, true));
                }
            }
        }
    }
    std::vector<Key> classes;
    for (auto& part : pending) {
        classes.insert(classes.end(), part.begin(), part.end());
        std::vector<Key>().swap(part);
    }
    std::sort(classes.begin(), classes.end());
    classes.erase(std::unique(classes.begin(), classes.end()), classes.end());
    for (int t = 1; t < threads; ++t)
        for (const auto& [lengths, count] : by_signature[t]) by_signature[0][lengths] += count;

    const Certifier certifier(tables, layer10, layer12);
    long prefix_1 = 0, prefix_2 = 0, prefix_3 = 0, prefix_4 = 0, open = 0;
#pragma omp parallel for schedule(dynamic, 64) \
    reduction(+ : prefix_1, prefix_2, prefix_3, prefix_4, open)
    for (std::size_t c = 0; c < classes.size(); ++c) {
        const Permutation p = decode(classes[c], 15);
        int length = 1;
        while (length <= 4 && !certifier.certify(p, 10, length)) ++length;
        ++(length == 1   ? prefix_1
           : length == 2 ? prefix_2
           : length == 3 ? prefix_3
           : length == 4 ? prefix_4
                         : open);
    }
    std::cout << "size_10_layer," << layer10.size() << "\nsize_12_layer," << layer12.size()
              << "\nseeds," << seeds.size() << "\ninsertions_per_seed," << masks.size()
              << "\ngenerated," << generated << "\nnot_reduced_or_no_2_cycle," << unexpected
              << "\none_move_creates_two_adjacencies," << one_move << "\nremaining_classes,"
              << classes.size() << "\nprefix_1," << prefix_1 << "\nprefix_2," << prefix_2
              << "\nprefix_3," << prefix_3 << "\nprefix_4," << prefix_4 << "\nopen," << open
              << '\n';
    for (const auto& [lengths, count] : by_signature[0]) {
        std::cout << "signature ";
        for (std::size_t i = 0; i < lengths.size(); ++i) std::cout << (i ? "-" : "") << lengths[i];
        std::cout << ',' << count << '\n';
    }
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 2;
}
