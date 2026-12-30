#define RT_TWO_CYCLE_EMBEDDED
#include "two_cycle_cut.cpp"
#undef RT_TWO_CYCLE_EMBEDDED

#include <optional>

namespace {

constexpr int number_of_cuts = 13;
constexpr uint32_t full12 = (1u << number_of_cuts) - 1;

template <size_t K>
using Matching = std::array<uint8_t, 2 * K>;

using Gray12 = Matching<number_of_cuts>;
using Layout = std::pair<uint32_t, uint32_t>;

template <size_t K>
std::vector<Matching<K>> cycle_matchings() {
    std::array<int, K> order{};
    std::iota(order.begin(), order.end(), 0);
    std::vector<Matching<K>> result;
    do {
        for (uint32_t signs = 0; signs < (1u << K); signs += 2) {
            Matching<K> gray{};
            for (size_t i = 0; i < K; ++i) {
                const int a = order[i];
                const int b = order[(i + 1) % K];
                const int u = 2 * a + ((signs >> a) & 1);
                const int v = (2 * b + ((signs >> b) & 1)) ^ 1;
                gray[u] = v;
                gray[v] = u;
            }
            result.push_back(gray);
        }
    } while (std::next_permutation(order.begin() + 1, order.end()));
    return result;
}

std::vector<Matching<3>> blocked_triangles() {
    std::set<Matching<3>> feasible;
    for (const Word macros : {Word{2, 1}, Word{-1, -2}, Word{-2, 1}, Word{2, -1}}) {
        const Graph graph(Order(macros.data(), 2));
        check(graph.c == 1 && graph.length[0] == 3, "a local template is not a 3-cycle");
        Matching<3> gray{};
        std::copy_n(graph.gray.begin(), gray.size(), gray.begin());
        feasible.insert(gray);
    }
    std::vector<Matching<3>> blocked;
    for (const auto& pattern : cycle_matchings<3>())
        if (!feasible.contains(pattern)) blocked.push_back(pattern);
    check(feasible.size() == 4 && blocked.size() == 4, "incorrect local classification");
    return blocked;
}

std::vector<uint32_t> masks_with_three(uint32_t full) {
    std::vector<uint32_t> result;
    for (uint32_t mask = 0; mask < full; ++mask)
        if (std::popcount(mask) == 3) result.push_back(mask);
    return result;
}

int marker_of(int end) {
    const int marker = end / 2 + (end & 1);
    return marker == number_of_cuts ? 0 : marker;
}

template <size_t K>
void install(Gray12& gray, const Matching<K>& relative, const std::vector<int>& support) {
    for (size_t i = 0; i < 2 * K; ++i) {
        const int j = relative[i];
        gray[2 * support[i / 2] + (i & 1)] = 2 * support[j / 2] + (j & 1);
    }
}

bool word_from_matching(const Gray12& gray, Word& word) {
    constexpr int ends = 2 * number_of_cuts;
    std::array<uint8_t, ends> labels{};
    uint32_t seen = 0;
    int position = 0;
    for (int j = 0; j < ends; j += 2) {
        if (seen & (1u << position)) return false;
        const int mate = gray[position];
        labels[position] = j;
        labels[mate] = j + 1;
        seen |= (1u << position) | (1u << mate);
        position = mate & 1 ? mate + 1 : mate - 1;
        if (position == ends) position = 0;
        if (position == -1) position = ends - 1;
    }
    check(position == 0 && std::popcount(seen) == ends, "invalid alternating traversal");
    for (int i = 0; i < 12; ++i) {
        const int a = labels[2 * i + 1], b = labels[2 * i + 2];
        word[i] = a < b ? (a + 1) / 2 : -(a / 2);
    }
    return true;
}

class Collector12 {
    const ShortCuts& short_cuts;

public:
    std::array<uint64_t, 4> counts{};
    OrbitSet survivors;

    explicit Collector12(const ShortCuts& tests) : short_cuts(tests) {}

    void consider(const Word& word) {
        const int reason = short_cuts.proof(word, true);
        ++counts[reason];
        if (!reason) survivors.try_emplace(orbit_key(word, 12), word);
    }
};

void write_words(std::ostream& out, const OrbitSet& words, int n, const std::string& prefix,
                 std::string_view signature_label) {
    size_t index = 0;
    for (const auto& [key, word] : words) {
        out << prefix << index++ << ' ' << signature_label;
        for (int i = 0; i < n; ++i) out << ' ' << int(word[i]);
        out << '\n';
    }
}

void write_words(const std::string& path, const OrbitSet& words, int n, const std::string& prefix,
                 std::string_view signature_label) {
    std::ofstream out(path);
    check(bool(out), "failed to open output");
    write_words(out, words, n, prefix, signature_label);
    check(bool(out), "failed to write words");
}

Word inverse_triangle_order(const Word& expanded, const std::vector<int>& cuts,
                            const std::array<int, 2>& blocks) {
    Word result = expanded;
    int index = cuts[0];
    for (const int block : blocks) {
        if (block > 0) {
            for (int i = cuts[block - 1]; i < cuts[block]; ++i) result[index++] = expanded[i];
        } else {
            for (int i = cuts[-block]; i > cuts[-block - 1]; --i) result[index++] = -expanded[i - 1];
        }
    }
    return result;
}

void enumerate_local(const std::string& catalog, int shard, int shards,
                     const ShortCuts& tests, const std::string& result_path) {
    const auto masks = masks_with_three(full12);
    OrbitSet seeds;
    for (const auto& row : load(catalog)) {
        check(row.p.size() == 9, "invalid seed");
        const auto word = to_word(row.p);
        if (sorted_lengths(Graph(Order(word.data(), 9))) == Signature{4, 6})
            seeds.try_emplace(dihedral_key(word, 9), word);
    }
    check(seeds.size() == 212, "incomplete set of size-nine seeds");
    const std::array<std::array<int, 2>, 3> orders{{{-1, -2}, {-2, 1}, {2, -1}}};
    Collector12 collector(tests);
    size_t position = 0, selected = 0;
    for (const auto& [key, seed] : seeds) {
        if (position++ % shards != size_t(shard)) continue;
        ++selected;
        for (const uint32_t mask : masks) {
            const auto expanded = expand(seed, 12, mask);
            const auto cuts = positions(adjacency_mask(expanded, 12));
            check(cuts.size() == 3, "incorrect expansion");
            for (const auto& order : orders) collector.consider(inverse_triangle_order(expanded, cuts, order));
        }
    }
    write_words(result_path, collector.survivors, 12, "l" + std::to_string(shard) + "_", "3-4-6");
    std::cout << "shard,seeds,expanded,generated,unresolved,one,two,generic,distinct_unresolved\n";
    std::cout << shard << ',' << selected << ',' << selected * masks.size() << ','
              << selected * masks.size() * 3;
    for (const auto value : collector.counts) std::cout << ',' << value;
    std::cout << ',' << collector.survivors.size() << '\n';
}

}  // namespace
