#pragma once
#include "common16.hpp"

namespace {

bool clockwise(int a, int b, int c) {
    return (a < b && b < c) || (b < c && c < a) || (c < a && a < b);
}

template <size_t K>
Matching<K> signed_cycle(const std::array<int, K>& cuts, uint32_t signs) {
    Matching<K> gray{};
    for (size_t i = 0; i < K; ++i) {
        const int a = cuts[i], b = cuts[(i + 1) % K];
        const int u = 2 * a + ((signs >> i) & 1);
        const int v = 2 * b + (1 ^ ((signs >> ((i + 1) % K)) & 1));
        gray[u] = v;
        gray[v] = u;
    }
    return gray;
}

template <size_t K>
bool local_word(const Matching<K>& gray, Word& word) {
    constexpr int ends = 2 * K;
    std::array<uint8_t, ends> labels{};
    int position = 0;
    for (int j = 0; j < ends; j += 2) {
        if (j && position == 0) return false;
        const int mate = gray[position];
        labels[position] = j;
        labels[mate] = j + 1;
        position = (mate & 1) ? (mate + 1) % ends : (mate + ends - 1) % ends;
    }
    check(position == 0, "invalid alternating cycle");
    for (size_t i = 0; i < K - 1; ++i) {
        const int a = labels[2 * i + 1], b = labels[2 * i + 2];
        word[i] = a < b ? (a + 1) / 2 : -a / 2;
    }
    return true;
}

constexpr std::array<int, 11> local_horizon{0,0,0,0,2,2,3,4,4,5,6};
constexpr std::array<uint64_t, 11> pattern_count{0,0,0,4,27,222,1926,17137,267504,3245555,48680953};
constexpr std::array<uint64_t, 11> two_free_count{0,0,0,7,31,222,2049,21913,275760,3974172,64302895};

template <size_t K>
uint32_t triplet_orders(const std::array<int,K>& cuts) {
    uint32_t flags = 0;
    for (size_t i = 0; i < K; ++i)
        if (clockwise(cuts[i], cuts[(i + 1) % K], cuts[(i + 2) % K])) flags |= 1u << i;
    return flags;
}

template <size_t K>
std::vector<std::vector<uint16_t>> sign_masks(bool fix_first = true) {
    std::vector<std::vector<uint16_t>> rows(1u << K);
    for (uint32_t order = 0; order < rows.size(); ++order) {
        for (uint32_t signs = 0; signs < rows.size(); signs += fix_first ? 2 : 1) {
            const uint32_t rotated = signs | (signs << K);
            bool safe = true;
            for (size_t i = 0; i < K && safe; ++i) {
                const auto triple = (rotated >> i) & 7;
                safe = (order >> i) & 1 ? triple != 0 : triple != 7;
            }
            if (safe) rows[order].push_back(signs);
        }
    }
    return rows;
}

template <size_t K>
void write_templates(const Projections& tables, const std::string& path) {
    const auto allowed = sign_masks<K>();
    std::array<int, K> cuts{};
    std::iota(cuts.begin(), cuts.end(), 0);
    std::ofstream out(path, std::ios::binary);
    check(bool(out), "cannot write cycle templates");
    uint64_t entered = 0, saved = 0;
    do {
        const auto& signs = allowed[triplet_orders(cuts)];
        entered += signs.size();
        for (const uint32_t mask : signs) {
            const auto gray = signed_cycle(cuts, mask);
            Word p{};
            if (local_word<K>(gray, p) &&
                tables.bound(Order(p.data(), K - 1), (1u << K) - 1, local_horizon[K]) <= local_horizon[K])
                continue;
            out.write(reinterpret_cast<const char*>(gray.data()), gray.size());
            ++saved;
        }
    } while (std::next_permutation(cuts.begin() + 1, cuts.end()));
    out.close();
    check(bool(out) && entered == two_free_count[K] && saved == pattern_count[K], "template census disagrees");
    std::cout << "length,without_two,local_cheap,retained\n";
    std::cout << K << ',' << entered << ',' << entered - saved << ',' << saved << '\n';
}

}  // namespace
