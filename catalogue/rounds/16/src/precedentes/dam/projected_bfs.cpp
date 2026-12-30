#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace {
struct Generator {
    std::array<uint8_t, 9> source{};
    int flip = 0;
};

std::vector<Generator> generators(int n) {
    std::vector<Generator> moves;
    Generator identity;
    std::iota(identity.source.begin(), identity.source.end(), uint8_t{0});
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j <= n; ++j) {
            auto r = identity;
            for (int x = i; x < j; ++x) r.source[x] = j - 1 - (x - i);
            r.flip = (1 << j) - (1 << i);
            moves.push_back(r);
            for (int k = j + 1; k <= n; ++k) {
                auto t = identity;
                const int right_size = k - j;
                for (int x = i; x < i + right_size; ++x) t.source[x] = j + (x - i);
                for (int x = i + right_size; x < k; ++x) t.source[x] = i + (x - i - right_size);
                moves.push_back(t);
            }
        }
    }
    return moves;
}

void build(int n, const std::string& path) {
    std::array<int, 10> factorial{1};
    for (int j = 1; j <= n; ++j) factorial[j] = j * factorial[j - 1];
    const int signs = 1 << n;
    const std::size_t count = std::size_t(factorial[n]) * signs;
    const auto moves = generators(n);
    const std::size_t degree = moves.size();
    std::vector<uint32_t> next_rank(std::size_t(factorial[n]) * degree);
    std::vector<uint16_t> next_sign(signs * degree);
    #pragma omp parallel for schedule(static)
    for (int r = 0; r < factorial[n]; ++r) {
        std::array<uint8_t, 9> order{};
        unsigned mask = signs - 1;
        int rest = r;
        for (int j = 0; j < n; ++j) {
            unsigned choices = mask;
            const int place = rest / factorial[n - 1 - j];
            for (int k = 0; k < place; ++k) choices &= choices - 1;
            const auto v = std::countr_zero(choices);
            order[j] = v;
            mask ^= 1u << v;
            rest %= factorial[n - 1 - j];
        }
        for (std::size_t m = 0; m < degree; ++m) {
            unsigned available = signs - 1;
            uint32_t destination = 0;
            for (int j = 0; j < n; ++j) {
                const unsigned v = order[moves[m].source[j]];
                destination = destination * (n - j) + std::popcount(available & ((1u << v) - 1));
                available ^= 1u << v;
            }
            next_rank[r * degree + m] = destination << n;
        }
    }
    for (int s = 0; s < signs; ++s) {
        for (std::size_t m = 0; m < degree; ++m) {
            auto t = moves[m].flip;
            for (int j = 0; j < n; ++j) t ^= ((s >> moves[m].source[j]) & 1) << j;
            next_sign[s * degree + m] = t;
        }
    }
    std::vector<uint8_t> dist(count, 255);
    dist[0] = 0;
    std::vector<uint32_t> frontier{0};
    int threads = 1;
    #ifdef _OPENMP
    threads = omp_get_max_threads();
    #endif
    std::vector<std::vector<uint32_t>> pieces(threads);
    std::size_t discovered = 1;
    for (uint8_t level = 0; !frontier.empty() && discovered < count; ++level) {
        #pragma omp parallel
        {
            int id = 0;
            #ifdef _OPENMP
            id = omp_get_thread_num();
            #endif
            auto& part = pieces[id];
            #pragma omp for schedule(static)
            for (std::size_t ix = 0; ix < frontier.size(); ++ix) {
                const uint32_t u = frontier[ix];
                const auto* b = next_rank.data() + (u >> n) * degree;
                const auto* s = next_sign.data() + (u & (signs - 1)) * degree;
                for (std::size_t m = 0; m < degree; ++m) {
                    const auto v = b[m] | s[m];
                    auto& cell = dist[v];
                    if (__atomic_load_n(&cell, __ATOMIC_RELAXED) != 255) continue;
                    uint8_t unseen = 255;
                    if (__atomic_compare_exchange_n(&cell, &unseen, level + 1, false,
                                                    __ATOMIC_RELAXED, __ATOMIC_RELAXED))
                        part.push_back(v);
                }
            }
        }
        std::size_t size = 0;
        for (const auto& part : pieces) size += part.size();
        discovered += size;
        std::cerr << n << '\t' << int(level + 1) << '\t' << size << '\t' << discovered << '\n';
        frontier.clear();
        if (discovered == count) break;
        frontier.reserve(size);
        for (auto& part : pieces) {
            frontier.insert(frontier.end(), part.begin(), part.end());
            part.clear();
        }
    }
    if (discovered != count) throw std::runtime_error("incomplete BFS");
    std::ofstream output(path, std::ios::binary);
    output.write(reinterpret_cast<const char*>(dist.data()), dist.size());
    if (!output) throw std::runtime_error("write failed");
}
}  // namespace

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "Usage: projected_bfs SIZE OUTPUT\n";
        return 2;
    }
    const int n = std::stoi(argv[1]);
    if (n < 1 || n > 9) return 2;
    build(n, argv[2]);
}
