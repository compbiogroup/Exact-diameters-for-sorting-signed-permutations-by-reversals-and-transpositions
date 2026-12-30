#include "patterns16.hpp"

namespace {

using Support = std::array<uint32_t, 4>;

template <int N>
uint32_t image(uint32_t mask, int shift, bool reflect) {
    constexpr uint32_t full = (1u << N) - 1;
    if (reflect) {
        uint32_t other = 0;
        for (; mask; mask &= mask - 1) {
            const int j = std::countr_zero(mask);
            other |= 1u << ((N - j) % N);
        }
        mask = other;
    }
    return ((mask << shift) | (mask >> (N - shift))) & full;
}

template <int N, int A, int B, int C>
void layouts() {
    constexpr uint32_t full = (1u << N) - 1;
    constexpr int D = N - A - B - C;
    static_assert(A != B && A != C && A != D);
    size_t index = 0;
    std::cout << "layout,a,b,c,d,orbit\n";
    for (uint32_t anchor = 1; anchor < full; ++anchor) {
        if (std::popcount(anchor) != A) continue;
        std::vector<std::pair<int, bool>> stabilizer;
        auto least = anchor;
        for (int shift = 0; shift < N; ++shift) {
            for (const bool reflect : {false, true}) {
                const auto transformed = image<N>(anchor, shift, reflect);
                least = std::min(least, transformed);
                if (transformed == anchor) stabilizer.emplace_back(shift, reflect);
            }
        }
        if (least != anchor) continue;
        const auto free = full ^ anchor;
        for (uint32_t b = free; b; b = (b - 1) & free) {
            if (std::popcount(b) != B) continue;
            const auto rest = free ^ b;
            for (uint32_t c = rest; c; c = (c - 1) & rest) {
                if (std::popcount(c) != C) continue;
                const auto d = rest ^ c;
                if constexpr (B == C) if (b > c) continue;
                if constexpr (C == D) if (c > d) continue;
                const Support candidate{anchor, b, c, d};
                Support key = candidate;
                uint32_t fixed = 0;
                for (const auto [shift, reflect] : stabilizer) {
                    Support other{anchor, image<N>(b, shift, reflect), image<N>(c, shift, reflect),
                                  image<N>(d, shift, reflect)};
                    if constexpr (B == D) std::sort(other.begin() + 1, other.end());
                    else if constexpr (B == C) std::sort(other.begin() + 1, other.begin() + 3);
                    key = std::min(key, other);
                    fixed += other == candidate;
                }
                if (key == candidate) {
                    check(fixed && 2 * N % fixed == 0, "invalid stabilizer size");
                    std::cout << index++ << ',' << anchor << ',' << b << ',' << c << ',' << d
                              << ',' << 2 * N / fixed << '\n';
                }
            }
        }
    }
}

struct LayoutRow {
    size_t id;
    Support support;
};

std::vector<LayoutRow> load_layouts(const std::string& path) {
    std::ifstream stream(path);
    check(bool(stream), "failed to open layout list");
    std::string line;
    std::getline(stream, line);
    check(line == "layout,a,b,c,d,orbit", "invalid layout header");
    std::vector<LayoutRow> answer;
    while (std::getline(stream, line)) {
        std::replace(line.begin(), line.end(), ',', ' ');
        std::istringstream row(line);
        LayoutRow layout{};
        int orbit;
        row >> layout.id >> layout.support[0] >> layout.support[1] >> layout.support[2] >> layout.support[3] >> orbit;
        check(bool(row) && (answer.empty() || answer.back().id < layout.id), "bad layout record");
        answer.push_back(layout);
    }
    return answer;
}

template <size_t K>
std::vector<Matching<K>> read_patterns(const std::string& path) {
    std::ifstream stream(path, std::ios::binary);
    check(bool(stream), "failed to open templates");
    std::vector<Matching<K>> result(pattern_count[K]);
    const auto bytes = result.size() * sizeof(Matching<K>);
    stream.read(reinterpret_cast<char*>(result.data()), bytes);
    check(size_t(stream.gcount()) == bytes && stream.peek() == EOF, "wrong size of template file");
    return result;
}

template <size_t K>
struct PatternsAt {
    Matching<K> ends{};
    std::vector<Matching<K>> patterns;

    PatternsAt(uint32_t mask, const std::vector<Matching<K>>& relative) {
        const auto support = positions(mask);
        check(support.size() == K, "wrong support size");
        for (size_t j = 0; j < ends.size(); ++j) ends[j] = 2 * support[j / 2] + (j & 1);
        for (const auto& pattern : relative) {
            Matching<K> global{};
            for (size_t j = 0; j < ends.size(); ++j) global[j] = ends[pattern[j]];
            patterns.push_back(global);
        }
    }

    template <size_t N>
    void install(Matching<N>& gray, const Matching<K>& pattern) const {
        for (size_t j = 0; j < ends.size(); ++j) gray[ends[j]] = pattern[j];
    }
};

template <size_t N>
bool decode(const Matching<N>& gray, Word& word) {
    constexpr int ends = 2 * N;
    std::array<uint8_t, ends> label{};
    int at = 0;
    for (int j = 0; j < ends; j += 2) {
        if (j && !at) return false;
        const int mate = gray[at];
        label[at] = j;
        label[mate] = j + 1;
        at = (mate & 1) ? (mate + 1) % ends : (mate + ends - 1) % ends;
    }
    check(at == 0, "invalid matching traversal");
    for (size_t i = 0; i + 1 < N; ++i) {
        const int x = label[2 * i + 1], y = label[2 * i + 2];
        word[i] = x < y ? (x + 1) / 2 : -x / 2;
    }
    return true;
}

template <size_t N, size_t A, size_t B, size_t C, size_t D, class Proof>
void enumerate(const std::vector<LayoutRow>& rows, const std::string& dest, const std::string& sig,
               const std::vector<Matching<A>>& pa, const std::vector<Matching<B>>& pb,
               const std::vector<Matching<C>>& pc, const std::vector<Matching<D>>& pd, Proof certify) {
    constexpr uint32_t full = (1u << N) - 1;
    OrbitSet unresolved;
    std::cout << "layout,tested,connected,unresolved,one,two_cycle,generic,distinct_unresolved,literal_checks\n";
    for (const auto& layout : rows) {
        uint32_t seen = 0;
        for (const auto mask : layout.support) {
            check(!(seen & mask), "overlapping supports");
            seen |= mask;
        }
        check(seen == full, "missing cuts");
        const PatternsAt<A> a(layout.support[0], pa);
        const PatternsAt<B> b(layout.support[1], pb);
        const PatternsAt<C> c(layout.support[2], pc);
        const PatternsAt<D> d(layout.support[3], pd);
        Matching<N> gray{};
        uint64_t tested = 0, connected = 0, added = 0, literal = 0;
        std::array<uint64_t, 4> counts{};
        for (const auto& a1 : a.patterns) {
            a.template install<N>(gray, a1);
            for (const auto& b1 : b.patterns) {
                b.template install<N>(gray, b1);
                for (const auto& c1 : c.patterns) {
                    c.template install<N>(gray, c1);
                    for (const auto& d1 : d.patterns) {
                        d.template install<N>(gray, d1);
                        ++tested;
                        Word p{};
                        if (!decode<N>(gray, p)) continue;
                        if (connected++ == 0) {
                            const Graph graph(Order(p.data(), N - 1));
                            check(std::equal(gray.begin(), gray.end(), graph.gray.begin()), "invalid decoded word");
                            ++literal;
                        }
                        const int reason = certify(p);
                        ++counts[reason];
                        if (!reason) added += unresolved.try_emplace(orbit_key(p, N - 1), p).second;
                    }
                }
            }
        }
        std::cout << layout.id << ',' << tested << ',' << connected;
        for (const auto count : counts) std::cout << ',' << count;
        std::cout << ',' << added << ',' << literal << '\n';
    }
    write_words(dest, unresolved, N - 1, "e" + std::to_string(rows.front().id) + "_", sig);
}

class PilotProof {
    std::set<Key> catalogue;

public:
    explicit PilotProof(const std::string& file) {
        for (const auto& instance : load(file)) {
            check(instance.p.size() == 12, "incorrect catalogue size");
            check(catalogue.insert(orbit_key(to_word(instance.p), 12)).second, "duplicate catalogue class");
        }
    }

    int certify(const Word& p) const {
        constexpr int n = 15;
        constexpr uint32_t full = (1u << 16) - 1;
        const auto one = [](const Word& q) { return std::popcount(adjacency_mask(q, n)) >= 2; };
        const auto two = [&](const Word& q) {
            const auto shared = adjacency_mask(q, n);
            const int adj = std::popcount(shared);
            if (adj >= 4) return true;
            if (adj < 3) return false;
            int size = 0;
            const auto core = reduced_word(Order(q.data(), n), full ^ shared, size);
            check(size == 12, "bad pilot contraction");
            return !catalogue.contains(orbit_key(core, size));
        };
        return short_proof(p, n, one, two, true);
    }
};

}  // namespace

int main(int argc, char** argv) {
    try {
        check(argc >= 2, "provide a mode");
        const std::string_view mode(argv[1]);
        if (mode == "layouts12") {
            layouts<13, 4, 3, 3>();
        } else if (mode == "layouts15") {
            layouts<16, 3, 4, 4>();
        } else {
            check(argc == 8, "usage: enumerate17 MODE TABLES D10_OR_C12 PAT4 PAT5 LAYOUTS OUT");
            const auto input = load_layouts(argv[6]);
            check(!input.empty(), "no layouts assigned");
            const auto four = read_patterns<4>(argv[4]);
            const auto three = blocked_triangles();
            if (mode == "complete12") {
                const Projections tables(argv[2]);
                const auto d10 = load_diametral(argv[3]);
                const ShortCuts proof(tables, d10);
                enumerate<13, 4, 3, 3, 3>(input, argv[7], "3-3-3-4", four, three, three, three,
                                           [&](const Word& p) { return proof.proof(p, true); });
            } else if (mode == "pilot15") {
                const auto five = read_patterns<5>(argv[5]);
                const PilotProof proof(argv[3]);
                enumerate<16, 3, 4, 4, 5>(input, argv[7], "3-4-4-5", three, four, four, five,
                                           [&](const Word& p) { return proof.certify(p); });
            } else {
                throw std::runtime_error("invalid enumeration mode");
            }
        }
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
