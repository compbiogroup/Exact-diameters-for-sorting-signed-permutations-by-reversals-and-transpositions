#include "patterns16.hpp"

#include <fcntl.h>
#include <span>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>

namespace {

template <size_t K>
class Templates {
    const Matching<K>* data = nullptr;
    size_t bytes = 0;

public:
    explicit Templates(const std::string& path) {
        static_assert(sizeof(Matching<K>) == 2 * K);
        const int fd = open(path.c_str(), O_RDONLY);
        check(fd >= 0, "cannot open cycle templates");
        struct stat info {};
        if (fstat(fd, &info) == 0) bytes = info.st_size;
        if (bytes != pattern_count[K] * sizeof(Matching<K>)) {
            close(fd);
            check(false, "wrong length of cycle templates");
        }
        const auto* ptr = mmap(nullptr, bytes, PROT_READ, MAP_SHARED, fd, 0);
        close(fd);
        check(ptr != MAP_FAILED, "cannot map cycle templates");
        data = static_cast<const Matching<K>*>(ptr);
    }
    Templates(const Templates&) = delete;
    Templates& operator=(const Templates&) = delete;
    ~Templates() { if (data) munmap(const_cast<Matching<K>*>(data), bytes); }
    std::span<const Matching<K>> view() const { return {data, bytes / sizeof(Matching<K>)}; }
};

std::vector<uint32_t> layouts(int count) {
    std::vector<uint32_t> answer;
    for (uint32_t mask = 0; mask <= full12; ++mask) {
        if (std::popcount(mask) != count) continue;
        const auto support = positions(mask);
        auto best = mask;
        for (int j = 0; j < 13; ++j)
            for (int s : {-1, 1}) {
                uint32_t image = 0;
                for (const int v : support) image |= 1u << ((j + s * v + 13) % 13);
                best = std::min(best, image);
            }
        if (best == mask) answer.push_back(mask);
    }
    return answer;
}

template <size_t K>
std::optional<Matching<K>> marker_paths(const Gray12& gray, const std::vector<int>& tail) {
    std::array<int, 13> parent{};
    std::iota(parent.begin(), parent.end(), 0);
    const auto root = [&](int x) {
        while (x != parent[x]) x = parent[x];
        return x;
    };
    for (size_t u = 0; u < gray.size(); ++u) {
        const auto v = gray[u];
        if (v <= u || v >= gray.size()) continue;
        const int x = root(marker_of(u)), y = root(marker_of(v));
        if (x == y) return std::nullopt;
        parent[x] = y;
    }
    std::array<int, 13> first{};
    first.fill(-1);
    Matching<K> paths{};
    paths.fill(255);
    for (int j = 0; j < int(paths.size()); ++j) {
        const int x = root(marker_of(2 * tail[j / 2] + (j & 1)));
        if (first[x] < 0) first[x] = j;
        else {
            check(paths[first[x]] == 255, "too many exposed endpoints");
            paths[first[x]] = j;
            paths[j] = first[x];
        }
    }
    check(std::find(paths.begin(), paths.end(), 255) == paths.end(), "unpaired exposed endpoint");
    return paths;
}

template <size_t K>
bool joins_paths(const Matching<K>& g, const Matching<K>& paths) {
    int x = 0;
    for (size_t i = 1; i < K; ++i) {
        x = paths[g[x]];
        if (!x) return false;
    }
    return paths[g[x]] == 0;
}

template <size_t K>
void install_fast(Gray12& gray, const Matching<K>& relative, const std::array<uint8_t,2*K>& ends) {
    for (size_t i = 0; i < ends.size(); ++i) gray[ends[i]] = ends[relative[i]];
}

std::string signature_string(const Signature& sig) {
    std::ostringstream out;
    print_signature(out, sig);
    return out.str();
}

template <size_t A>
void dense(const Projections& tables, const Diametral& d10, const std::string& directory,
           int index, const std::string& output, bool audit) {
    constexpr size_t B = 13 - A;
    const auto all = layouts(A);
    check(0 <= index && index < int(all.size()), "invalid layout index");
    const auto mask = all[index];
    const auto a = positions(mask), b = positions(full12 ^ mask);
    std::array<uint8_t, 2 * B> tail_ends{};
    for (size_t i = 0; i < B; ++i) {
        tail_ends[2 * i] = 2 * b[i];
        tail_ends[2 * i + 1] = 2 * b[i] + 1;
    }
    const auto file = [&](int k) { return directory + "/patterns" + std::to_string(k) + ".bin"; };
    const Templates<B> last(file(B));
    std::map<Matching<B>, std::vector<Gray12>> groups;
    uint64_t sealed = 0, tests = 0;
    const auto add = [&](const Matching<A>& pattern) {
        Gray12 gray;
        gray.fill(255);
        install<A>(gray, pattern, a);
        const auto paths = marker_paths<B>(gray, b);
        if (!paths) {
            ++sealed;
            if (audit) {
                install_fast<B>(gray, last.view().front(), tail_ends);
                Word p{};
                check(!word_from_matching(gray, p), "sealed component completed");
                ++tests;
            }
            return;
        }
        groups[*paths].push_back(gray);
    };
    if constexpr (A == 3) {
        for (const auto& pattern : blocked_triangles()) add(pattern);
    } else {
        const Templates<A> first(file(A));
        for (const auto& pattern : first.view()) add(pattern);
    }
    const ShortCuts shortcuts(tables, d10);
    Collector12 collector(shortcuts);
    uint64_t connected = 0;
    const Signature sig{A, B};
    for (auto& [paths, partials] : groups) {
        size_t j = 0;
        for (const auto& pattern : last.view()) {
            const bool fills = joins_paths<B>(pattern, paths);
            if (audit && j % 16381 == 0) {
                auto probe = partials.front();
                install_fast<B>(probe, pattern, tail_ends);
                Word p{};
                check(word_from_matching(probe, p) == fills, "wrong marker-path connectivity");
                if (fills) check(sorted_lengths(Graph(Order(p.data(), 12))) == sig, "wrong signature");
                ++tests;
            }
            ++j;
            if (!fills) continue;
            connected += partials.size();
            for (auto& gray : partials) {
                install_fast<B>(gray, pattern, tail_ends);
                Word p{};
                check(word_from_matching(gray, p), "invalid completed word");
                collector.consider(p);
            }
        }
    }
    write_words(output, collector.survivors, 12, "b" + std::to_string(index) + "_", signature_string(sig));
    std::cout << "layout,first_mask,sealed,path_types,connected,unresolved,one,two,generic,distinct_unresolved,literal_tests\n";
    std::cout << index << ',' << mask << ',' << sealed << ',' << groups.size() << ',' << connected;
    for (const auto count : collector.counts) std::cout << ',' << count;
    std::cout << ',' << collector.survivors.size() << ',' << tests << '\n';
}

void merge(int argc, char** argv) {
    check(argc >= 5, "usage: dense16 merge SIG OUT INPUT...");
    const std::string sig = argv[2];
    Signature expected;
    std::istringstream parts(sig);
    for (std::string length; std::getline(parts, length, '-');) expected.push_back(std::stoi(length));
    const int n = std::accumulate(expected.begin(), expected.end(), 0) - 1;
    check(n == 11 || n == 12 || n == 15, "invalid signature");
    size_t before = 0;
    OrbitSet orbits;
    for (int i = 4; i < argc; ++i)
        for (const auto& row : load(argv[i])) {
            check(int(row.p.size()) == n, "wrong input length");
            const auto word = to_word(row.p);
            check(sorted_lengths(Graph(Order(word.data(), n))) == expected, "wrong input signature");
            orbits.try_emplace(orbit_key(word, n), word);
            ++before;
        }
    write_words(argv[3], orbits, n, "c" + std::to_string(n) + "_", sig);
    std::cout << "before_merge,distinct\n" << before << ',' << orbits.size() << '\n';
}

}  // namespace

int main(int argc, char** argv) {
    try {
        check(argc >= 2, "provide a mode");
        const std::string_view mode(argv[1]);
        if (mode == "merge") {
            merge(argc, argv);
        } else if (mode == "layouts") {
            check(argc == 3, "usage: dense16 layouts SHORT_CYCLE");
            const auto masks = layouts(std::stoi(argv[2]));
            std::cout << "layout,first_mask\n";
            for (size_t i = 0; i < masks.size(); ++i) std::cout << i << ',' << masks[i] << '\n';
        } else {
            check(argc >= 5, "provide exact tables and output path");
            const Projections tables(argv[2]);
            if (mode == "templates") {
                check(argc == 5, "usage: dense16 templates TABLES LENGTH OUTPUT");
                switch (std::stoi(argv[3])) {
                    case 4: write_templates<4>(tables, argv[4]); break;
                    case 5: write_templates<5>(tables, argv[4]); break;
                    case 6: write_templates<6>(tables, argv[4]); break;
                    case 7: write_templates<7>(tables, argv[4]); break;
                    case 8: write_templates<8>(tables, argv[4]); break;
                    case 9: write_templates<9>(tables, argv[4]); break;
                    case 10: write_templates<10>(tables, argv[4]); break;
                    default: check(false, "invalid cycle length");
                }
            } else {
                const auto d10 = load_diametral(argv[3]);
                if (mode == "dense") {
                    check(argc == 9, "usage: dense16 dense TABLES D10 SHORT_CYCLE PATTERNS LAYOUT OUT AUDIT");
                    const auto i = std::stoi(argv[6]);
                    const bool audit = std::stoi(argv[8]) == 1;
                    switch (std::stoi(argv[4])) {
                        case 3: dense<3>(tables, d10, argv[5], i, argv[7], audit); break;
                        case 4: dense<4>(tables, d10, argv[5], i, argv[7], audit); break;
                        case 5: dense<5>(tables, d10, argv[5], i, argv[7], audit); break;
                        case 6: dense<6>(tables, d10, argv[5], i, argv[7], audit); break;
                        default: check(false, "invalid short cycle");
                    }
                } else if (mode == "local") {
                    check(argc == 8, "usage: dense16 local TABLES D10 D9 SHARD SHARDS OUT");
                    const int shard = std::stoi(argv[5]), shards = std::stoi(argv[6]);
                    check(0 <= shard && shard < shards, "invalid shard");
                    const ShortCuts proof(tables, d10);
                    enumerate_local(argv[4], shard, shards, proof, argv[7]);
                } else {
                    check(false, "unknown mode");
                }
            }
        }
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
