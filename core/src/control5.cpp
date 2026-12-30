#include "round4_search.hpp"

#define GRAY_EMBEDDED
#include "gray_enumerate.cpp"
#undef GRAY_EMBEDDED

namespace {
constexpr int n = 13;

// If several dihedral images put the least edge at vertex zero, use the
// smaller possible mate of vertex one. The first edge and the other
// edge of its anchored cut determine whether this alternative is smaller.
void prohibit_smaller_second(gray::Filter& filter, int v, int w) {
    for (int a = 0; a < gray::ends; ++a) {
        const int sign = a % 2 ? -1 : 1;
        const auto inverse_image = [&](int x) {
            return (gray::ends + a + sign * x) % gray::ends;
        };
        const int b = inverse_image(v), s = a ^ 1;
        if (b == s) continue;
        for (int x = 2; x < w; ++x) {
            const int t = inverse_image(x);
            if (t != a && t != b) filter.add({gray::edge(a,b), gray::edge(s,t)});
        }
    }
}

class VerifyControl {
    const Projections& db;
    const Diametral& f;
    BoundedSearch exact;
    uint64_t digest = 14695981039346656037ull;

    void hash(unsigned value) {
        digest ^= value;
        digest *= 1099511628211ull;
    }
    void write_witness_line(const char* reason, const std::vector<int>& values, const std::vector<Move>& path) const {
        std::cerr << reason;
        for (const int v : values) std::cerr << ' ' << v;
        std::cerr << ' ';
        for (const auto& m : path) {
            if (m.type) std::cerr << 'T' << m.i << ':' << m.j << ':' << m.k << ';';
            else std::cerr << 'R' << m.i << ':' << m.j + 1 << ';';
        }
        std::cerr << '\n';
    }

public:
    std::array<std::array<uint64_t, 10>, 14> profiles{};
    uint64_t certified = 0, full = 0, work = 0;
    std::string open;

    VerifyControl(const Projections& tables, const Diametral& diameter)
        : db(tables), f(diameter), exact(tables, n, true) {}

    bool certify(const std::array<int, n>& array) {
        Word p{};
        std::copy(array.begin(), array.end(), p.begin());
        const Order initial(p.data(), n);
        for (const auto v : array) hash(v + n);
        for (const auto [depth, positive, cap] : {
                std::tuple{3, true, uint64_t(50000)}, {3, false, uint64_t(1500000)},
                {4, true, uint64_t(100000)}, {4, false, uint64_t(1500000)}}) {
            ShortCertificate search(db, f, n, depth, 9, cap, positive);
            const auto answer = search.run(p);
            work += search.transitions;
            if (answer != Result::found) continue;
            auto q = p;
            for (const auto m : search.path) {
                const Cuts cuts{uint8_t(m.i), uint8_t(m.type ? m.j : m.j + 1),
                                m.type ? uint8_t(m.k) : uint8_t(0)};
                apply(q, cuts);
                for (int j : cuts) hash(j);
            }
            const auto shared = adjacency_mask(q, n);
            const int adj = std::popcount(shared);
            check(n - adj <= 9, "certificate omitted an exact suffix");
            const auto tail = db.bound(Order(q.data(), n), ((1u << (n + 1)) - 1) ^ shared, 9);
            check(search.path.size() + tail <= 9, "short certificate failed literal verification");
            ++profiles[adj][tail];
            ++certified;
            return true;
        }
        const std::vector<int> values(initial.begin(), initial.end());
        auto witness = candidate(values);
        if (witness.size() > 9) {
            const auto status = exact.run(p, 9, 100'000'000);
            work += exact.counts.transitions;
            if (status != Result::found) {
                open = status_name(status);
                write_witness_line(open.c_str(), values, witness);
                return false;
            }
            witness = exact.path;
        }
        check(verify_sorted(values, witness), "full certificate failed replay");
        for (const auto m : witness) {
            hash(m.i);
            hash(m.j);
            hash(m.k);
            hash(m.type);
        }
        ++certified;
        ++full;
        return true;
    }

    uint64_t hash() const { return digest; }
};
}

int main(int argc, char** argv) {
    try {
        check(argc == 8 || ((argc == 9 || argc == 10) && std::string_view(argv[8]) == "rotate"),
              "usage: control5 TABLES DIAMETRALS CLAUSES SIGNATURE END NODE_CAP MODEL_CAP [rotate [SECOND]]");
        const int v = std::stoi(argv[5]);
        const int w = argc == 10 ? std::stoi(argv[9]) : 0;
        check(v >= 2 && v <= 26, "invalid mate of the first sentinel");
        check(!w || (w >= 2 && w <= 27 && w != v), "invalid second mate");
        const auto signature = gray::parse_signature(argv[4]);
        const Projections tables(argv[1]);
        const auto diameter = load_diametral(argv[2]);
        const gray::Filter filter = [&]() {
            gray::Filter value;
            value.load(argv[3]);
            if (w) prohibit_smaller_second(value, v, w);
            return value;
        }();
        VerifyControl collector(tables, diameter);
        gray::Search enumeration(filter, std::stoull(argv[6]), std::stoull(argv[7]), false,
                                 [&collector](const auto& p) { return collector.certify(p); });
        const auto start = Clock::now();
        const auto fixed = w ? std::vector{0, v, 1, w} : std::vector{0, v};
        const bool complete = enumeration.run(signature, fixed, argc >= 9 ? v : 0);
        const auto seconds = std::chrono::duration<double>(Clock::now() - start).count();
        std::cout << "{\"signature\":\"" << argv[4] << "\",\"anchor\":" << v
                  << ",\"status\":\"" << (complete ? "complete" : collector.open.empty() ? "budget" : collector.open)
                  << "\",\"rotation_filter\":" << (argc >= 9 ? "true" : "false")
                  << ",\"second\":" << w
                  << ",\"nodes\":" << enumeration.nodes << ",\"models\":" << enumeration.models
                  << ",\"certified\":" << collector.certified << ",\"full\":" << collector.full
                  << ",\"prefix_work\":" << collector.work << ",\"seconds\":" << seconds
                  << ",\"digest\":\"" << std::hex << collector.hash() << std::dec << "\",\"profiles\":{";
        bool first = true;
        for (unsigned a = 0; a < collector.profiles.size(); ++a)
            for (unsigned d = 0; d < collector.profiles[a].size(); ++d)
                if (collector.profiles[a][d]) {
                    std::cout << (first ? "" : ",") << "\"" << a << "/" << d << "\":" << collector.profiles[a][d];
                    first = false;
                }
        std::cout << "}}\n";
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 2;
    }
}
