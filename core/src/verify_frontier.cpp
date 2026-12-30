#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <vector>

namespace {

using State = std::array<int, 11>;
using Move = std::array<int, 3>;
using Pool = std::unordered_set<uint64_t>;
constexpr std::array<int, 10> factorial{1,1,2,6,24,120,720,5040,40320,362880};

void require(bool x, const char* message) {
    if (!x) throw std::runtime_error(message);
}

std::vector<Move> moves(int n) {
    std::vector<Move> result;
    for (int a = 0; a < n; ++a) for (int b = a + 1; b <= n; ++b) {
        result.push_back({a,b,-1});
        for (int c = b + 1; c <= n; ++c) result.push_back({a,b,c});
    }
    return result;
}

State neighbor(const State& p, const Move& m) {
    const auto [a,b,c] = m;
    State out = p;
    if (c < 0) {
        for (int i = a; i < b; ++i) out[i] = -p[a + b - 1 - i];
    } else {
        for (int i = a; i < a + c - b; ++i) out[i] = p[b + i - a];
        for (int i = a + c - b; i < c; ++i) out[i] = p[i - (c - b)];
    }
    return out;
}

std::array<int, 12> consecutive(const State& p, int n, int& count) {
    std::array<int, 12> cuts{};
    count = 0;
    int prev = 0;
    for (int i = 0; i <= n; ++i) {
        const int next = i < n ? p[i] : n + 1;
        if (next - prev == 1) cuts[count++] = i;
        prev = next;
    }
    return cuts;
}

bool reduced(const State& p, int n) {
    if (p[0] == 1 || p[n - 1] == n) return false;
    for (int i = 1; i < n; ++i) if (p[i] - p[i-1] == 1) return false;
    return true;
}

State compress(const State& p, int n, int cut) {
    const int value = cut == 0 ? 1 : std::abs(p[cut - 1]);
    const int index = cut < n ? cut : n - 1;
    const int removed_value = std::abs(p[index]);
    require(value >= 1 && removed_value >= 1, "invalid contraction");
    State q{};
    int j = 0;
    for (int i = 0; i < n; ++i) {
        if (i == index) continue;
        const int a = std::abs(p[i]), b = a - (a > removed_value);
        q[j++] = p[i] > 0 ? b : -b;
    }
    return q;
}

State include(const State& p, int n, int v) {
    int begin = 0;
    State result{};
    if (v == 0) result[begin++] = 1;
    for (int i = 0; i < n; ++i) {
        const int a = std::abs(p[i]), s = p[i] < 0 ? -1 : 1;
        if (a == v) {
            result[begin++] = s * (v + (s < 0));
            result[begin++] = s * (v + (s > 0));
        } else {
            result[begin++] = s * (a + (a > v));
        }
    }
    if (v == n + 1) result[begin++] = n + 1;
    require(begin == n + 1, "invalid extension");
    return result;
}

uint64_t pack(const State& p, int n) {
    uint64_t value = 0;
    for (int i = 0; i < n; ++i) value = (value << 5) | uint64_t(p[i] + 16);
    return value;
}

Pool load_scenarios(const std::string& path) {
    std::ifstream input(path);
    require(bool(input), "missing size-ten sorting scenarios");
    Pool certified;
    for (std::string line; std::getline(input, line);) {
        const auto tab = line.find('\t');
        require(tab != std::string::npos, "expected a tab before the scenario");
        std::istringstream word(line.substr(0, tab));
        State p{};
        unsigned seen = 0;
        for (int i = 0; i < 10; ++i) {
            require(bool(word >> p[i]) && p[i] >= -10 && p[i] <= 10 && p[i] != 0,
                    "invalid marker in a size-ten scenario");
            seen |= 1u << (std::abs(p[i]) - 1);
        }
        std::string extra;
        require(seen == 1023 && !(word >> extra) && reduced(p, 10),
                "invalid initial word in a size-ten scenario");
        const auto key = pack(p, 10);
        std::istringstream scenario(line.substr(tab + 1));
        int length = 0;
        for (std::string token; std::getline(scenario, token, ';');) {
            std::istringstream move(token);
            char kind, colon;
            int a, b, c = -1;
            require(bool(move >> kind >> a >> colon >> b) && colon == ':'
                    && (kind == 'R' || kind == 'T') && 0 <= a && a < b && b <= 10,
                    "invalid move in a size-ten scenario");
            if (kind == 'T') {
                require(bool(move >> colon >> c) && colon == ':' && b < c && c <= 10,
                        "invalid transposition in a size-ten scenario");
            }
            require(move.peek() == EOF, "extra text after a move");
            p = neighbor(p, {a, b, c});
            ++length;
        }
        require(length > 0 && length <= 7, "scenario exceeds the size-ten horizon");
        for (int i = 0; i < 10; ++i)
            require(p[i] == i + 1, "size-ten scenario did not sort its word");
        require(certified.insert(key).second, "duplicate word in the size-ten scenarios");
    }
    require(certified.size() == 33, "unexpected size-ten scenario count");
    return certified;
}

Pool load_pool(const std::string& file, std::vector<State>& states) {
    std::ifstream input(file);
    require(bool(input), "missing size-ten candidate list");
    Pool pool;
    for (std::string name, signature; input >> name >> signature;) {
        State p{}, inv{}, mir{}, invmir{};
        for (int j = 0; j < 10; ++j) require(bool(input >> p[j]), "invalid row");
        for (int j = 0; j < 10; ++j)
            inv[std::abs(p[j])-1] = (p[j] < 0 ? -1 : 1) * (j+1);
        for (int j = 0; j < 10; ++j) {
            const auto mirror = [](int a) { return (a < 0 ? -1 : 1) * (11-std::abs(a)); };
            mir[j] = mirror(p[9-j]);
            invmir[j] = mirror(inv[9-j]);
        }
        for (const auto& q : {p, inv, mir, invmir})
            if (pool.insert(pack(q, 10)).second) states.push_back(q);
    }
    return pool;
}

uint32_t index9(const State& p) {
    uint32_t rank = 0, signs = 0, allowed = 511;
    for (int j = 0; j < 9; ++j) {
        const uint32_t bit = 1u << (std::abs(p[j]) - 1);
        rank += factorial[8-j] * std::popcount(allowed & (bit-1));
        allowed ^= bit;
        signs |= uint32_t(p[j] < 0) << j;
    }
    return 512 * rank + signs;
}

std::vector<State> seeds9(const std::vector<uint8_t>& table) {
    std::vector<State> result;
    State q{};
    std::iota(q.begin(), q.begin()+9, 1);
    for (uint32_t rank = 0; rank < 362880; ++rank,
         std::next_permutation(q.begin(), q.begin()+9)) {
        for (uint32_t s = 0; s < 512; ++s) {
            const auto d = table[512*rank+s];
            require(d <= 7, "invalid size-nine distance");
            if (d != 7) continue;
            State p = q;
            for (int i = 0; i < 9; ++i) if ((s >> i) & 1) p[i] = -p[i];
            require(index9(p) == 512*rank+s && reduced(p, 9), "inconsistent seed");
            result.push_back(p);
        }
    }
    return result;
}

struct Totals { uint64_t seeds = 0, generated = 0, queried = 0, violations = 0; };

template <class Covered>
Totals verify(const std::vector<State>& seeds, int n, int shard, int shards, const Covered& covered) {
    Totals result;
    const auto steps = moves(n);
    for (std::size_t i = shard; i < seeds.size(); i += shards) {
        ++result.seeds;
        for (int v = 0; v <= n; ++v) {
            const auto q = include(seeds[i], n-1, v);
            int adj;
            const auto cuts = consecutive(q, n, adj);
            require(adj == 1, "expanded seed must have exactly one adjacency");
            const int cut = cuts[0];
            for (const auto& m : steps) {
                if (std::find(m.begin(), m.end(), cut) == m.end()) continue;
                ++result.generated;
                const auto p = neighbor(q,m);
                if (!reduced(p,n)) continue;
                ++result.queried;
                result.violations += !covered(p,steps);
            }
        }
    }
    return result;
}

} // namespace

int main(int argc, char** argv) {
    try {
        require(argc == 6 || argc == 7,
                "usage: verify_frontier DIST9 SEEDS N SHARD SHARDS [SIZE10_SCENARIOS]");
        std::vector<State> pool;
        const auto keys = load_pool(argv[2], pool);
        const int n = std::stoi(argv[3]), shard = std::stoi(argv[4]), shards = std::stoi(argv[5]);
        require((n == 10 || n == 11) && 0 <= shard && shard < shards, "invalid shard");
        require((n == 10) == (argc == 7), "size ten requires a file of sorting scenarios");
        Totals result;
        uint64_t scenario_hits = 0;
        if (n == 10) {
            const auto scenarios = load_scenarios(argv[6]);
            std::ifstream file(argv[1], std::ios::binary);
            std::vector<uint8_t> table(185794560);
            require(bool(file.read(reinterpret_cast<char*>(table.data()), table.size())) &&
                    file.peek() == EOF, "invalid size-nine BFS table");
            auto states = seeds9(table);
            require(states.size() == 51189, "bad seed count");
            result = verify(states, n, shard, shards, [&](const State& p, const auto& steps) {
                if (keys.contains(pack(p,n))) return true;
                for (const auto& step : steps) {
                    auto q = neighbor(p,step);
                    int a = 0;
                    auto cuts = consecutive(q,n,a);
                    if (a >= 2 || (a == 1 && table[index9(compress(q,n,cuts[0]))] <= 6)) return true;
                }
                if (!scenarios.contains(pack(p,n))) return false;
                ++scenario_hits;
                return true;
            });
        } else {
            result = verify(pool, n, shard, shards, [&](const State& p, const auto& steps) {
                for (const auto& step : steps) {
                    auto q = neighbor(p,step);
                    int a = 0;
                    auto cuts = consecutive(q,n,a);
                    if (a >= 2 || (a == 1 && !keys.contains(pack(compress(q,n,cuts[0]),10)))) return true;
                }
                return false;
            });
        }
        std::cout << n << ',' << shard << ',' << result.seeds << ',' << result.generated << ','
                  << result.queried << ',' << result.violations;
        if (n == 10) std::cout << ',' << scenario_hits;
        std::cout << '\n';
        require(!result.violations,"the proposed certificate does not cover all descendants");
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 2;
    }
}
