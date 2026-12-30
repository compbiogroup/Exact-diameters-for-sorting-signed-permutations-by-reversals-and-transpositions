// Independent upper-bound replay from the complete size-twelve catalogue.
#include "round4_search.hpp"
#include "orbit6.hpp"

namespace {
constexpr int target_size = 13;
constexpr int source_size = target_size - 1;
constexpr uint32_t all_cuts = (1u << (target_size + 1)) - 1;

Key orbit_key(const Word& word, int size) {
    const Order order(word.data(), size);
    const Word inverse = inverse_word(order);
    return std::min(cyclic_core_key(Graph(order)),
                    cyclic_core_key(Graph(Order(inverse.data(), size))));
}

Word expand_one(const Word& seed, int adjacency_value) {
    std::array<int, target_size + 1> start{}, end{};
    int rank = 0;
    for (int value = 0; value <= target_size; ++value) {
        if (value == adjacency_value) continue;
        end[rank++] = value;
        start[rank] = value + 1;
    }
    Word enlarged{};
    int length = 0;
    for (int value = 1; value <= end[0]; ++value) enlarged[length++] = value;
    for (int i = 0; i < source_size; ++i) {
        const int label = seed[i];
        if (label > 0) {
            for (int value = start[label]; value <= end[label]; ++value)
                enlarged[length++] = value;
        } else {
            for (int value = end[-label]; value >= start[-label]; --value)
                enlarged[length++] = -value;
        }
    }
    for (int value = start[rank]; value <= target_size; ++value)
        enlarged[length++] = value;
    check(length == target_size, "wrong expanded size");
    return enlarged;
}

std::set<Key> keys_for(const std::vector<Instance>& seeds) {
    std::set<Key> keys;
    for (const auto& seed : seeds) {
        check(seed.p.size() == source_size, "wrong catalogue word size");
        const auto word = to_word(seed.p);
        check(!adjacency_mask(word, source_size), "nonreduced catalogue word");
        check(keys.insert(orbit_key(word, source_size)).second,
              "duplicate orbit in catalogue");
    }
    check(keys.size() == 1420, "unexpected catalogue count");
    return keys;
}

void generate(const std::vector<Instance>& seeds, const std::string& output_name) {
    keys_for(seeds);
    const auto steps = generators(all_cuts);
    std::vector<std::pair<Key, Word>> candidates;
    candidates.reserve(seeds.size() * 2 * (target_size + 1) * 91);
    uint64_t applications = 0;
    for (const auto& instance : seeds) {
        const auto word = to_word(instance.p);
        const auto inverse = inverse_word(Order(word.data(), source_size));
        for (const auto& seed : {word, inverse}) {
            for (int value = 0; value <= target_size; ++value) {
                const auto expanded = expand_one(seed, value);
                const uint32_t shared = adjacency_mask(expanded, target_size);
                check(std::has_single_bit(shared), "expansion should have one adjacency");
                for (const auto& step : steps) {
                    if (!(changed_cuts(step) & shared)) continue;
                    ++applications;
                    auto state = expanded;
                    apply(state, step);
                    if (!adjacency_mask(state, target_size))
                        candidates.emplace_back(orbit_key(state, target_size), state);
                }
            }
        }
    }
    std::sort(candidates.begin(), candidates.end());
    const auto end = std::unique(candidates.begin(), candidates.end(),
                                 [](const auto& a, const auto& b) { return a.first == b.first; });
    const auto classes = std::distance(candidates.begin(), end);
    check(classes == 2045771, "unexpected number of size-thirteen classes");
    std::ofstream out(output_name, std::ios::binary);
    check(bool(out), "cannot open the candidate output");
    for (auto it = candidates.begin(); it != end; ++it)
        out.write(reinterpret_cast<const char*>(it->second.data()), target_size);
    check(bool(out), "cannot write the candidate words");
    std::cout << "applications,reduced_occurrences,classes\n"
              << applications << ',' << candidates.size() << ',' << classes << '\n';
}

bool one_move(const Word& word, const std::set<Key>& catalogue) {
    for (const auto& step : generators(all_cuts)) {
        auto next = word;
        apply(next, step);
        const uint32_t shared = adjacency_mask(next, target_size);
        if (!shared) continue;
        if (std::popcount(shared) >= 2) return true;
        int size = 0;
        auto core = reduced_word(Order(next.data(), target_size), all_cuts ^ shared, size);
        check(size == source_size, "wrong contraction size");
        if (!catalogue.contains(orbit_key(core, size))) return true;
    }
    return false;
}

void certify(const std::set<Key>& catalogue, const std::string& input_name,
             int shard, int shards) {
    check(shards > 0 && shard >= 0 && shard < shards, "invalid shard");
    std::ifstream input(input_name, std::ios::binary | std::ios::ate);
    check(input.good() && input.tellg() == 2045771LL * target_size, "invalid candidate file");
    input.seekg(0);
    uint64_t by_cycle = 0, by_one = 0;
    for (int index = 0; index < 2045771; ++index) {
        Word word{};
        check(bool(input.read(reinterpret_cast<char*>(word.data()), target_size)), "truncated candidate file");
        if (index % shards != shard) continue;
        if (Graph(Order(word.data(), target_size)).c >= 5) {
            ++by_cycle;
            continue;
        }
        if (!one_move(word, catalogue)) {
            std::cerr << "Uncertified candidate " << index << ':';
            for (int i = 0; i < target_size; ++i) std::cerr << ' ' << int(word[i]);
            std::cerr << '\n';
            throw std::runtime_error("the size-thirteen upper bound was not certified");
        }
        ++by_one;
    }
    std::cout << "shard,by_cycle,by_one\n"
              << shard << ',' << by_cycle << ',' << by_one << '\n';
}
} // namespace

int main(int argc, char** argv) {
    try {
        check(argc >= 2, "usage: catalogue_cut generate CATALOGUE OUTPUT | certify CATALOGUE INPUT SHARD SHARDS");
        const std::string_view command = argv[1];
        if (command == "generate" && argc == 4) {
            generate(load(argv[2]), argv[3]);
        } else if (command == "certify" && argc == 6) {
            certify(keys_for(load(argv[2])), argv[3], std::stoi(argv[4]), std::stoi(argv[5]));
        } else {
            throw std::runtime_error("invalid catalogue_cut arguments");
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 2;
    }
}
