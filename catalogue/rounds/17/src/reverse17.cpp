#include "common16.hpp"

namespace {

const Signature triangle_target{3, 3, 3, 4};
const Signature two35_target{2, 3, 3, 5};
const Signature two44_target{2, 3, 4, 4};
const Signature seed234{3, 3, 4};

using Routes = std::map<Signature, int>;
const std::map<Signature, Routes> four_cut_routes{
    {two35_target, {{{2, 3, 5}, 2}, {seed234, 4}}},
    {two44_target, {{{2, 4, 4}, 2}, {seed234, 3}}},
};

OrbitSet seeds(const std::string& input, int n, const Signature& sig) {
    OrbitSet answer;
    for (const auto& row : load(input)) {
        check(row.p.size() == size_t(n), "incorrect seed size");
        const Word p = to_word(row.p);
        if (sorted_lengths(Graph(Order(p.data(), n))) == sig)
            answer.try_emplace(dihedral_key(p, n), p);
    }
    return answer;
}

std::string label(const Signature& sig) {
    std::ostringstream out;
    print_signature(out, sig);
    return out.str();
}

struct Ledger {
    const Signature& target;
    uint64_t selected = 0, expanded = 0, generated = 0;
    Collector12 collector;

    Ledger(const ShortCuts& proof, const Signature& target)
        : target(target), collector(proof) {}

    void consider(const Word& p) {
        check(sorted_lengths(Graph(Order(p.data(), 12))) == target, "wrong predecessor signature");
        ++generated;
        collector.consider(p);
    }

    void report(std::string_view route, const Signature& core, int shard) const {
        std::cout << route << ',' << label(core) << ',' << shard << ',' << selected << ','
                  << expanded << ',' << generated;
        for (const auto count : collector.counts) std::cout << ',' << count;
        std::cout << ',' << collector.survivors.size() << '\n';
    }
};

void from9(const ShortCuts& proof, const Signature& target, const std::string& input,
           int shard, int shards, const std::string& out) {
    const auto expansions = masks_with_three(full12);
    OrbitSet unresolved;
    const bool triangle = target == triangle_target;
    const Routes routes = triangle ? Routes{{seed234, 0}} : four_cut_routes.at(target);
    for (const auto& [sig, length] : routes) {
        Ledger record(proof, target);
        const auto roots = seeds(input, 9, sig);
        size_t index = 0;
        for (const auto& [key, seed] : roots) {
            if (index++ % shards != size_t(shard)) continue;
            ++record.selected;
            for (const auto mask : expansions) {
                const auto q = expand(seed, 12, mask);
                const Graph g(Order(q.data(), 12));
                const auto cuts = positions(full12 ^ g.breakpoint_mask);
                check(cuts.size() == 3, "expected three expanded adjacencies");
                ++record.expanded;
                if (triangle) {
                    for (const std::array<int, 2> order : {std::array{-1, -2}, std::array{-2, 1}, std::array{2, -1}})
                        record.consider(inverse_triangle_order(q, cuts, order));
                } else {
                    for (const int cut : positions(g.breakpoint_mask)) {
                        if (g.length[g.cycle[cut]] != length) continue;
                        std::array<int, 4> all{cuts[0], cuts[1], cuts[2], cut};
                        std::sort(all.begin(), all.end());
                        for (const auto& order : inverse_block_orders) record.consider(reorder(q, all, order));
                    }
                }
            }
        }
        record.report(triangle ? "triangle" : "four_cuts", sig, shard);
        unresolved.merge(record.collector.survivors);
    }
    write_words(out, unresolved, 12, "r9_" + std::to_string(shard) + "_", label(target));
}

void from10(Ledger& record, const std::string& input, int shard, int shards, const std::string& out) {
    const Signature core{3, 3, 5};
    const auto roots = seeds(input, 10, core);
    size_t index = 0;
    for (const auto& [key, seed] : roots) {
        if (index++ % shards != size_t(shard)) continue;
        ++record.selected;
        for (int a = 0; a < 13; ++a) {
            for (int b = a + 1; b < 13; ++b) {
                auto p = expand(seed, 12, (1u << a) | (1u << b));
                const auto cuts = positions(adjacency_mask(p, 12));
                check(cuts.size() == 2, "expected two expanded adjacencies");
                ++record.expanded;
                const Cuts move{uint8_t(cuts[0]), uint8_t(cuts[1]), 0};
                apply(p, move);
                record.consider(p);
            }
        }
    }
    record.report("reversal", core, shard);
    write_words(out, record.collector.survivors, 12, "r10_" + std::to_string(shard) + "_", label(record.target));
}

}  // namespace

int main(int argc, char** argv) {
    try {
        check(argc == 8, "usage: reverse17 TABLES D10 D9 ROUTE SHARD SHARDS OUT");
        const Projections tables(argv[1]);
        const auto d10 = load_diametral(argv[2]);
        const ShortCuts shortcuts(tables, d10);
        const std::string_view route(argv[4]);
        const int shard = std::stoi(argv[5]), shards = std::stoi(argv[6]);
        check(0 <= shard && shard < shards, "invalid shard");
        std::cout << "route,core,shard,seeds,expanded,generated,unresolved,one,two,generic,distinct_unresolved\n";
        if (route == "reversal") {
            Ledger record(shortcuts, two35_target);
            from10(record, argv[2], shard, shards, argv[7]);
        } else if (route == "2-3-3-5" || route == "2-3-4-4" || route == "3-3-3-4") {
            const auto& target = route == "2-3-3-5" ? two35_target :
                                 route == "2-3-4-4" ? two44_target : triangle_target;
            from9(shortcuts, target, argv[3], shard, shards, argv[7]);
        } else {
            throw std::runtime_error("invalid reverse route");
        }
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
