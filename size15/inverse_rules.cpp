// Tests on small sizes that seed representatives suffice for the inverse rules
// Q1, Q3, Q4 and Q5 of Appendix B. For every reduced permutation of the given
// sizes, the program computes the dihedral orbits that a rule recovers and
// compares the sets obtained from the members of each dihedral orbit.
// With one block order of Q3 or Q4 omitted, the test is a negative control.
#include <map>
#include <numeric>
#include <set>

#include "signed_permutations.hpp"

using OrbitSet = std::set<Key>;

OrbitSet recover(const Permutation& seed, int rule, int omitted) {
    OrbitSet found;
    const int inserted = rule == 1 || rule == 5 ? 2 : 3;
    const int cuts = seed.size + inserted + 1;
    const auto keep = [&](const Permutation& p) {
        if (!adjacencies(graph(p))) found.insert(orbit_key(p, false));
    };
    for (uint32_t mask = 0; mask < 1u << cuts; ++mask) {
        if (std::popcount(mask) != inserted) continue;
        const Permutation q = expand(seed, mask);
        const Graph g = graph(q);
        std::vector<int> marked, others;
        for (int c = 0; c < cuts; ++c) (g.adjacency(c) ? marked : others).push_back(c);
        const auto with = [&](int c) {
            auto chosen = marked;
            chosen.push_back(c);
            std::sort(chosen.begin(), chosen.end());
            return chosen;
        };
        if (rule == 1) {
            keep(apply_move(q, {marked[0], marked[1], -1}));
        } else if (rule == 5) {
            for (int c : others) {
                const auto t = with(c);
                keep(apply_move(q, {t[0], t[1], t[2]}));
            }
        } else if (rule == 4) {
            for (int o = 0; o < 3; ++o)
                if (o != omitted) keep(rearrange(q, marked, orders_q4[o]));
        } else {
            for (int c : others)
                for (int o = 0; o < 3; ++o)
                    if (o != omitted) keep(rearrange(q, with(c), orders_q3[o]));
        }
    }
    return found;
}

int main(int argc, char** argv) {
    const int largest = argc > 1 ? std::atoi(argv[1]) : 5;
    std::cout << "size,permutations,orbits,rule,omitted_order,recovered,differing_orbits\n";
    for (int n = 1; n <= largest; ++n) {
        std::map<Key, std::vector<Permutation>> orbits;
        std::size_t permutations = 0;
        std::vector<int> values(n);
        std::iota(values.begin(), values.end(), 1);
        do {
            for (int signs = 0; signs < 1 << n; ++signs) {
                Permutation p;
                p.size = n;
                for (int i = 0; i < n; ++i)
                    p.entry[i + 1] = signs >> i & 1 ? -values[i] : values[i];
                if (adjacencies(graph(p))) continue;
                ++permutations;
                orbits[orbit_key(p, false)].push_back(p);
            }
        } while (std::next_permutation(values.begin(), values.end()));

        for (int rule : {1, 3, 4, 5}) {
            const int controls = rule == 3 || rule == 4 ? 3 : 0;
            for (int omitted = -1; omitted < controls; ++omitted) {
                std::size_t recovered = 0, differing = 0;
                for (const auto& [name, members] : orbits) {
                    const OrbitSet reference = recover(members[0], rule, omitted);
                    recovered += reference.size();
                    differing += std::any_of(
                        members.begin() + 1, members.end(),
                        [&](const auto& p) { return recover(p, rule, omitted) != reference; });
                }
                std::cout << n << ',' << permutations << ',' << orbits.size() << ",Q" << rule << ','
                          << (omitted < 0 ? "none" : std::to_string(omitted + 1)) << ','
                          << recovered << ',' << differing << std::endl;
            }
        }
    }
}
