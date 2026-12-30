#include "round4_search.hpp"

namespace {
std::vector<Move> try_upper(const std::vector<int>& p) {
    if (std::is_sorted(p.begin(), p.end(), [](int a, int b) { return std::abs(a) < std::abs(b); })) {
        std::vector<Move> flips;
        for (unsigned i = 0; i < p.size(); ++i)
            if (p[i] < 0) flips.push_back(for_replay(Cuts{uint8_t(i), uint8_t(i+1), 0}));
        auto other = candidate(p);
        return other.size() < flips.size() ? other : flips;
    }
    return candidate(p);
}

void decide(const Projections& tables, int cap, uint64_t budget, int shard, int shards,
            const std::vector<Instance>& instances) {
    std::map<int, std::unique_ptr<BoundedSearch>> by_n;
    std::cout << "id,n,limit,status,upper,transitions,states,cpu_ms,scenario\n";
    for (int k = shard; k < int(instances.size()); k += shards) {
        const auto& inst = instances[k];
        const int n = inst.p.size();
        auto& search = by_n[n];
        if (!search) search = std::make_unique<BoundedSearch>(tables, n, true);
        const auto began = std::clock();
        auto u = try_upper(inst.p);
        auto status = Result::found;
        uint64_t work = 0, nodes = 0;
        if (int(u.size()) > cap) {
            status = search->run(to_word(inst.p), cap, budget);
            work = search->counts.transitions;
            nodes = search->counts.expanded;
            if (status == Result::found) u = search->path;
        }
        check(verify_sorted(inst.p, u) && (int(u.size()) <= cap) == (status == Result::found),
              "projection scenario fails replay");
        std::cout << inst.id << ',' << n << ',' << cap << ',' << status_name(status) << ','
                  << u.size() << ',' << work << ',' << nodes << ','
                  << 1000.0*(std::clock()-began)/CLOCKS_PER_SEC << ',';
        write_witness(std::cout,u);
        std::cout << std::endl;
    }
}
}

int main(int argc, char** argv) {
    try {
        check(argc == 7, "usage: decide6 TABLES DATA CAP BUDGET SHARD SHARDS");
        const int shard = std::stoi(argv[5]), shards = std::stoi(argv[6]);
        check(shard >= 0 && shard < shards, "invalid shard");
        const Projections tables(argv[1]);
        decide(tables, std::stoi(argv[3]), std::stoull(argv[4]), shard, shards, load(argv[2]));
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 2;
    }
}
