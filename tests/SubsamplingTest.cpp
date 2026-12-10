#include "../src/Subsampling.h"

#include <cassert>
#include <set>

int main()
{
    std::mt19937 random(31);
    // Enumerate 3 x 3 incidence graphs with at least one cell per cluster.
    // Each observed pair has one row, so pairwise coverage needs the full sample.
    for (unsigned graph = 1; graph < 512; ++graph) {
        subsampling::Groups primary(3);
        std::vector<int> left, right;
        for (int pair = 0; pair < 9; ++pair) {
            if (graph & (1u << pair)) {
                primary[pair / 3].push_back(static_cast<int>(left.size()));
                left.push_back(pair / 3);
                right.push_back(pair % 3);
            }
        }
        if (std::set<int>(left.begin(), left.end()).size() < 3 ||
            std::set<int>(right.begin(), right.end()).size() < 3)
            continue;
        const size_t n = left.size();
        // Every observed (primary, secondary) pair has exactly one row here, so
        // covering all non-empty pairs requires the complete sample.
        const size_t expectedMinimum = n;
        std::vector<std::set<std::vector<size_t>>> feasible(n + 1);
        for (unsigned mask = 1; mask < (1u << n); ++mask) {
            std::vector<size_t> counts(3);
            unsigned covered = 0;
            size_t total = 0;
            for (size_t i = 0; i < n; ++i) {
                if (mask & (1u << i)) {
                    ++counts[left[i]];
                    ++total;
                    covered |= 1u << right[i];
                }
            }
            if (covered == 7 && *std::min_element(counts.begin(), counts.end()) > 0) {
                feasible[total].insert(counts);
            }
        }
        for (size_t target = 0; target <= n; ++target) {
            size_t minimum;
            auto sample = subsampling::sample(primary, right, 3, target, random, minimum);
            assert(minimum == expectedMinimum);
            if (target < minimum) {
                assert(sample.empty());
                continue;
            }
            assert(sample.size() == target);
            assert(std::set<int>(sample.begin(), sample.end()).size() == target);
            std::vector<size_t> counts(3);
            unsigned covered = 0;
            for (auto row : sample) {
                ++counts.at(left.at(row));
                covered |= 1u << right.at(row);
            }
            assert(covered == 7 && feasible[target].count(counts));
            auto quota = subsampling::allocate(primary, n, target, {1, 1, 1});
            assert(!feasible[target].count(quota) || counts == quota);
        }
    }

    // Ordinary proportional quotas are feasible even with a very small cluster.
    subsampling::Groups groups(2);
    for (int row = 0; row < 100; ++row)
        groups[row >= 90].push_back(row);
    size_t minimum;
    auto rows = subsampling::sample(groups, std::vector<int>(100), 1, 20, random, minimum);
    assert(minimum == 2 && rows.size() == 20);
    assert(std::count_if(rows.begin(), rows.end(), [](int row) { return row >= 90; }) == 2);

    // Pairwise coverage is enforced within each primary cluster, and the fixed
    // total is allocated proportionally after the one-per-pair lower bounds.
    subsampling::Groups crossed(2);
    std::vector<int> secondary(30);
    for (int row = 0; row < 30; ++row) {
        crossed[row >= 10].push_back(row);
        secondary[row] = row < 8 || (row >= 10 && row < 13) ? 0 : 1;
    }
    auto crossedRows = subsampling::sample(crossed, secondary, 2, 12, random, minimum);
    assert(minimum == 4 && crossedRows.size() == 12);
    size_t pairCounts[2][2]{};
    for (const int row : crossedRows)
        ++pairCounts[row >= 10][secondary[row]];
    assert(pairCounts[0][0] == 3 && pairCounts[0][1] == 1);
    assert(pairCounts[1][0] == 1 && pairCounts[1][1] == 7);

    crossedRows = subsampling::sample(crossed, secondary, 2, 3, random, minimum);
    assert(minimum == 4 && crossedRows.empty());
}
