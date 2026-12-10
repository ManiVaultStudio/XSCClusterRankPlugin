#pragma once

#include <algorithm>
#include <cstdint>
#include <numeric>
#include <queue>
#include <random>
#include <utility>
#include <vector>

namespace subsampling {

using Groups = std::vector<std::vector<int>>;

// Start at the lower bounds, then give each seat to the stratum furthest below
// its exact proportional share. With inactive bounds this is largest remainder.
inline std::vector<size_t> allocate(const Groups& groups, size_t population, size_t target,
                                    std::vector<size_t> counts)
{
    // Assign integral shares in bulk when they fit alongside the lower bounds.
    auto floors = counts;
    for (size_t i = 0; i < groups.size(); ++i)
        floors[i] = std::max(counts[i], static_cast<size_t>(static_cast<uint64_t>(groups[i].size()) * target / population));
    if (std::accumulate(floors.begin(), floors.end(), size_t{0}) <= target)
        counts.swap(floors);
    using Entry = std::pair<int64_t, size_t>;
    std::priority_queue<Entry> deficits;
    for (size_t i = 0; i < groups.size(); ++i) {
        if (counts[i] < groups[i].size()) {
            const auto ideal = static_cast<int64_t>(groups[i].size()) * static_cast<int64_t>(target);
            deficits.emplace(ideal - static_cast<int64_t>(population) * static_cast<int64_t>(counts[i]), i);
        }
    }
    for (size_t n = std::accumulate(counts.begin(), counts.end(), size_t{0}); n < target; ++n) {
        auto [deficit, i] = deficits.top();
        deficits.pop();
        if (++counts[i] < groups[i].size())
            deficits.emplace(deficit - static_cast<int64_t>(population), i);
    }
    return counts;
}

inline std::vector<int> sample(Groups groups, const std::vector<int>& secondLabel,
                               size_t secondCount, size_t target, std::mt19937& random,
                               size_t& minimum)
{
    minimum = 0;
    if (groups.empty() || secondLabel.empty() || secondCount == 0 || target > secondLabel.size())
        return {};

    // Treat each observed (primary cluster, secondary cluster) pair as a stratum.
    // Empty pairs cannot be sampled and are omitted; every non-empty pair gets a
    // one-row lower bound before the remaining quota is allocated proportionally.
    Groups strata;
    std::vector<bool> seen(secondLabel.size(), false);
    for (const auto& primaryRows : groups) {
        Groups bySecondary(secondCount);
        for (const int row : primaryRows) {
            if (row < 0 || static_cast<size_t>(row) >= secondLabel.size() || seen[row])
                return {};
            seen[row] = true;
            const int label = secondLabel[row];
            if (label < 0 || static_cast<size_t>(label) >= secondCount)
                return {};
            bySecondary[label].push_back(row);
        }
        for (auto& rows : bySecondary)
            if (!rows.empty())
                strata.push_back(std::move(rows));
    }
    if (std::find(seen.begin(), seen.end(), false) != seen.end())
        return {};

    minimum = strata.size();
    if (target < minimum)
        return {};

    const auto quota = allocate(strata, secondLabel.size(), target,
                                std::vector<size_t>(strata.size(), 1));
    std::vector<int> result;
    result.reserve(target);
    for (size_t i = 0; i < strata.size(); ++i) {
        auto& rows = strata[i];
        std::shuffle(rows.begin(), rows.end(), random);
        result.insert(result.end(), rows.begin(), rows.begin() + quota[i]);
    }
    std::shuffle(result.begin(), result.end(), random);
    return result;
}

} // namespace subsampling
