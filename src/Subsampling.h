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

// Start at the lower bounds, then give each seat to the cluster furthest below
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
    // Match each secondary cluster to a representative row in a primary cluster.
    // Alternate between unused and assigned edges to free a slot when necessary.
    Groups candidates(secondCount), assigned(groups.size());
    std::vector<int> primary(secondLabel.size()), representative(secondCount, -1), lastGroup(secondCount, -1);
    for (size_t i = 0; i < groups.size(); ++i) {
        std::shuffle(groups[i].begin(), groups[i].end(), random);
        for (int row : groups[i]) {
            primary[row] = static_cast<int>(i);
            const auto label = secondLabel[row];
            if (lastGroup[label] != static_cast<int>(i)) {
                // One random row per cluster pair suffices for matching.
                candidates[label].push_back(row);
                lastGroup[label] = static_cast<int>(i);
            }
        }
    }
    for (auto& rows : candidates)
        std::shuffle(rows.begin(), rows.end(), random);

    auto match = [&](const std::vector<size_t>& capacity) {
        std::vector<int> reached(groups.size(), -1), via(groups.size());
        for (int root = 0; root < static_cast<int>(secondCount); ++root) {
            if (representative[root] >= 0)
                continue;
            std::vector<int> queue{root};
            for (size_t k = 0; k < queue.size() && representative[root] < 0; ++k) {
                for (int row : candidates[queue[k]]) {
                    int group = primary[row];
                    if (reached[group] == root)
                        continue;
                    reached[group] = root;
                    via[group] = row;
                    if (assigned[group].size() == capacity[group]) {
                        queue.insert(queue.end(), assigned[group].begin(), assigned[group].end());
                        continue;
                    }
                    // Reverse the alternating path, moving one representative per step.
                    for (;;) {
                        const int nextRow = via[group];
                        const int cluster = secondLabel[nextRow];
                        const int oldRow = representative[cluster];
                        assigned[group].push_back(cluster);
                        representative[cluster] = nextRow;
                        if (oldRow < 0)
                            break;
                        group = primary[oldRow];
                        auto& owners = assigned[group];
                        owners.erase(std::find(owners.begin(), owners.end(), cluster));
                    }
                    break;
                }
            }
        }
    };

    std::vector<size_t> lower(groups.size(), 1);
    match(lower);
    // Minimum bipartite edge cover = number of vertices minus maximum matching.
    minimum = groups.size() + std::count(representative.begin(), representative.end(), -1);
    if (target < minimum)
        return {};
    auto quota = allocate(groups, secondLabel.size(), target, lower);
    match(quota);
    for (size_t i = 0; i < secondCount; ++i) {
        if (representative[i] < 0) {
            const int row = candidates[i].front();
            representative[i] = row;
            assigned[primary[row]].push_back(static_cast<int>(i));
        }
    }
    for (size_t i = 0; i < groups.size(); ++i)
        lower[i] = std::max(size_t{1}, assigned[i].size());
    if (!std::equal(lower.begin(), lower.end(), quota.begin(), std::less_equal<size_t>{}))
        quota = allocate(groups, secondLabel.size(), target, lower);

    std::vector<int> result = representative;
    std::vector<bool> used(secondLabel.size(), false);
    for (int row : result)
        used[row] = true;
    for (size_t i = 0; i < groups.size(); ++i) {
        size_t remaining = quota[i] - assigned[i].size();
        for (int row : groups[i]) {
            if (remaining == 0)
                break;
            if (!used[row]) {
                result.push_back(row);
                --remaining;
            }
        }
    }
    std::shuffle(result.begin(), result.end(), random);
    return result;
}

} // namespace subsampling
