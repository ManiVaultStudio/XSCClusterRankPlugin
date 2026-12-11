#pragma once

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cctype>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <vector>

#include <PointData/storage/interface/PointDataAccess.h>
#include <biovault_bfloat16/biovault_bfloat16.h>
#include "lib/JSONnlohmann/json.hpp"

namespace xsc::detail
{
/** Parses the numeric-label Newick format emitted by the clustering helper into a safe JSON tree. */
inline nlohmann::json parseNumericNewickTree(const std::string& newick, const std::vector<std::string>& leafNames)
{
    std::size_t position = 0;
    const auto skipWhitespace = [&]() {
        while (position < newick.size() && std::isspace(static_cast<unsigned char>(newick[position])))
            ++position;
    };

    std::function<nlohmann::json()> parseNode;
    parseNode = [&]() -> nlohmann::json {
        skipWhitespace();
        if (position < newick.size() && newick[position] == '(') {
            ++position;
            nlohmann::json children = nlohmann::json::array();
            children.push_back(parseNode());
            skipWhitespace();
            while (position < newick.size() && newick[position] == ',') {
                ++position;
                children.push_back(parseNode());
                skipWhitespace();
            }
            if (position >= newick.size() || newick[position] != ')')
                throw std::invalid_argument("Malformed Newick tree: missing closing parenthesis");
            ++position;
            return nlohmann::json{
                { "children", std::move(children) },
                { "id", 1 },
                { "score", 1 },
                { "branchLength", 1.0 },
                { "width", 1 }
            };
        }

        const auto labelStart = position;
        while (position < newick.size() && std::isdigit(static_cast<unsigned char>(newick[position])))
            ++position;
        if (labelStart == position)
            throw std::invalid_argument("Malformed Newick tree: expected a numeric leaf label");

        std::size_t label = 0;
        const auto conversion = std::from_chars(newick.data() + labelStart, newick.data() + position, label);
        if (conversion.ec != std::errc{} || conversion.ptr != newick.data() + position || label == 0 || label > leafNames.size())
            throw std::out_of_range("Newick leaf label does not match the provided leaf names");

        return nlohmann::json{
            { "color", "#000000" },
            { "hastrait", true },
            { "iscollapsed", false },
            { "branchLength", 1.0 },
            { "mean", 0.0 },
            { "name", leafNames[label - 1] }
        };
    };

    auto tree = parseNode();
    skipWhitespace();
    if (position < newick.size() && newick[position] == ';') {
        ++position;
        skipWhitespace();
    }
    if (position != newick.size())
        throw std::invalid_argument("Malformed Newick tree: unexpected trailing data");
    return tree;
}

/** Builds the upper-triangle absolute-distance matrix in clustering-library order. */
inline std::vector<double> condensedAbsoluteDistanceMatrix(const std::vector<float>& values)
{
    for (const float value : values) {
        if (!std::isfinite(value))
            throw std::domain_error("Cannot cluster non-finite values");
    }

    const auto count = values.size();
    if (count < 2)
        return {};
    const auto smallerFactor = count % 2 == 0 ? count / 2 : count;
    const auto largerFactor = count % 2 == 0 ? count - 1 : (count - 1) / 2;
    if (largerFactor != 0 && smallerFactor > std::vector<double>().max_size() / largerFactor)
        throw std::length_error("Condensed distance matrix size exceeds vector capacity");
    const auto pairCount = smallerFactor * largerFactor;
    std::vector<double> distances(pairCount);

    std::size_t outputIndex = 0;
    for (std::size_t left = 0; left < count; ++left) {
        for (std::size_t right = left + 1; right < count; ++right)
            distances[outputIndex++] = std::abs(static_cast<double>(values[left]) - static_cast<double>(values[right]));
    }
    return distances;
}

/** Allocates an exact, stable rounded sample count across hierarchy clusters. */
inline std::vector<std::size_t> stratifiedSampleCounts(const std::vector<std::size_t>& clusterSizes, const double percentage)
{
    if (!std::isfinite(percentage) || percentage <= 0.0 || percentage > 100.0)
        throw std::invalid_argument("Subsampling percentage must be in (0, 100]");

    std::size_t totalPoints = 0;
    for (const auto size : clusterSizes) {
        if (size > std::numeric_limits<std::size_t>::max() - totalPoints)
            throw std::overflow_error("Total hierarchy cluster size overflows size_t");
        totalPoints += size;
    }

    std::vector<std::size_t> counts(clusterSizes.size(), 0);
    if (totalPoints == 0)
        return counts;

    const auto exactTotal = static_cast<long double>(totalPoints) * static_cast<long double>(percentage) / 100.0L;
    const auto roundedTotal = std::max<std::size_t>(1, static_cast<std::size_t>(std::floor(exactTotal)));
    const auto targetTotal = std::min(totalPoints, roundedTotal);
    std::vector<std::pair<long double, std::size_t>> fractionalParts;
    fractionalParts.reserve(clusterSizes.size());
    std::size_t assigned = 0;

    for (std::size_t index = 0; index < clusterSizes.size(); ++index) {
        const auto exactCount = static_cast<long double>(clusterSizes[index]) * static_cast<long double>(percentage) / 100.0L;
        counts[index] = static_cast<std::size_t>(std::floor(exactCount));
        assigned += counts[index];
        fractionalParts.emplace_back(exactCount - static_cast<long double>(counts[index]), index);
    }

    std::stable_sort(fractionalParts.begin(), fractionalParts.end(), [](const auto& lhs, const auto& rhs) {
        return lhs.first > rhs.first;
    });
    for (std::size_t remaining = targetTotal - assigned, rank = 0; remaining > 0 && rank < fractionalParts.size(); ++rank) {
        const auto cluster = fractionalParts[rank].second;
        if (counts[cluster] < clusterSizes[cluster]) {
            ++counts[cluster];
            --remaining;
        }
    }

    return counts;
}

template<typename Value>
float readPointAccessValueAs(const PointDataAccessView& view, const char* bytes)
{
    if (view.elementSizeBytes != sizeof(Value))
        throw std::runtime_error("Point-data access view has an inconsistent element size");
    Value value;
    std::memcpy(&value, bytes, sizeof(value));
    return static_cast<float>(value);
}

/** Decodes one supported point-data value from a streamed access view. */
inline float readPointAccessValue(const PointDataAccessView& view, const std::uint64_t row, const std::uint64_t column = 0)
{
    if (row >= view.rows || column >= view.columns || !view.data)
        throw std::out_of_range("Point-data access view coordinate is out of bounds");
    const auto* bytes = view.rowData(row) + column * view.elementSizeBytes;
    switch (view.elementTypeIndex) {
    case 0: return readPointAccessValueAs<float>(view, bytes);
    case 1: return readPointAccessValueAs<biovault::bfloat16_t>(view, bytes);
    case 2: return readPointAccessValueAs<std::int32_t>(view, bytes);
    case 3: return readPointAccessValueAs<std::uint32_t>(view, bytes);
    case 4: return readPointAccessValueAs<std::int16_t>(view, bytes);
    case 5: return readPointAccessValueAs<std::uint16_t>(view, bytes);
    case 6: return readPointAccessValueAs<std::int8_t>(view, bytes);
    case 7: return readPointAccessValueAs<std::uint8_t>(view, bytes);
    default: throw std::invalid_argument("Unsupported point-data element type");
    }
}

/** Copies one streamed, selection-ordered column into a row-major matrix. */
inline bool copySelectedColumn(const std::vector<float>& selectedColumn, const std::size_t column, const std::size_t columnCount, std::vector<float>& output)
{
    if (columnCount == 0 || column >= columnCount || selectedColumn.size() > std::numeric_limits<std::size_t>::max() / columnCount || output.size() != selectedColumn.size() * columnCount)
        return false;

    for (std::size_t selectedRow = 0; selectedRow < selectedColumn.size(); ++selectedRow)
        output[selectedRow * columnCount + column] = selectedColumn[selectedRow];

    return true;
}

/** Returns the selected-output row positions represented by a cluster's source point IDs. */
template <typename ClusterIndices>
std::vector<int> selectedOutputRowsForCluster(const std::vector<int>& selectedPointIds, const ClusterIndices& clusterPointIds)
{
    const auto maximumRepresentableRows = static_cast<std::size_t>(std::numeric_limits<int>::max()) + 1;
    if (selectedPointIds.size() > maximumRepresentableRows)
        throw std::length_error("Selected point list exceeds the supported output-row range");

    std::unordered_map<int, std::vector<int>> outputRowsByPointId;
    outputRowsByPointId.reserve(selectedPointIds.size());

    for (std::size_t outputRow = 0; outputRow < selectedPointIds.size(); ++outputRow) {
        if (selectedPointIds[outputRow] < 0)
            throw std::out_of_range("Selected point ID cannot be negative");
        outputRowsByPointId[selectedPointIds[outputRow]].push_back(static_cast<int>(outputRow));
    }

    std::vector<int> outputRows;
    for (const auto clusterPointId : clusterPointIds)
    {
        using PointId = std::remove_cvref_t<decltype(clusterPointId)>;
        if constexpr (std::is_signed_v<PointId>) {
            if (clusterPointId < 0)
                throw std::out_of_range("Cluster point ID cannot be negative");
        }
        if (static_cast<std::uintmax_t>(clusterPointId) > static_cast<std::uintmax_t>(std::numeric_limits<int>::max()))
            throw std::out_of_range("Cluster point ID exceeds the supported range");

        const auto found = outputRowsByPointId.find(static_cast<int>(clusterPointId));
        if (found != outputRowsByPointId.end())
            outputRows.insert(outputRows.end(), found->second.begin(), found->second.end());
    }

    std::sort(outputRows.begin(), outputRows.end());
    outputRows.erase(std::unique(outputRows.begin(), outputRows.end()), outputRows.end());
    return outputRows;
}
}
