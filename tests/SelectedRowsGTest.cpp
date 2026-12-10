// SPDX-License-Identifier: LGPL-3.0-or-later
// Copyright (C) 2026 BioVault

#include "../src/SelectedRows.h"

#include <gtest/gtest.h>

#include <cstring>
#include <vector>

namespace
{
template<typename Value>
void expectDecodedValue(const Value value, const std::uint32_t typeIndex, const float expected)
{
    PointDataAccessView view;
    view.data = &value;
    view.rows = 1;
    view.columns = 1;
    view.rowStrideBytes = sizeof(Value);
    view.elementTypeIndex = typeIndex;
    view.elementSizeBytes = sizeof(Value);
    EXPECT_FLOAT_EQ(xsc::detail::readPointAccessValue(view, 0), expected);
}
}

TEST(SelectedRows, decodesEverySupportedPointDataElementType)
{
    expectDecodedValue(1.25f, 0, 1.25f);
    expectDecodedValue(biovault::bfloat16_t{ 1.5f }, 1, 1.5f);
    expectDecodedValue(std::int32_t{ -2 }, 2, -2.0f);
    expectDecodedValue(std::uint32_t{ 3 }, 3, 3.0f);
    expectDecodedValue(std::int16_t{ -4 }, 4, -4.0f);
    expectDecodedValue(std::uint16_t{ 5 }, 5, 5.0f);
    expectDecodedValue(std::int8_t{ -6 }, 6, -6.0f);
    expectDecodedValue(std::uint8_t{ 7 }, 7, 7.0f);
}

TEST(SelectedRows, stratifiedSampleCountsUseLargestRemaindersAndNeverDropSmallNonemptyInputs)
{
    EXPECT_EQ(xsc::detail::stratifiedSampleCounts({ 3, 7 }, 50.0), (std::vector<std::size_t>{ 2, 3 }));
    EXPECT_EQ(xsc::detail::stratifiedSampleCounts({ 4, 6 }, 33.0), (std::vector<std::size_t>{ 1, 2 }));
    EXPECT_EQ(xsc::detail::stratifiedSampleCounts({ 1, 1, 1 }, 15.0), (std::vector<std::size_t>{ 1, 0, 0 }));
    EXPECT_EQ(xsc::detail::stratifiedSampleCounts({ 0, 4 }, 100.0), (std::vector<std::size_t>{ 0, 4 }));
}

TEST(SelectedRows, rejectsInvalidSubsamplingPercentages)
{
    EXPECT_THROW(xsc::detail::stratifiedSampleCounts({ 2, 3 }, 0.0), std::invalid_argument);
    EXPECT_THROW(xsc::detail::stratifiedSampleCounts({ 2, 3 }, 100.1), std::invalid_argument);
    EXPECT_THROW(xsc::detail::stratifiedSampleCounts({ 2, 3 }, std::numeric_limits<double>::quiet_NaN()), std::invalid_argument);
}

TEST(SelectedRows, computesCondensedAbsoluteDistancesInUpperTriangleOrder)
{
    EXPECT_EQ(xsc::detail::condensedAbsoluteDistanceMatrix({ 0.0f, 3.0f, 7.0f }), (std::vector<double>{ 3.0, 7.0, 4.0 }));
    EXPECT_EQ(xsc::detail::condensedAbsoluteDistanceMatrix({ 2.0f, 2.0f, 2.0f }), (std::vector<double>{ 0.0, 0.0, 0.0 }));
    EXPECT_TRUE(xsc::detail::condensedAbsoluteDistanceMatrix({}).empty());
    EXPECT_TRUE(xsc::detail::condensedAbsoluteDistanceMatrix({ 4.0f }).empty());
}

TEST(SelectedRows, rejectsNonFiniteDistanceInputs)
{
    EXPECT_THROW(xsc::detail::condensedAbsoluteDistanceMatrix({ 1.0f, std::numeric_limits<float>::infinity() }), std::domain_error);
    EXPECT_THROW(xsc::detail::condensedAbsoluteDistanceMatrix({ 1.0f, std::numeric_limits<float>::quiet_NaN() }), std::domain_error);
}

TEST(SelectedRows, parsesTreeLabelsAndEscapesLeafNamesInJson)
{
    const auto tree = xsc::detail::parseNumericNewickTree("(1,(2,3));", { "Species \"one\"", "Species two", "Species three" });

    ASSERT_TRUE(tree.contains("children"));
    ASSERT_EQ(tree["children"].size(), 2U);
    EXPECT_EQ(tree["children"][0]["name"], "Species \"one\"");
    ASSERT_EQ(tree["children"][1]["children"].size(), 2U);
    EXPECT_EQ(tree["children"][1]["children"][1]["name"], "Species three");
}

TEST(SelectedRows, rejectsMalformedOrOutOfRangeTreeLabels)
{
    EXPECT_THROW(xsc::detail::parseNumericNewickTree("(1,2", { "A", "B" }), std::invalid_argument);
    EXPECT_THROW(xsc::detail::parseNumericNewickTree("(1,3);", { "A", "B" }), std::out_of_range);
    EXPECT_THROW(xsc::detail::parseNumericNewickTree("(1,x);", { "A", "B" }), std::invalid_argument);
}

TEST(SelectedRows, copiesStreamedSelectionColumnIntoRowMajorOutput)
{
    const std::vector<float> selectedColumn{ 40.0f, 20.0f, 40.0f };
    std::vector<float> output(6, -1.0f);

    ASSERT_TRUE(xsc::detail::copySelectedColumn(selectedColumn, 1, 2, output));

    EXPECT_EQ(output, (std::vector<float>{ -1.0f, 40.0f, -1.0f, 20.0f, -1.0f, 40.0f }));
}

TEST(SelectedRows, rejectsShapeMismatchWithoutPartiallyChangingOutput)
{
    const std::vector<float> selectedColumn{ 1.0f, 2.0f };
    std::vector<float> output(4, -5.0f);

    EXPECT_FALSE(xsc::detail::copySelectedColumn(selectedColumn, 0, 3, output));
    EXPECT_EQ(output, (std::vector<float>{ -5.0f, -5.0f, -5.0f, -5.0f }));
}

TEST(SelectedRows, mapsClusterMembershipToSortedOutputRowsAndIgnoresDuplicateClusterIds)
{
    const std::vector<int> selectedPointIds{ 8, 3, 8, 5 };
    const std::vector<int> clusterPointIds{ 8, 5, 8, 42 };

    EXPECT_EQ(xsc::detail::selectedOutputRowsForCluster(selectedPointIds, clusterPointIds), (std::vector<int>{ 0, 2, 3 }));
}
