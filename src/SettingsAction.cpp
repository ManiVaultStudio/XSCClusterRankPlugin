#include "SettingsAction.h"
#include "XSCClusterRankPlugin.h"
#include "lib/JSONnlohmann/json.hpp"
#include <ClusterData/ClusterData.h>
#include <PointData/PointData.h>
#include <QApplication>
#include <QColor>
#include <QDebug>
#include <QStringList>
#include <Set.h>
#include <XSCTreeData/XSCTreeData.h>
#include <algorithm>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>
#include <random>
#include <sstream>
#include <stack>
#include <vector>

namespace
{

// Convert ManiVault point indices to the signed indices used by the sampling map.
std::vector<int> convertToIntVector(const std::vector<std::uint32_t> &input, int pointCount)
{
    std::vector<int> output;
    output.reserve(input.size());
    for (const auto index : input)
    {
        if (pointCount > 0 && index < static_cast<std::uint32_t>(pointCount))
            output.push_back(static_cast<int>(index));
    }
    return output;
}

} // namespace

// Translate fastcluster's merge table into the numbered Newick representation consumed below.
std::string SettingsAction::mergeToNewick(int *merge, int numOfLeaves)
{
    std::vector<std::string> labels(numOfLeaves);
    for (int i = 0; i < numOfLeaves; ++i)
    {
        labels[i] = std::to_string(i + 1);
    }

    std::stack<std::string> stack;

    for (int i = 0; i < 2 * (numOfLeaves - 1); i += 2)
    {
        int left = merge[i];
        int right = merge[i + 1];

        std::string leftStr;
        if (left < 0)
        {
            leftStr = labels[-left - 1];
        }
        else
        {
            leftStr = stack.top();
            stack.pop();
        }

        std::string rightStr;
        if (right < 0)
        {
            rightStr = labels[-right - 1];
        }
        else
        {
            rightStr = stack.top();
            stack.pop();
        }

        std::string merged = "(" + leftStr + "," + rightStr + ")";
        stack.push(merged);
    }

    return stack.top() + ";";
}
// Convert numbered Newick leaves back to species names and serialize the chart's tree format.
QString SettingsAction::createJsonTreeFromNewick(QString tree, std::vector<QString> leafnames)
{
    const std::string newick = tree.toStdString();
    std::stringstream jsonStream;

    for (std::size_t index = 0; index < newick.size();)
    {
        const auto token = static_cast<unsigned char>(newick[index]);
        if (token == '(')
        {
            jsonStream << "{\n\"children\": [";
            ++index;
        }
        else if (token == ',')
        {
            jsonStream << ',';
            ++index;
        }
        else if (token == ')')
        {
            jsonStream << "],\n\"id\": 1,\n\"score\": 1,\n\"branchLength\": 1.0,\n\"width\": 1\n}";
            ++index;
        }
        else if (token == ';')
        {
            break;
        }
        else if (std::isdigit(token))
        {
            std::size_t end = index;
            while (end < newick.size() && std::isdigit(static_cast<unsigned char>(newick[end])))
                ++end;

            const auto leafNumber = static_cast<std::size_t>(std::stoul(newick.substr(index, end - index)));
            if (leafNumber == 0 || leafNumber > leafnames.size())
                return {};

            const auto &leafName = leafnames[leafNumber - 1];
            jsonStream << "{\n\"color\": \"#000000\",\n\"hastrait\": true,\n\"iscollapsed\": "
                          "false,\n\"branchLength\": 1.0,\n\"mean\": 0.0,\n\"name\": "
                       << nlohmann::json(leafName.toStdString()).dump() << "\n}";
            index = end;
        }
        else if (std::isspace(token))
        {
            ++index;
        }
        else
        {
            return {};
        }
    }

    const auto json = nlohmann::json::parse(jsonStream.str());
    return QString::fromStdString(json.dump(4));
}
// Build the condensed pairwise distance matrix expected by fastcluster.
double *SettingsAction::condensedDistanceMatrix(std::vector<float> &items)
{
    const int n = static_cast<int>(items.size());
    double *distmat = new double[(n * (n - 1)) / 2];
    int k = 0;

    for (int i = 0; i < n; ++i)
    {
        for (int j = i + 1; j < n; ++j)
        {
            distmat[k] = std::abs(items[i] - items[j]);
            ++k;
        }
    }
    return distmat;
}
SettingsAction::SettingsAction(XSCClusterRankPlugin &plugin)
    : WidgetAction(&plugin, "XSCClusterRankPlugin Settings"), _mainPointsDataset(this, "Main Points"),
      _hierarchyTopClusterDataset(this, "Top Hierarchy"), _hierarchyMiddleClusterDataset(this, "Middle Hierarchy"),
      _hierarchyBottomClusterDataset(this, "Bottom Hierarchy"),
      _selectedClusterNamesVariant(this, "Selected Cluster Names Variant"), _speciesNamesDataset(this, "Species Names"),
      _filterEditTreeDataset(this, "Filter Tree"), _geneNamesConnection(this, "Gene Names Connection"),
      _createPointSelectTree(this, "Create Point Select Tree"), _embeddingDataset(this, "Low Dim Embedding"),
      _topHierarchyRelativeClusterCountInclusion(
          this, "Limit processing to the top-level clusters that meet this relative size."),
      _statusChangedAction(this, "Current hierarchy calculation status."),
      _removeTableSelection(this, "Remove Table Selection"), _clusterOrder(this, "Cluster Order"),
      _subsampleDataStart(this, "Subsample Data"), _subsampleByLevel(this, "Subsample By Level"),
      _subsamplePercentValue(this, "Percentage of points to keep when creating the sample."),
      _subsampleInplace(this, "Replace the current point dataset with sampled points."),
      _rightClickedCluster(this, "Right Clicked Cluster"),
      _clearRightClickedCluster(this, "Clear Right Clicked Cluster"),
      _topSelectedHierarchyStatus(this, "Top Selected Hierarchy Status")
{
    setSerializationName("CSCCR:Cross-Species Comparison Cluster Rank Settings");
    _mainPointsDataset.setSerializationName("CSCCR:MainPointsDataset");
    _embeddingDataset.setSerializationName("CSCCR:EmbeddingDataset");
    _topHierarchyRelativeClusterCountInclusion.setSerializationName("CSCCR:TopHierarchyRelativeClusterCountInclusion");
    _statusChangedAction.setSerializationName("CSCCR:StatusChangedAction");
    _hierarchyTopClusterDataset.setSerializationName("CSCCR:HierarchyTopClusterDataset");
    _hierarchyMiddleClusterDataset.setSerializationName("CSCCR:HierarchyMiddleClusterDataset");
    _hierarchyBottomClusterDataset.setSerializationName("CSCCR:HierarchyBottomClusterDataset");
    _selectedClusterNamesVariant.setSerializationName("CSCCR:SelectedClusterNamesVariant");
    _speciesNamesDataset.setSerializationName("CSCCR:SpeciesNamesDataset");
    _filterEditTreeDataset.setSerializationName("CSCCR:FilterTreeDataset");
    _createPointSelectTree.setSerializationName("CSCCR:CreatePointSelectTreeTrigger");
    _geneNamesConnection.setSerializationName("CSCCR:GeneNamesConnection");
    _removeTableSelection.setSerializationName("CSCCR:RemoveTableSelection");
    _clusterOrder.setSerializationName("CSCCR:ClusterOrder");
    _rightClickedCluster.setSerializationName("CSCCR:RightClickedCluster");
    _clearRightClickedCluster.setSerializationName("CSCCR:ClearRightClickedCluster");
    _topSelectedHierarchyStatus.setSerializationName("CSCCR:TopSelectedHierarchyStatus");

    setText("Cross-Species Comparison Cluster Rank Settings");
    _mainPointsDataset.setToolTip("Point dataset whose cells are assigned to the hierarchy clusters.");
    _embeddingDataset.setToolTip(
        "Embedding of the same points. It is used to keep selections linked to the scatterplot.");
    _topHierarchyRelativeClusterCountInclusion.setToolTip(
        "Choose which top-level clusters are included when selected-cell counts are normalized.");
    _statusChangedAction.setToolTip("Link status used to coordinate selection updates with GeneDetect.");
    _hierarchyTopClusterDataset.setToolTip(
        "Cluster dataset for the top level. It must belong to the selected point dataset.");
    _hierarchyMiddleClusterDataset.setToolTip(
        "Cluster dataset for the middle level. It must belong to the selected point dataset.");
    _hierarchyBottomClusterDataset.setToolTip(
        "Cluster dataset for the leaf level. It must belong to the selected point dataset.");
    _selectedClusterNamesVariant.setToolTip("Selected Cluster Names Variant");
    _speciesNamesDataset.setToolTip(
        "Species clusters used to summarize how many selected cells belong to each species.");
    _filterEditTreeDataset.setToolTip("Species tree that receives the selected-cell counts for GeneDetect.");
    _createPointSelectTree.setToolTip("Send the current point selection to the species tree and update GeneDetect.");
    _geneNamesConnection.setToolTip("Gene selection shared with GeneDetect.");
    _clusterOrder.setToolTip("Current cluster order used by the hierarchy chart.");
    _rightClickedCluster.setToolTip("Cluster most recently opened from the chart.");
    _clearRightClickedCluster.setToolTip("Clear the current chart cluster highlight.");
    _topSelectedHierarchyStatus.setToolTip("Selected top-level hierarchy item shared with GeneDetect.");
    _topSelectedHierarchyStatus.setString("");
    _removeTableSelection.setToolTip("Remove Table Selection");
    _subsampleDataStart.setToolTip("Create a smaller dataset from the chosen hierarchy level.");
    _subsampleByLevel.setToolTip("Choose whether to sample top, middle, or leaf clusters.");
    _subsamplePercentValue.setToolTip("Percentage of points to keep from each selected cluster.");
    _subsampleInplace.setToolTip(
        "Replace the current point dataset with sampled points instead of adding a separate dataset.");
    _subsamplePercentValue.initialize(1.00, 100.00, 15.00, 2);
    _rightClickedCluster.setString("");
    _subsampleByLevel.initialize(QStringList{"Top", "Middle", "Bottom"}, "Bottom");
    _subsampleInplace.setChecked(true);
    _mainPointsDataset.setFilterFunction([this](mv::Dataset<mv::DatasetImpl> dataset) -> bool
                                         { return dataset->getDataType() == PointType; });
    _embeddingDataset.setFilterFunction([this](mv::Dataset<mv::DatasetImpl> dataset) -> bool
                                        { return dataset->getDataType() == PointType; });
    _hierarchyTopClusterDataset.setFilterFunction([this](mv::Dataset<mv::DatasetImpl> dataset) -> bool
                                                  { return dataset->getDataType() == ClusterType; });
    _hierarchyMiddleClusterDataset.setFilterFunction([this](mv::Dataset<mv::DatasetImpl> dataset) -> bool
                                                     { return dataset->getDataType() == ClusterType; });

    _hierarchyBottomClusterDataset.setFilterFunction([this](mv::Dataset<mv::DatasetImpl> dataset) -> bool
                                                     { return dataset->getDataType() == ClusterType; });

    _speciesNamesDataset.setFilterFunction([this](mv::Dataset<mv::DatasetImpl> dataset) -> bool
                                           { return dataset->getDataType() == ClusterType; });
    _filterEditTreeDataset.setFilterFunction([this](mv::Dataset<mv::DatasetImpl> dataset) -> bool
                                             { return dataset->getDataType() == XSCTreeType; });

    _subsamplingPopupMessage = std::make_unique<QMessageBox>();
    _subsamplingPopupMessage->setIcon(QMessageBox::Information);
    _subsamplingPopupMessage->setWindowTitle("Computation process in progress");
    _subsamplingPopupMessage->setText("Subsample process in progress");
    _subsamplingPopupMessage->setInformativeText(
        "This process may take some time based on the input data size, your memory and processor. <br> This popup will "
        "close automatically once initialization is complete. ");
    _subsamplingPopupMessage->setTextFormat(Qt::RichText);                         // Enable rich text formatting
    _subsamplingPopupMessage->setTextInteractionFlags(Qt::TextBrowserInteraction); // Enable link interaction
    _subsamplingPopupMessage->setStandardButtons(QMessageBox::NoButton);
    _subsamplingPopupMessage->setModal(true);
    const auto updateSubsampleDataStart = [this]() -> void
    {
        _subsampleDataStart.setDisabled(true);
        auto mainPointsDataset = _mainPointsDataset.getCurrentDataset();

        auto speciesNamesDataset = _speciesNamesDataset.getCurrentDataset();
        auto topHierarchyDataset = _hierarchyTopClusterDataset.getCurrentDataset();
        auto middleHierarchyDataset = _hierarchyMiddleClusterDataset.getCurrentDataset();
        auto bottomHierarchyDataset = _hierarchyBottomClusterDataset.getCurrentDataset();

        if (!speciesNamesDataset.isValid() || !mainPointsDataset.isValid() || !topHierarchyDataset.isValid() ||
            !middleHierarchyDataset.isValid() || !bottomHierarchyDataset.isValid())
        {
            qDebug() << "Datasets not valid! Cannot perform subsample operation. Select all datasets.";
            _subsampleDataStart.setDisabled(false);

            return;
        }

        auto mainPointsDatasetId = mainPointsDataset->getId();
        const auto start = std::chrono::high_resolution_clock::now();
        auto subsampleLevel = _subsampleByLevel.getCurrentText();
        auto subsamplePercent = _subsamplePercentValue.getValue();
        auto subsampleInplace = _subsampleInplace.isChecked();
        auto speciesData = mv::data().getDataset<Clusters>(speciesNamesDataset->getId());
        auto mainPointsData = mv::data().getDataset<Points>(mainPointsDataset->getId());
        auto topLevelData = mv::data().getDataset<Clusters>(topHierarchyDataset->getId());
        auto middleLevelData = mv::data().getDataset<Clusters>(middleHierarchyDataset->getId());
        auto bottomLevelData = mv::data().getDataset<Clusters>(bottomHierarchyDataset->getId());

        if (!speciesData.isValid() || !mainPointsData.isValid() || !topLevelData.isValid() ||
            !middleLevelData.isValid() || !bottomLevelData.isValid())
        {
            qDebug() << "Selected datasets could not be loaded. Cannot perform subsampling.";
            _subsampleDataStart.setDisabled(false);
            return;
        }

        auto tophierarchyClusters = topLevelData->getClusters();
        auto middlehierarchyClusters = middleLevelData->getClusters();
        auto bottomhierarchyClusters = bottomLevelData->getClusters();

        auto mainPointsDimensions = mainPointsData->getDimensionNames();
        auto mainPointsNumofDims = mainPointsData->getNumDimensions();
        auto mainPointsNumofPoints = mainPointsData->getNumPoints();

        int maxNumOfPointsRequiredbySampling = static_cast<int>(subsamplePercent / 100.0 * mainPointsNumofPoints);

        if (maxNumOfPointsRequiredbySampling < 1)
        {
            qDebug() << "Cannot perform subsampling. Number of points required by sampling is less than 1.";
            auto end = std::chrono::high_resolution_clock::now();
            std::chrono::duration<double> elapsed = end - start;
            qDebug() << "Elapsed time: " << elapsed.count() << " seconds";
            _subsampleDataStart.setDisabled(false);
            return;
        }

        qDebug() << "Total indices in the dataset:" << mainPointsNumofPoints;
        qDebug() << "Number of points that will be generated by sampling should be less than or equal to:"
                 << maxNumOfPointsRequiredbySampling;
        std::map<QString, std::vector<int>> selectedhierarchyIndicesMap;

        if (subsampleLevel == "Top")
        {
            for (auto &cluster : tophierarchyClusters)
            {
                auto clusterIndices = cluster.getIndices();
                selectedhierarchyIndicesMap[cluster.getName()] =
                    convertToIntVector(clusterIndices, mainPointsNumofPoints);
            }
        }
        else if (subsampleLevel == "Middle")
        {

            for (auto &cluster : middlehierarchyClusters)
            {
                auto clusterIndices = cluster.getIndices();
                selectedhierarchyIndicesMap[cluster.getName()] =
                    convertToIntVector(clusterIndices, mainPointsNumofPoints);
            }
        }
        else if (subsampleLevel == "Bottom")
        {

            for (auto &cluster : bottomhierarchyClusters)
            {
                auto clusterIndices = cluster.getIndices();
                selectedhierarchyIndicesMap[cluster.getName()] =
                    convertToIntVector(clusterIndices, mainPointsNumofPoints);
            }
        }
        else
        {
            qDebug() << "Invalid subsample level. Cannot perform subsampling.";
            auto end = std::chrono::high_resolution_clock::now();
            std::chrono::duration<double> elapsed = end - start;
            qDebug() << "Elapsed time: " << elapsed.count() << " seconds";
            _subsampleDataStart.setDisabled(false);
            return;
        }

        _subsamplingPopupMessage->show();
        QApplication::processEvents();
        qDebug() << "Number of clusters in the hierarchy:" << selectedhierarchyIndicesMap.size();

        std::vector<int> finalIndices;
        std::random_device rd;
        std::mt19937 g(rd());
        qDebug() << "Shuffling and selecting points for subsampling...";
        for (const auto &clusterEntry : selectedhierarchyIndicesMap)
        {
            auto indices = clusterEntry.second;
            // Sample each cluster independently to retain the existing per-cluster distribution.
            if (!indices.empty())
            {
                std::shuffle(indices.begin(), indices.end(), g);
                const auto subsampleSize = static_cast<size_t>(indices.size() * subsamplePercent / 100.0);
                finalIndices.insert(finalIndices.end(), indices.begin(), indices.begin() + subsampleSize);
            }
        }

        if (finalIndices.empty())
        {
            qDebug() << "No points were selected for the requested sample size.";
            _subsamplingPopupMessage->hide();
            QApplication::processEvents();
            _subsampleDataStart.setDisabled(false);
            return;
        }

        if (finalIndices.size() > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        {
            qWarning() << "Cannot create a sample larger than the supported point count.";
            _subsamplingPopupMessage->hide();
            QApplication::processEvents();
            _subsampleDataStart.setDisabled(false);
            return;
        }

        const int finalIndicesSize = static_cast<int>(finalIndices.size());
        qDebug() << "Subsampling process started please wait...";
        qDebug() << finalIndicesSize << " indices will be generated by subsampling.";
        std::map<QString, std::map<QString, std::pair<QColor, std::vector<int>>>> childrenClusterDatasets;
        std::map<QString, PointDataStructChild> childrenPointDatasets;

        PointDataStructParent parentPointDataValues;
        parentPointDataValues.numPoints = finalIndicesSize;
        parentPointDataValues.numDimensions = mainPointsNumofDims;
        parentPointDataValues.dimensionNames = mainPointsDimensions;
        // Point data buffers use float storage, so convert each source value explicitly while copying.
        std::vector<float> parentPointVector(finalIndicesSize * mainPointsNumofDims);
        qDebug() << "Parent point dataset created.";
        for (int i = 0; i < finalIndicesSize; i++)
        {
            for (int j = 0; j < mainPointsNumofDims; j++)
            {
                float value = mainPointsData->getValueAt(finalIndices[i] * mainPointsNumofDims + j);
                const float pointValue = static_cast<float>(value);
                parentPointVector[i * mainPointsNumofDims + j] = pointValue;
            }
        }
        qDebug() << "Parent point dataset populated.";
        parentPointDataValues.pointVector = parentPointVector;

        auto children = mainPointsData->getChildren();
        qDebug() << "Number of children datasets: " << children.size();
        if (children.size() > 0)
        {
            for (auto child : children)
            {
                qDebug() << "Processing child dataset: " << child->getGuiName();
                QString idVal = child->getId();
                if (child->getDataType() == ClusterType)
                {
                    std::map<QString, std::pair<QColor, std::vector<int>>> clusterMap;
                    auto clusterData = mv::data().getDataset<Clusters>(idVal);
                    if (!clusterData.isValid())
                    {
                        qDebug() << "Child cluster dataset could not be loaded:" << idVal;
                        continue;
                    }
                    auto clusters = clusterData->getClusters();
                    for (auto &cluster : clusters)
                    {
                        auto clusterIndices = cluster.getIndices();
                        auto clusterColor = cluster.getColor();
                        auto clusterName = cluster.getName();
                        // map indices position that are present from finalIndices to the cluster indices
                        std::vector<int> clusterIndicesSelected;
                        for (int i = 0; i < finalIndicesSize; i++)
                        {
                            if (std::find(clusterIndices.begin(), clusterIndices.end(), finalIndices[i]) !=
                                clusterIndices.end())
                            {
                                clusterIndicesSelected.push_back(i);
                            }
                        }
                        clusterMap.insert(
                            std::make_pair(clusterName, std::make_pair(clusterColor, clusterIndicesSelected)));
                    }

                    childrenClusterDatasets.insert(std::make_pair(idVal, clusterMap));
                }
                else if (child->getDataType() == PointType)
                {
                    PointDataStructChild pointDataValues;
                    pointDataValues.numPoints = finalIndicesSize;
                    auto childData = mv::data().getDataset<Points>(idVal);
                    if (!childData.isValid())
                    {
                        qDebug() << "Child point dataset could not be loaded:" << idVal;
                        continue;
                    }
                    const auto childNumofPoints = childData->getNumPoints();
                    const auto hasInvalidSampleIndex =
                        std::any_of(finalIndices.begin(), finalIndices.end(),
                                    [childNumofPoints](int index) { return index < 0 || index >= childNumofPoints; });
                    if (hasInvalidSampleIndex)
                    {
                        qDebug() << "Sample index is outside child point data:" << idVal;
                        continue;
                    }
                    auto childNumofDims = childData->getNumDimensions();
                    pointDataValues.numDimensions = childNumofDims;
                    pointDataValues.dimensionNames = childData->getDimensionNames();
                    std::vector<float> pointVector(finalIndicesSize * childNumofDims);

                    for (int i = 0; i < finalIndicesSize; i++)
                    {
                        for (int j = 0; j < childNumofDims; j++)
                        {
                            pointVector[i * childNumofDims + j] =
                                childData->getValueAt(finalIndices[i] * childNumofDims + j);
                        }
                    }
                    pointDataValues.pointVector = pointVector;
                    childrenPointDatasets.insert(std::make_pair(idVal, pointDataValues));
                }
                qDebug() << "Child dataset processed.";
            }
        }

        qDebug() << "Number of children cluster datasets: " << childrenClusterDatasets.size();
        qDebug() << "Number of children point datasets: " << childrenPointDatasets.size();
        if (subsampleInplace)
        {
            qDebug() << "Replacing points inplace.";
            qDebug() << "Replacing parent point dataset inplace.";
            populatePointDataParent(mainPointsDatasetId, parentPointDataValues);
            qDebug() << "Replacing children point datasets inplace.";

            for (auto &childData : childrenPointDatasets)
            {
                QString dataId = childData.first;
                PointDataStructChild dataValues = childData.second;
                populatePointDataChild(dataId, dataValues);
            }
            qDebug() << "Replacing children cluster datasets inplace.";

            for (auto &childData : childrenClusterDatasets)
            {
                QString dataId = childData.first;
                std::map<QString, std::pair<QColor, std::vector<int>>> dataValues = childData.second;
                populateClusterData(dataId, dataValues);
            }
            qDebug() << "Inplace subsampling completed.";
        }
        else
        {
            qDebug() << "Creating new datasets for subsampled data.";
            // create parentPointDataset then children point datasets then childrencluster datasets
            qDebug() << "Creating parent point dataset.";
            auto parentDataset = mv::data().createDataset("Points", mainPointsDataset->getGuiName() + "_subsampled");
            mv::events().notifyDatasetAdded(parentDataset);
            QString parentID = parentDataset->getId();
            qDebug() << "Populating parent point dataset.";
            populatePointDataParent(parentID, parentPointDataValues);
            qDebug() << "Creating children point datasets.";
            for (auto &childData : childrenPointDatasets)
            {
                QString dataId = childData.first;
                PointDataStructChild dataValues = childData.second;
                auto childDataset = mv::data().createDataset("Points", dataId + "_subsampled", parentDataset);
                mv::events().notifyDatasetAdded(childDataset);
                QString childID = childDataset->getId();
                populatePointDataChild(childID, dataValues);
            }
            qDebug() << "Creating children cluster datasets.";
            for (auto &childData : childrenClusterDatasets)
            {
                QString dataId = childData.first;
                std::map<QString, std::pair<QColor, std::vector<int>>> dataValues = childData.second;
                auto childDataset = mv::data().createDataset("Clusters", dataId + "_subsampled", parentDataset);
                mv::events().notifyDatasetAdded(childDataset);
                QString childID = childDataset->getId();
                populateClusterData(childID, dataValues);
            }
            qDebug() << "Subsampling completed.";
        }

        auto end = std::chrono::high_resolution_clock::now();
        std::chrono::duration<double> elapsed = end - start;
        if (_subsamplingPopupMessage->isVisible())
        {
            _subsamplingPopupMessage->hide();
            QApplication::processEvents();
        }
        qDebug() << "Subsampling process: elapsed time:" << elapsed.count() << " seconds";
        _subsampleDataStart.setDisabled(false);
    };

    connect(&_subsampleDataStart, &TriggerAction::triggered, this, updateSubsampleDataStart);

    _mainPointsDataset.setDefaultWidgetFlags(DatasetPickerAction::WidgetFlag::ComboBox);
    _embeddingDataset.setDefaultWidgetFlags(DatasetPickerAction::WidgetFlag::ComboBox);
    _topHierarchyRelativeClusterCountInclusion.setDefaultWidgetFlags(OptionsAction::ComboBox | OptionsAction::File);
    _statusChangedAction.setDefaultWidgetFlags(StringAction::WidgetFlag::LineEdit);
    _hierarchyTopClusterDataset.setDefaultWidgetFlags(DatasetPickerAction::WidgetFlag::ComboBox);
    _hierarchyMiddleClusterDataset.setDefaultWidgetFlags(DatasetPickerAction::WidgetFlag::ComboBox);
    _hierarchyBottomClusterDataset.setDefaultWidgetFlags(DatasetPickerAction::WidgetFlag::ComboBox);
    _selectedClusterNamesVariant.setDefaultWidgetFlags(StringAction::WidgetFlag::LineEdit);
    _speciesNamesDataset.setDefaultWidgetFlags(DatasetPickerAction::WidgetFlag::ComboBox);
    _filterEditTreeDataset.setDefaultWidgetFlags(DatasetPickerAction::WidgetFlag::ComboBox);
    _createPointSelectTree.setDefaultWidgetFlags(TriggerAction::WidgetFlag::IconText);
    _geneNamesConnection.setDefaultWidgetFlags(StringAction::WidgetFlag::LineEdit);
    _clusterOrder.setDefaultWidgetFlags(StringAction::WidgetFlag::LineEdit);
    _rightClickedCluster.setDefaultWidgetFlags(StringAction::WidgetFlag::LineEdit);
    _clearRightClickedCluster.setDefaultWidgetFlags(TriggerAction::WidgetFlag::IconText);
    _topSelectedHierarchyStatus.setDefaultWidgetFlags(StringAction::WidgetFlag::LineEdit);
    _removeTableSelection.setDefaultWidgetFlags(TriggerAction::WidgetFlag::IconText);
    _subsampleDataStart.setDefaultWidgetFlags(TriggerAction::WidgetFlag::IconText);
    _subsampleByLevel.setDefaultWidgetFlags(OptionsAction::ComboBox);
    _subsamplePercentValue.setDefaultWidgetFlags(DecimalAction::WidgetFlag::SpinBox |
                                                 DecimalAction::WidgetFlag::Slider);
    _subsampleInplace.setDefaultWidgetFlags(ToggleAction::CheckBox);
    _statusChangedAction.setString("M");
}

void SettingsAction::populatePointDataParent(QString &datasetId, PointDataStructParent &pointDataValues)
{
    auto pointDataset = mv::data().getDataset<Points>(datasetId);

    if (pointDataset.isValid())
    {
        pointDataset->setSelectionIndices({});
        if (pointDataValues.pointVector.size() > 0 && pointDataValues.numPoints > 0 &&
            pointDataValues.numDimensions > 0)
        {

            pointDataset->setData(pointDataValues.pointVector.data(), pointDataValues.numPoints,
                                  pointDataValues.numDimensions);
            pointDataset->setDimensionNames(pointDataValues.dimensionNames);
            mv::events().notifyDatasetDataChanged(pointDataset);
        }
    }
}

void SettingsAction::populatePointDataChild(QString &datasetId, PointDataStructChild &pointDataValues)
{
    auto pointDataset = mv::data().getDataset<Points>(datasetId);

    if (pointDataset.isValid())
    {
        pointDataset->setSelectionIndices({});
        if (pointDataValues.pointVector.size() > 0 && pointDataValues.numPoints > 0 &&
            pointDataValues.numDimensions > 0)
        {

            pointDataset->setData(pointDataValues.pointVector.data(), pointDataValues.numPoints,
                                  pointDataValues.numDimensions);
            pointDataset->setDimensionNames(pointDataValues.dimensionNames);
            mv::events().notifyDatasetDataChanged(pointDataset);
        }
    }
}

void SettingsAction::populateClusterData(QString &datasetId,
                                         std::map<QString, std::pair<QColor, std::vector<int>>> &clusterMap)
{

    auto colorDataset = mv::data().getDataset<Clusters>(datasetId);
    if (colorDataset.isValid())
    {
        colorDataset->getClusters() = QVector<Cluster>();
        for (const auto &pair : clusterMap)
        {
            QString clusterName = pair.first;
            std::pair<QColor, std::vector<int>> value = pair.second;
            QColor clusterColor = value.first;
            std::vector<std::uint32_t> clusterIndices(value.second.begin(), value.second.end());

            if (clusterIndices.size() > 0)
            {
                Cluster clusterValue;
                clusterValue.setName(clusterName);
                clusterValue.setColor(clusterColor);
                clusterValue.setIndices(clusterIndices);
                colorDataset->addCluster(clusterValue);
            }
        }

        mv::events().notifyDatasetDataChanged(colorDataset);
    }
}
SettingsAction::Widget::Widget(QWidget *parent, SettingsAction *settingsAction)
    : WidgetActionWidget(parent, settingsAction)
{
}

void SettingsAction::fromVariantMap(const QVariantMap &variantMap)
{
    WidgetAction::fromVariantMap(variantMap);

    _mainPointsDataset.fromParentVariantMap(variantMap);
    _embeddingDataset.fromParentVariantMap(variantMap);
    _topHierarchyRelativeClusterCountInclusion.fromParentVariantMap(variantMap);
    _statusChangedAction.fromParentVariantMap(variantMap);
    _hierarchyTopClusterDataset.fromParentVariantMap(variantMap);
    _hierarchyMiddleClusterDataset.fromParentVariantMap(variantMap);
    _hierarchyBottomClusterDataset.fromParentVariantMap(variantMap);
    _selectedClusterNamesVariant.fromParentVariantMap(variantMap);
    _speciesNamesDataset.fromParentVariantMap(variantMap);
    _filterEditTreeDataset.fromParentVariantMap(variantMap);
    _createPointSelectTree.fromParentVariantMap(variantMap);
    _geneNamesConnection.fromParentVariantMap(variantMap);
    _removeTableSelection.fromParentVariantMap(variantMap);
    _clusterOrder.fromParentVariantMap(variantMap);
    _rightClickedCluster.fromParentVariantMap(variantMap);
    _clearRightClickedCluster.fromParentVariantMap(variantMap);
    _topSelectedHierarchyStatus.fromParentVariantMap(variantMap);
}

QVariantMap SettingsAction::toVariantMap() const
{
    QVariantMap variantMap = WidgetAction::toVariantMap();

    _mainPointsDataset.insertIntoVariantMap(variantMap);
    _embeddingDataset.insertIntoVariantMap(variantMap);
    _topHierarchyRelativeClusterCountInclusion.insertIntoVariantMap(variantMap);
    _statusChangedAction.insertIntoVariantMap(variantMap);
    _hierarchyTopClusterDataset.insertIntoVariantMap(variantMap);
    _hierarchyMiddleClusterDataset.insertIntoVariantMap(variantMap);
    _hierarchyBottomClusterDataset.insertIntoVariantMap(variantMap);
    _selectedClusterNamesVariant.insertIntoVariantMap(variantMap);
    _speciesNamesDataset.insertIntoVariantMap(variantMap);
    _geneNamesConnection.insertIntoVariantMap(variantMap);
    _filterEditTreeDataset.insertIntoVariantMap(variantMap);
    _createPointSelectTree.insertIntoVariantMap(variantMap);
    _removeTableSelection.insertIntoVariantMap(variantMap);
    _clusterOrder.insertIntoVariantMap(variantMap);
    _rightClickedCluster.insertIntoVariantMap(variantMap);
    _clearRightClickedCluster.insertIntoVariantMap(variantMap);
    _topSelectedHierarchyStatus.insertIntoVariantMap(variantMap);
    return variantMap;
}
