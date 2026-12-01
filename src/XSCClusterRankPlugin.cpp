#include "XSCClusterRankPlugin.h"

#include "ChartWidget.h"

#include <actions/GroupAction.h>

#include "ClusterData/ClusterData.h"
#include "lib/Clustering/fastcluster.h"
#include <DatasetsMimeData.h>
#include <QDebug>
#include <QJsonDocument>
#include <QJsonObject>
#include <QMimeData>
#include <QStringList>
#include <QTimer>
#include <QVariantList>
#include <QVariantMap>
#include <XSCTreeData/XSCTreeData.h>
#include <algorithm>
#include <cstdint>
#include <map>
#include <memory>
#include <string>
#include <util/Serialization.h>
#include <vector>

Q_PLUGIN_METADATA(IID "studio.manivault.XSCClusterRankPlugin")

using namespace mv;

namespace
{

// Store selected point indices as a bit mask for fast cluster membership checks.
std::vector<std::uint64_t> makeSelectionMask(const std::vector<std::uint32_t> &selectedIndices)
{
    const std::size_t pointSpan =
        selectedIndices.empty()
            ? 0
            : static_cast<std::size_t>(*std::max_element(selectedIndices.begin(), selectedIndices.end())) + 1;
    std::vector<std::uint64_t> selected((pointSpan + 63) / 64, 0);
    for (const std::uint32_t index : selectedIndices)
    {
        selected[static_cast<std::size_t>(index) >> 6] |= std::uint64_t(1) << (index & 63);
    }
    return selected;
}

bool isSelected(const std::vector<std::uint64_t> &selected, std::uint32_t index)
{
    const std::size_t word = static_cast<std::size_t>(index) >> 6;
    return word < selected.size() && (selected[word] & (std::uint64_t(1) << (index & 63))) != 0;
}

template <typename ClusterCollection>
std::map<QString, int> countSelectedByCluster(const ClusterCollection &clusters,
                                              const std::vector<std::uint32_t> &selectedIndices)
{
    const auto selected = makeSelectionMask(selectedIndices);
    std::map<QString, int> counts;
    for (const auto &cluster : clusters)
    {
        int count = 0;
        for (const std::uint32_t index : cluster.getIndices())
            count += isSelected(selected, index) ? 1 : 0;
        counts.emplace(cluster.getName(), count);
    }
    return counts;
}

} // namespace

XSCClusterRankPlugin::XSCClusterRankPlugin(const PluginFactory *factory)
    : ViewPlugin(factory), _chartWidget(nullptr), _dropWidget(nullptr), _currentDataSet(nullptr), _settingsAction(*this)
{
}

void XSCClusterRankPlugin::init()
{
    auto &shortcuts = getShortcuts();
    shortcuts.add({QKeySequence(Qt::Key_Escape), "Deselect", "Remove all selection"});
    shortcuts.add({QKeySequence(Qt::SHIFT), "Multi-Selection", "Mouse left click"});

    shortcuts.add({QKeySequence(Qt::MouseButton::LeftButton), "Hover", "Count details"});
    shortcuts.add({QKeySequence(Qt::ALT), "Zoom in", "Mouse left click on parent rectangle"});
    shortcuts.add({QKeySequence(Qt::ALT), "Zoom out", "Mouse left click on parent rectangle"});

    getWidget().setSizePolicy(QSizePolicy(QSizePolicy::Expanding, QSizePolicy::Expanding));

    // Create layout
    // Create chart widget and set html contents of webpage
    _chartWidget = new ChartWidget(this);
    _chartWidget->setPage(":XSCClusterRank_chart/icicle_chart.html", "qrc:/XSCClusterRank_chart/");

    auto mainLayout = new QVBoxLayout();
    mainLayout->setContentsMargins(0, 0, 0, 0);
    mainLayout->setSpacing(0);

    auto mainOptionsLayout = new QHBoxLayout();
    mainOptionsLayout->setSpacing(0);
    mainOptionsLayout->setContentsMargins(0, 0, 0, 0);
    auto extraOptionsGroup = new VerticalGroupAction(this, "Settings");

    extraOptionsGroup->setIcon(mv::util::StyledIcon("cog"));

    extraOptionsGroup->addAction(&_settingsAction.getSelectedClusterNames());
    extraOptionsGroup->addAction(&_settingsAction.getCreatePointSelectTree());

    extraOptionsGroup->addAction(&_settingsAction.getFilterEditTreeDataset());
    extraOptionsGroup->addAction(&_settingsAction.getTopHierarchyRelativeClusterCountInclusion());
    extraOptionsGroup->addAction(&_settingsAction.getGeneNamesConnection());

    auto subsamplingOptionsGroup = new VerticalGroupAction(this, "Subsampling");

    subsamplingOptionsGroup->setIcon(mv::util::StyledIcon("cog"));

    subsamplingOptionsGroup->addAction(&_settingsAction.getSubsampleByLevel());
    subsamplingOptionsGroup->addAction(&_settingsAction.getSubsamplePercentValue());
    subsamplingOptionsGroup->addAction(&_settingsAction.getSubsampleInplace());
    subsamplingOptionsGroup->addAction(&_settingsAction.getSubsampleDataStart());
    auto mainOptionsGroup = new VerticalGroupAction(this, "Linking Options");
    mainOptionsGroup->setIcon(mv::util::StyledIcon("link"));

    auto dividerActionMain1 = new QAction("Dataset");
    dividerActionMain1->setEnabled(false);
    auto wrappedDividerActionMain1 = new mv::gui::WidgetAction(nullptr /* parent */, "datasetParameters");
    wrappedDividerActionMain1->setText(dividerActionMain1->text());
    wrappedDividerActionMain1->setEnabled(dividerActionMain1->isEnabled());
    mainOptionsGroup->addAction(wrappedDividerActionMain1);

    mainOptionsGroup->addAction(&_settingsAction.getHierarchyTopClusterDataset());
    mainOptionsGroup->addAction(&_settingsAction.getHierarchyMiddleClusterDataset());
    mainOptionsGroup->addAction(&_settingsAction.getHierarchyBottomClusterDataset());
    mainOptionsGroup->addAction(&_settingsAction.getSpeciesNamesDataset());
    mainOptionsGroup->addAction(&_settingsAction.getMainPointsDataset());
    mainOptionsGroup->addAction(&_settingsAction.getEmbeddingDataset());

    auto dividerActionMain2 = new QAction("Additional");
    dividerActionMain2->setEnabled(false);
    auto wrappedDividerActionMain2 = new mv::gui::WidgetAction(nullptr /* parent */, "additionalParameters");
    wrappedDividerActionMain2->setText(dividerActionMain2->text());
    wrappedDividerActionMain2->setEnabled(dividerActionMain2->isEnabled());
    mainOptionsGroup->addAction(wrappedDividerActionMain2);

    mainOptionsGroup->addAction(&_settingsAction.getStatusChangedAction());
    mainOptionsGroup->addAction(&_settingsAction.getClusterOrder());
    mainOptionsGroup->addAction(&_settingsAction.getRightClickedCluster());
    mainOptionsGroup->addAction(&_settingsAction.getClearRightClickedCluster());
    mainOptionsGroup->addAction(&_settingsAction.getTopSelectedHierarchyStatus());
    mainOptionsGroup->addAction(&_settingsAction.getRemoveTableSelection());

    mainLayout->addLayout(mainOptionsLayout);
    mainLayout->addWidget(_chartWidget, 1);

    getWidget().setLayout(mainLayout);

    const auto mainPointsDatasetUpdate = [this]() -> void
    {
        _currentDataSet = _settingsAction.getMainPointsDataset().getCurrentDataset();
        if (_currentDataSet.isValid())
        {
            auto children = _currentDataSet->getChildren();
            for (auto child : children)
            {
                child->setGroupIndex(1);
            }
            computeHierarchy();
        }
    };
    connect(&_settingsAction.getMainPointsDataset(), &DatasetPickerAction::currentIndexChanged, this,
            mainPointsDatasetUpdate);

    const auto embeddingDatasetUpdate = [this]() -> void
    { _embeddingDataset = _settingsAction.getEmbeddingDataset().getCurrentDataset(); };
    connect(&_settingsAction.getEmbeddingDataset(), &DatasetPickerAction::currentIndexChanged, this,
            embeddingDatasetUpdate);

    const auto clearRightClickClusterUpdate = [this]() -> void
    { emit _chartWidget->getCommunicationObject().qt_js_removeRightClickIcon("Remove"); };
    connect(&_settingsAction.getClearRightClickedCluster(), &TriggerAction::triggered, this,
            clearRightClickClusterUpdate);

    const auto statusComplete = [this]() -> void
    {
        if (_settingsAction.getStatusChangedAction().getString() == "C")
        {
            hierarchyStrokeforSelected();
        }
    };
    connect(&_settingsAction.getStatusChangedAction(), &StringAction::stringChanged, this, statusComplete);

    const auto clusterSelectionFromPopulationPyramidDatasetChange = [this]() -> void
    {
        //  _pauseSelectionEvent only covers events that are delivered while publishSelection() is running. The core can
        //  deliver the selection events of that click afterwards; they are the echo of our own click and must not
        //  remove the outline of the box that was just clicked (it is removed when the gene detect update has finished
        //  and the lower levels are marked, or when a selection comes from somewhere else).
        if (!_pauseSelectionEvent && !_ignoreOwnSelectionEcho)
        {
            emit _chartWidget->getCommunicationObject().qt_js_removeClusterSelectionHighlight("Remove");
            _settingsAction.getStatusChangedAction().setString("M");
        }
    };
    connect(&_embeddingDataset, &mv::Dataset<Points>::dataSelectionChanged, this,
            clusterSelectionFromPopulationPyramidDatasetChange);

    const auto hierarchyTopClusterDatasetUpdate = [this]() -> void
    {
        auto hierarchyTopClusterDataset = _settingsAction.getHierarchyTopClusterDataset().getCurrentDataset();
        QStringList Options;
        if (hierarchyTopClusterDataset.isValid() && _currentDataSet.isValid())
        {
            if (hierarchyTopClusterDataset->getParent() == _currentDataSet)
            {
                auto TopClusterFull = mv::data().getDataset<Clusters>(hierarchyTopClusterDataset.getDatasetId());
                for (auto cluster : TopClusterFull->getClusters())
                {

                    auto clusterName = cluster.getName();
                    if (clusterName != "")
                    {
                        Options.append(clusterName);
                    }
                }
                if (!Options.isEmpty())
                {
                    _settingsAction.getTopHierarchyRelativeClusterCountInclusion().setOptions(Options);
                    _settingsAction.getTopHierarchyRelativeClusterCountInclusion().setSelectedOptions(Options);
                }
            }
            computeHierarchy();
        }
    };
    connect(&_settingsAction.getHierarchyTopClusterDataset(), &DatasetPickerAction::currentIndexChanged, this,
            hierarchyTopClusterDatasetUpdate);

    const auto hierarchyMiddleClusterDatasetUpdate = [this]() -> void
    {
        auto hierarchyMiddleClusterDataset = _settingsAction.getHierarchyMiddleClusterDataset().getCurrentDataset();
        if (hierarchyMiddleClusterDataset.isValid())
        {
            computeHierarchy();
        }
    };
    connect(&_settingsAction.getHierarchyMiddleClusterDataset(), &DatasetPickerAction::currentIndexChanged, this,
            hierarchyMiddleClusterDatasetUpdate);

    const auto hierarchyBottomClusterDatasetUpdate = [this]() -> void
    {
        auto hierarchyBottomClusterDataset = _settingsAction.getHierarchyBottomClusterDataset().getCurrentDataset();
        if (hierarchyBottomClusterDataset.isValid())
        {
            computeHierarchy();
        }
    };
    connect(&_settingsAction.getHierarchyBottomClusterDataset(), &DatasetPickerAction::currentIndexChanged, this,
            hierarchyBottomClusterDatasetUpdate);

    const auto getCreatePointSelectTreeUpdate = [this]() -> void
    {
        auto clusterDataset = _settingsAction.getHierarchyBottomClusterDataset().getCurrentDataset();
        auto pointsDataset = _settingsAction.getMainPointsDataset().getCurrentDataset();
        if (!pointsDataset.isValid())
        {
            qDebug() << "Main points dataset is not valid";
            return;
        }
        const auto selectedIndices = pointsDataset->getSelectionIndices();

        auto hierarchyTopClusterDataset = _settingsAction.getHierarchyTopClusterDataset().getCurrentDataset();

        auto options = _settingsAction.getTopHierarchyRelativeClusterCountInclusion().getSelectedOptions();

        int relativeCellcount = 0;
        if (clusterDataset.isValid() && hierarchyTopClusterDataset.isValid() && _currentDataSet.isValid() &&
            hierarchyTopClusterDataset->getParent() == _currentDataSet)
        {
            const auto topClusters = mv::data().getDataset<Clusters>(hierarchyTopClusterDataset.getDatasetId());
            if (topClusters.isValid())
            {
                for (const auto &cluster : topClusters->getClusters())
                {
                    if (options.contains(cluster.getName()))
                        relativeCellcount += static_cast<int>(cluster.getIndices().size());
                }
            }
        }

        const auto filterTreePicker = _settingsAction.getFilterEditTreeDataset().getCurrentDataset();
        const auto speciesPicker = _settingsAction.getSpeciesNamesDataset().getCurrentDataset();
        if (filterTreePicker.isValid() && speciesPicker.isValid() && !selectedIndices.empty())
        {
            const auto speciesDataset = mv::data().getDataset<Clusters>(speciesPicker.getDatasetId());
            auto treeDataset = mv::data().getDataset<XSCTree>(filterTreePicker.getDatasetId());
            if (!speciesDataset.isValid() || !treeDataset.isValid())
            {
                qDebug() << "Selected species or tree dataset could not be loaded";
                return;
            }

            auto speciesSelectedIndicesCounter = countSelectedByCluster(speciesDataset->getClusters(), selectedIndices);
            for (auto &speciesCount : speciesSelectedIndicesCounter)
            {
                if (relativeCellcount != 0)
                    speciesCount.second /= relativeCellcount;
            }

            if (!speciesSelectedIndicesCounter.empty())
            {
                treeDataset->setTreeData(createJsonTree(speciesSelectedIndicesCounter));
                events().notifyDatasetDataChanged(treeDataset);
                _settingsAction.getGeneNamesConnection().setString("");
            }
        }
        else
        {
            qDebug() << "Datasets not valid";
        }
    };
    connect(&_settingsAction.getCreatePointSelectTree(), &TriggerAction::triggered, this,
            getCreatePointSelectTreeUpdate);

    // Instantiate new drop widget: See XSCClusterRank for details
    _dropWidget = new DropWidget(_chartWidget);
    _dropWidget->setDropIndicatorWidget(new DropWidget::DropIndicatorWidget(
        &getWidget(), "No data loaded", "Drag the Point data which has child cluster datasets to this view"));

    _dropWidget->initialize(
        [this](const QMimeData *mimeData) -> DropWidget::DropRegions
        {
            // A drop widget can contain zero or more drop regions
            DropWidget::DropRegions dropRegions;

            const auto datasetsMimeData = dynamic_cast<const DatasetsMimeData *>(mimeData);

            if (datasetsMimeData == nullptr)
                return dropRegions;

            if (datasetsMimeData->getDatasets().count() > 1)
                return dropRegions;

            const auto dataset = datasetsMimeData->getDatasets().first();

            auto children = dataset->getChildren({ClusterType}, false);
            if (children.size() < 2)
                return dropRegions;

            const auto datasetGuiName = dataset->text();
            const auto datasetId = dataset->getId();
            const auto dataType = dataset->getDataType();
            const auto dataTypes = DataTypes({PointType});

            if (dataTypes.contains(dataType))
            {

                if (datasetId == getCurrentDataSetID())
                {
                    dropRegions << new DropWidget::DropRegion(this, "Warning", "Data already loaded",
                                                              "exclamation-circle", false);
                }
                else
                {
                    auto candidateDataset = mv::data().getDataset<Points>(datasetId);

                    dropRegions << new DropWidget::DropRegion(
                        this, "Points", QString("Visualize %1 as cluster rank").arg(datasetGuiName), "map-marker-alt",
                        true, [this, candidateDataset]() { loadData({candidateDataset}); });
                }
            }
            else
            {
                dropRegions << new DropWidget::DropRegion(
                    this, "Incompatible data", "This type of data is not supported", "exclamation-circle", false);
            }

            return dropRegions;
        });
    computeHierarchy();
    // update data when data set changed
    connect(&_currentDataSet, &Dataset<Points>::dataChanged, this, &XSCClusterRankPlugin::computeHierarchy);

    // Update the selection (coming from PCP) in core
    connect(&_chartWidget->getCommunicationObject(), &ChartCommObject::passSelectionToCore, this,
            &XSCClusterRankPlugin::publishSelection);
    connect(&_chartWidget->getCommunicationObject(), &ChartCommObject::passClusterOrderToCore, this,
            &XSCClusterRankPlugin::publishClusterOrder);
    connect(&_chartWidget->getCommunicationObject(), &ChartCommObject::passRightClickToCore, this,
            &XSCClusterRankPlugin::publishRightClickCluster);
    _settingsAction.getStatusChangedAction().setString("M");
}

void XSCClusterRankPlugin::loadData(const mv::Datasets &datasets)
{
    // Exit if there is nothing to load
    if (datasets.isEmpty())
        return;

    _currentDataSet = datasets.first();
    events().notifyDatasetDataChanged(_currentDataSet);
}
namespace
{

QVariantMap createNode(const QString &name, const QString &color, const QVariantList &children = QVariantList())
{
    QVariantMap node;
    node.insert("name", name);
    node.insert("color", color);
    if (!children.isEmpty())
        node.insert("children", children);
    return node;
}

} // namespace

void XSCClusterRankPlugin::hierarchyStrokeforSelected()
{
    {
        auto clusterDataset = _settingsAction.getHierarchyBottomClusterDataset().getCurrentDataset();
        auto pointsDataset = _settingsAction.getMainPointsDataset().getCurrentDataset();
        auto embeddingDataset = _settingsAction.getEmbeddingDataset().getCurrentDataset();
        QStringList partialClusterNames;
        QStringList fullClusterNames;

        if (clusterDataset.isValid() && embeddingDataset.isValid() && pointsDataset.isValid())
        {
            const auto selectedIndices = pointsDataset->getSelectionIndices();
            if (selectedIndices.size() > 0)
            { // Get the selection indices from the points dataset

                const auto selectedMask = makeSelectionMask(selectedIndices);

                // Get the clusters dataset
                auto clustersDataset = mv::data().getDataset<Clusters>(clusterDataset->getId());
                if (!clustersDataset.isValid())
                    return;
                const auto clusters = clustersDataset->getClusters();

                for (const auto &cluster : clusters)
                {
                    auto clusterName = cluster.getName();
                    const auto &clusterIndices = cluster.getIndices();

                    // Count selected points to distinguish full and partial cluster selection.
                    int selectedCount = 0;
                    for (const std::uint32_t index : clusterIndices)
                        selectedCount += isSelected(selectedMask, index) ? 1 : 0;
                    const bool allPresent = selectedCount == clusterIndices.size();

                    const bool atLeastOnePresent = selectedCount > 0;

                    if (allPresent)
                    {
                        fullClusterNames.append(clusterName);
                    }
                    else if (atLeastOnePresent)
                    {
                        partialClusterNames.append(clusterName);
                    }
                }
                QString fullList = "";
                QString partialList = "";
                if (fullClusterNames.size() > 0)
                {
                    fullList = fullClusterNames.join("@$%%$@");
                }
                if (partialClusterNames.size() > 0)
                {
                    partialList = partialClusterNames.join("@$%%$@");
                }
                QString totalList = "";
                if (fullClusterNames.size() > 0 && partialClusterNames.size() > 0)
                {
                    totalList = fullList + "##%%$joinHere$%%##" + partialList;
                }
                else if (fullClusterNames.size() > 0)
                {
                    totalList = fullList + "##%%$joinHere$%%##";
                }
                else if (partialClusterNames.size() > 0)
                {
                    totalList = "##%%$joinHere$%%##" + partialList;
                }
                else
                {
                    totalList = "##%%$joinHere$%%##";
                }

                emit _chartWidget->getCommunicationObject().qt_js_setClusterMarks(totalList);
            }
        }
    }
}

namespace
{

QVariantMap createLeaf(const QString &name, const QString &color, int value)
{
    QVariantMap leaf;
    leaf.insert("name", name);
    leaf.insert("color", color);
    leaf.insert("value", value);
    return leaf;
}

QVariantList buildChartData(
    const std::map<std::pair<QString, QString>,
                   std::map<std::pair<QString, QString>, std::map<std::pair<QString, QString>, int>>> &fullhierarchyMap)
{
    // Convert the nested hierarchy map into the node structure expected by the D3 chart.
    QVariantList chartData;
    QVariantList topLevelNodes;

    for (const auto &topPair : fullhierarchyMap)
    {
        QVariantList middleLevelNodes;

        for (const auto &middlePair : topPair.second)
        {
            QVariantList bottomLevelNodes;

            for (const auto &bottomPair : middlePair.second)
            {
                bottomLevelNodes.append(createLeaf(bottomPair.first.first, bottomPair.first.second, bottomPair.second));
            }
            middleLevelNodes.append(createNode(middlePair.first.first, middlePair.first.second, bottomLevelNodes));
        }
        topLevelNodes.append(createNode(topPair.first.first, topPair.first.second, middleLevelNodes));
    }

    chartData.append(createNode("All", "white", topLevelNodes));
    return chartData;
}

} // namespace

void XSCClusterRankPlugin::computeHierarchy()
{
    auto topHierarchyDataset = _settingsAction.getHierarchyTopClusterDataset().getCurrentDataset();
    auto middleHierarchyDataset = _settingsAction.getHierarchyMiddleClusterDataset().getCurrentDataset();
    auto bottomHierarchyDataset = _settingsAction.getHierarchyBottomClusterDataset().getCurrentDataset();
    auto mainPointsDataset = _settingsAction.getMainPointsDataset().getCurrentDataset();

    if (topHierarchyDataset.isValid() && middleHierarchyDataset.isValid() && bottomHierarchyDataset.isValid() &&
        mainPointsDataset.isValid())
    {
        auto topHierarchyClusters = mv::data().getDataset<Clusters>(topHierarchyDataset.getDatasetId());
        auto middleHierarchyClusters = mv::data().getDataset<Clusters>(middleHierarchyDataset.getDatasetId());
        auto bottomHierarchyClusters = mv::data().getDataset<Clusters>(bottomHierarchyDataset.getDatasetId());
        auto mainPoints = mv::data().getDataset<Points>(mainPointsDataset.getDatasetId());

        if (!topHierarchyClusters.isValid() || !middleHierarchyClusters.isValid() ||
            !bottomHierarchyClusters.isValid() || !mainPoints.isValid())
            return;

        bool valid = topHierarchyClusters->getParent() == mainPoints &&
                     middleHierarchyClusters->getParent() == mainPoints &&
                     bottomHierarchyClusters->getParent() == mainPoints;

        if (valid)
        {
            std::map<QString, std::pair<QColor, int>> topHierarchyMap;
            std::map<QString, std::pair<QColor, int>> middleHierarchyMap;
            std::map<QString, std::pair<QColor, int>> bottomHierarchyMap;
            std::map<QString, std::pair<QString, QString>> hierarchyMap;

            const std::size_t pointCount = static_cast<std::size_t>(mainPoints->getNumPoints());
            std::vector<std::int32_t> topAssignment(pointCount, -1);
            std::vector<std::int32_t> middleAssignment(pointCount, -1);
            std::vector<std::int32_t> bottomAssignment(pointCount, -1);
            std::vector<QString> topNames;
            std::vector<QString> middleNames;
            std::vector<QString> bottomNames;

            auto updateClusterAssignments = [&](const auto &clusters, auto &assignments, auto &names, auto &colorMap)
            {
                for (const auto &cluster : clusters->getClusters())
                {
                    auto clusterName = cluster.getName();
                    const auto &clusterIndices = cluster.getIndices();
                    const auto clusterIndex = static_cast<std::int32_t>(names.size());
                    names.push_back(clusterName);
                    for (const auto index : clusterIndices)
                    {
                        if (static_cast<std::size_t>(index) < pointCount)
                            assignments[static_cast<std::size_t>(index)] = clusterIndex;
                    }
                    auto clusterColor = cluster.getColor();
                    if (clusterColor.isValid())
                    {
                        colorMap.emplace(clusterName, std::make_pair(QColor(clusterColor.name()),
                                                                     static_cast<int>(clusterIndices.size())));
                    }
                    else
                    {
                        colorMap.emplace(clusterName,
                                         std::make_pair(QColor("grey"), static_cast<int>(clusterIndices.size())));
                    }
                }
            };

            updateClusterAssignments(topHierarchyClusters, topAssignment, topNames, topHierarchyMap);
            updateClusterAssignments(middleHierarchyClusters, middleAssignment, middleNames, middleHierarchyMap);
            updateClusterAssignments(bottomHierarchyClusters, bottomAssignment, bottomNames, bottomHierarchyMap);

            // Preserve ascending point-index overwrite order without storing a map node
            // and three QStrings for every populated point.
            for (std::size_t point = 0; point < pointCount; ++point)
            {
                const auto topIndex = topAssignment[point];
                const auto middleIndex = middleAssignment[point];
                const auto bottomIndex = bottomAssignment[point];
                if (topIndex < 0 && middleIndex < 0 && bottomIndex < 0)
                    continue;

                const QString bottomName =
                    bottomIndex >= 0 ? bottomNames[static_cast<std::size_t>(bottomIndex)] : QString();
                const QString middleName =
                    middleIndex >= 0 ? middleNames[static_cast<std::size_t>(middleIndex)] : QString();
                const QString topName = topIndex >= 0 ? topNames[static_cast<std::size_t>(topIndex)] : QString();
                hierarchyMap[bottomName].first = middleName;
                hierarchyMap[bottomName].second = topName;
            }

            std::vector<std::int32_t>().swap(topAssignment);
            std::vector<std::int32_t>().swap(middleAssignment);
            std::vector<std::int32_t>().swap(bottomAssignment);

            std::map<std::pair<QString, QString>,
                     std::map<std::pair<QString, QString>, std::map<std::pair<QString, QString>, int>>>
                finalHierarchyMap;

            for (const auto &[bottom, middleTop] : hierarchyMap)
            {
                auto middle = middleTop.first;
                auto top = middleTop.second;
                std::pair<QString, QString> topPair = std::make_pair(top, topHierarchyMap[top].first.name());
                std::pair<QString, QString> middlePair =
                    std::make_pair(middle, middleHierarchyMap[middle].first.name());
                std::pair<QString, QString> bottomPair =
                    std::make_pair(bottom, bottomHierarchyMap[bottom].first.name());

                finalHierarchyMap[topPair][middlePair][bottomPair] = bottomHierarchyMap[bottom].second;
            }

            _dataForChart = buildChartData(finalHierarchyMap);

            convertDataAndUpdateChart();
        }
        else
        {
            qDebug() << "top, middle and bottom hierarchy datasets are not children of main points dataset";
        }
    }
    else
    {
    }
}

void XSCClusterRankPlugin::convertDataAndUpdateChart()
{

    _dropWidget->setShowDropIndicator(false);
    if (!_dataForChart.isEmpty())
    {
        QJsonDocument doc = QJsonDocument::fromVariant(QVariant::fromValue(_dataForChart));
        {
            QString jsonString = doc.toJson(QJsonDocument::Compact);

            if (!jsonString.isEmpty() && jsonString != "")
            {

                emit _chartWidget->getCommunicationObject().qt_js_setDataAndPlotInJS(jsonString);
                hierarchyStrokeforSelected();
            }
            else
            {
                qDebug() << "Json string is empty";
            }
        }
    }
    else
    {
        qDebug() << "Data is empty";
    }
}

QJsonObject XSCClusterRankPlugin::createJsonTree(std::map<QString, int> speciesSelectedIndicesCounter)
{
    QJsonObject tree;
    if (speciesSelectedIndicesCounter.empty())
        return tree;

    std::vector<float> values;
    std::vector<QString> leafNames;
    values.reserve(speciesSelectedIndicesCounter.size());
    leafNames.reserve(speciesSelectedIndicesCounter.size());

    for (const auto &[name, value] : speciesSelectedIndicesCounter)
    {
        values.push_back(static_cast<float>(value));
        leafNames.push_back(name);
    }

    // A single species is already a complete tree; fastcluster requires at least two leaves.
    if (leafNames.size() == 1)
    {
        tree.insert("color", "#000000");
        tree.insert("hastrait", true);
        tree.insert("iscollapsed", false);
        tree.insert("branchLength", 1.0);
        tree.insert("mean", 0.0);
        tree.insert("name", leafNames.front());
        return tree;
    }

    const int leafCount = static_cast<int>(leafNames.size());
    const int clusteringMethod = HCLUST_METHOD_SINGLE;
    std::unique_ptr<double[]> distances(_settingsAction.condensedDistanceMatrix(values));
    std::vector<int> merge(static_cast<std::size_t>(2 * (leafCount - 1)));
    std::vector<double> height(static_cast<std::size_t>(leafCount - 1));
    hclust_fast(leafCount, distances.get(), clusteringMethod, merge.data(), height.data());

    const std::string newick = _settingsAction.mergeToNewick(merge.data(), leafCount);
    const QString formattedTree = _settingsAction.createJsonTreeFromNewick(QString::fromStdString(newick), leafNames);
    tree = QJsonDocument::fromJson(formattedTree.toUtf8()).object();
    return tree;
}
void XSCClusterRankPlugin::publishClusterOrder(const QString &orderedClusters)
{
    _settingsAction.getClusterOrder().setString(orderedClusters);
}

void XSCClusterRankPlugin::publishRightClickCluster(const QString &orderedClusters)
{
    _settingsAction.getRightClickedCluster().setString("");
    _settingsAction.getRightClickedCluster().setString(orderedClusters);
}

void XSCClusterRankPlugin::publishSelection(const std::vector<QString> &selectedIDs, const QString &topHselectedIDs)
{
    auto clusterDataset = _settingsAction.getHierarchyBottomClusterDataset().getCurrentDataset();
    auto pointsDataset = _settingsAction.getMainPointsDataset().getCurrentDataset();
    std::vector<std::uint32_t> selectedIndices;

    if (clusterDataset.isValid() && pointsDataset.isValid())
    {
        bool isValid = false;
        isValid = clusterDataset->getParent().getDatasetId() == pointsDataset->getId();

        QList<QString> list;
        for (const auto &id : selectedIDs)
        {
            list.append(id);
        }

        QVariant variant = QVariant::fromValue(list);
        _settingsAction.getSelectedClusterNames().setVariant(variant);

        if (isValid)
        {

            if (!selectedIDs.empty())
            {

                auto rawData = mv::data().getDataset<Clusters>(clusterDataset.getDatasetId());
                if (!rawData.isValid())
                {
                    qDebug() << "Selected cluster dataset could not be loaded";
                    return;
                }
                const auto clusters = rawData->getClusters();
                if (clusters.size() > 0)
                {
                    for (auto cluster : clusters)
                    {
                        auto clusterName = cluster.getName();
                        if (std::find(selectedIDs.begin(), selectedIDs.end(), clusterName) != selectedIDs.end())
                        {
                            auto clusterIndices = cluster.getIndices();
                            selectedIndices.insert(selectedIndices.end(), clusterIndices.begin(), clusterIndices.end());
                        }
                    }
                }
            }
            _pauseSelectionEvent = true;
            ignoreOwnSelectionEcho();
            _settingsAction.getTopSelectedHierarchyStatus().setString(topHselectedIDs);
            // need to trigger remove table selection event first
            _settingsAction.getRemoveTableSelection().trigger();
            pointsDataset->setSelectionIndices(selectedIndices);
            mv::events().notifyDatasetDataSelectionChanged(pointsDataset);
            _settingsAction.getStatusChangedAction().setString("M");
            _pauseSelectionEvent = false;
        }
        else
        {
            qDebug() << "Datasets not valid";
        }
    }

    else
    {
        qDebug() << "Datasets not valid";
    }

    const auto filterTreePicker = _settingsAction.getFilterEditTreeDataset().getCurrentDataset();
    const auto speciesPicker = _settingsAction.getSpeciesNamesDataset().getCurrentDataset();
    if (filterTreePicker.isValid() && speciesPicker.isValid() && !selectedIndices.empty())
    {
        const auto speciesDataset = mv::data().getDataset<Clusters>(speciesPicker.getDatasetId());
        auto treeDataset = mv::data().getDataset<XSCTree>(filterTreePicker.getDatasetId());
        if (speciesDataset.isValid() && treeDataset.isValid())
        {
            const auto speciesSelectedIndicesCounter =
                countSelectedByCluster(speciesDataset->getClusters(), selectedIndices);
            if (!speciesSelectedIndicesCounter.empty())
            {
                treeDataset->setTreeData(createJsonTree(speciesSelectedIndicesCounter));
                events().notifyDatasetDataChanged(treeDataset);
                _settingsAction.getGeneNamesConnection().setString("");
            }
        }
        else
        {
            qDebug() << "Selected species or tree dataset could not be loaded";
        }
    } // The work above can take a moment on large selections; the echo of the click is delivered after this function
    // returns, so the period during which it is ignored starts again here.
    ignoreOwnSelectionEcho();
}

void XSCClusterRankPlugin::ignoreOwnSelectionEcho()
{
    _ignoreOwnSelectionEcho = true;
    const quint64 generation = ++_ownSelectionGeneration;

    // The reset is a timer event: it is processed after the selection events that are already queued, so the echo of
    // the click is still recognised even when the application was busy for a while. A newer click restarts the period
    // (generation).
    QTimer::singleShot(600, this,
                       [this, generation]()
                       {
                           if (generation == _ownSelectionGeneration)
                           {
                               _ignoreOwnSelectionEcho = false;
                           }
                       });
}
QString XSCClusterRankPlugin::getCurrentDataSetID() const
{
    if (_currentDataSet.isValid())
        return _currentDataSet->getId();
    else
        return QString{};
}
void XSCClusterRankPlugin::fromVariantMap(const QVariantMap &variantMap)
{
    ViewPlugin::fromVariantMap(variantMap);

    mv::util::variantMapMustContain(variantMap, "CSCCR:Cross-Species Comparison Cluster Rank Settings");
    _settingsAction.fromVariantMap(variantMap["CSCCR:Cross-Species Comparison Cluster Rank Settings"].toMap());
}

QVariantMap XSCClusterRankPlugin::toVariantMap() const
{
    QVariantMap variantMap = ViewPlugin::toVariantMap();

    _settingsAction.insertIntoVariantMap(variantMap);

    return variantMap;
}

// =============================================================================
// Plugin Factory
// =============================================================================

XSCClusterRankPluginFactory::XSCClusterRankPluginFactory()
{
    setIconByName("sitemap");
}

ViewPlugin *XSCClusterRankPluginFactory::produce()
{
    return new XSCClusterRankPlugin(this);
}

mv::DataTypes XSCClusterRankPluginFactory::supportedDataTypes() const
{
    DataTypes supportedTypes;
    supportedTypes.append(PointType);
    return supportedTypes;
}

mv::gui::PluginTriggerActions XSCClusterRankPluginFactory::getPluginTriggerActions(const mv::Datasets &datasets) const
{
    PluginTriggerActions pluginTriggerActions;
    bool isValidDataset = false;
    const auto getPluginInstance = [this]() -> XSCClusterRankPlugin *
    { return dynamic_cast<XSCClusterRankPlugin *>(plugins().requestViewPlugin(getKind())); };

    const auto numberOfDatasets = datasets.count();

    if (numberOfDatasets == 1 && PluginFactory::areAllDatasetsOfTheSameType(datasets, PointType))
    {

        auto dataset = datasets.first();
        auto children = dataset->getChildren({ClusterType}, false);
        if (children.size() > 1)
        {
            isValidDataset = true;
        }

        if (isValidDataset)
        {
            auto pluginTriggerAction = new PluginTriggerAction(
                const_cast<XSCClusterRankPluginFactory *>(this), this, "Cross-Species Comparison Cluster Rank View",
                "Cross-Species Comparison Cluster Rank visualization", StyledIcon("sitemap"),
                [this, getPluginInstance, datasets](PluginTriggerAction &pluginTriggerAction) -> void
                {
                    for (auto dataset : datasets)
                        getPluginInstance()->loadData(Datasets({dataset}));
                });

            pluginTriggerActions << pluginTriggerAction;
        }
    }

    return pluginTriggerActions;
}
