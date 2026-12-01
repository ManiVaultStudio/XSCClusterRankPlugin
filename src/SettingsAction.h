#pragma once
#include "actions/Actions.h"
#include "actions/DatasetPickerAction.h"
#include "actions/VariantAction.h"
#include <QColor>
#include <QMessageBox>
#include <QString>
#include <QVariantMap>
#include <QWidget>
#include <actions/DecimalAction.h>
#include <actions/OptionAction.h>
#include <actions/OptionsAction.h>
#include <actions/ToggleAction.h>
#include <actions/WidgetAction.h>
#include <cstdint>
#include <map>
#include <memory>
#include <string>
#include <vector>
using namespace mv::gui;
class XSCClusterRankPlugin;

// Point data buffers and dimensions used when rebuilding sampled datasets.
struct PointDataStructChild
{

    std::vector<float> pointVector;
    int numPoints;
    int numDimensions;
    std::vector<QString> dimensionNames;
};
struct PointDataStructParent
{
    std::vector<float> pointVector;
    int numPoints;
    int numDimensions;
    std::vector<QString> dimensionNames;
};

/** Owns the plugin's dataset pickers, options, and sampling controls. */
class SettingsAction : public WidgetAction
{
  public:
  protected:
    class Widget : public mv::gui::WidgetActionWidget
    {
      public:
        Widget(QWidget *parent, SettingsAction *settingsAction);
    };

    QWidget *getWidget(QWidget *parent, const std::int32_t &widgetFlags) override
    {
        return new SettingsAction::Widget(parent, this);
    };

  public:
    SettingsAction(XSCClusterRankPlugin &plugin);

  public: // Action getters
    DatasetPickerAction &getMainPointsDataset()
    {
        return _mainPointsDataset;
    }
    DatasetPickerAction &getHierarchyTopClusterDataset()
    {
        return _hierarchyTopClusterDataset;
    }
    DatasetPickerAction &getHierarchyMiddleClusterDataset()
    {
        return _hierarchyMiddleClusterDataset;
    }
    DatasetPickerAction &getHierarchyBottomClusterDataset()
    {
        return _hierarchyBottomClusterDataset;
    }
    VariantAction &getSelectedClusterNames()
    {
        return _selectedClusterNamesVariant;
    }
    DatasetPickerAction &getSpeciesNamesDataset()
    {
        return _speciesNamesDataset;
    }
    DatasetPickerAction &getFilterEditTreeDataset()
    {
        return _filterEditTreeDataset;
    }
    StringAction &getGeneNamesConnection()
    {
        return _geneNamesConnection;
    }
    TriggerAction &getCreatePointSelectTree()
    {
        return _createPointSelectTree;
    }
    DatasetPickerAction &getEmbeddingDataset()
    {
        return _embeddingDataset;
    }
    OptionsAction &getTopHierarchyRelativeClusterCountInclusion()
    {
        return _topHierarchyRelativeClusterCountInclusion;
    }
    StringAction &getStatusChangedAction()
    {
        return _statusChangedAction;
    }
    TriggerAction &getRemoveTableSelection()
    {
        return _removeTableSelection;
    }
    TriggerAction &getSubsampleDataStart()
    {
        return _subsampleDataStart;
    }
    OptionAction &getSubsampleByLevel()
    {
        return _subsampleByLevel;
    }
    DecimalAction &getSubsamplePercentValue()
    {
        return _subsamplePercentValue;
    }
    ToggleAction &getSubsampleInplace()
    {
        return _subsampleInplace;
    }
    StringAction &getClusterOrder()
    {
        return _clusterOrder;
    }
    StringAction &getRightClickedCluster()
    {
        return _rightClickedCluster;
    }
    TriggerAction &getClearRightClickedCluster()
    {
        return _clearRightClickedCluster;
    }
    StringAction &getTopSelectedHierarchyStatus()
    {
        return _topSelectedHierarchyStatus;
    }

    // Data preparation helpers used by the chart and subsampling workflows.
    double *condensedDistanceMatrix(std::vector<float> &items);
    std::string mergeToNewick(int *merge, int numOfLeaves);
    QString createJsonTreeFromNewick(QString tree, std::vector<QString> leafNames);
    void populatePointDataParent(QString &datasetId, PointDataStructParent &pointDataValues);
    void populatePointDataChild(QString &datasetId, PointDataStructChild &pointDataValues);
    void populateClusterData(QString &datasetId, std::map<QString, std::pair<QColor, std::vector<int>>> &clusterMap);

  public: // Serialization
    /**
     * Load widget action from variant map
     * @param Variant map representation of the widget action
     */
    void fromVariantMap(const QVariantMap &variantMap) override;

    /**
     * Save widget action to variant map
     * @return Variant map representation of the widget action
     */
    QVariantMap toVariantMap() const override;

  protected:
    DatasetPickerAction _mainPointsDataset;
    DatasetPickerAction _hierarchyTopClusterDataset;
    DatasetPickerAction _hierarchyMiddleClusterDataset;
    DatasetPickerAction _hierarchyBottomClusterDataset;

    VariantAction _selectedClusterNamesVariant;
    DatasetPickerAction _speciesNamesDataset;
    DatasetPickerAction _filterEditTreeDataset;
    StringAction _geneNamesConnection;
    TriggerAction _createPointSelectTree;
    DatasetPickerAction _embeddingDataset;
    OptionsAction _topHierarchyRelativeClusterCountInclusion;
    StringAction _statusChangedAction;
    TriggerAction _removeTableSelection;
    TriggerAction _subsampleDataStart;
    OptionAction _subsampleByLevel;
    DecimalAction _subsamplePercentValue;
    ToggleAction _subsampleInplace;
    StringAction _clusterOrder;
    StringAction _rightClickedCluster;
    TriggerAction _clearRightClickedCluster;
    StringAction _topSelectedHierarchyStatus;
    std::unique_ptr<QMessageBox> _subsamplingPopupMessage;
};
