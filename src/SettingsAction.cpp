#include "QtTooltipKit.h"
#include "SettingsAction.h"
#include "XSCClusterRankPlugin.h"
#include "SelectedRows.h"
#include <QThreadPool>
#include <vector>
#include <numeric>
#include <QtConcurrent>
#include <iostream>
#include <algorithm>
#include <XSCTreeData/XSCTreeData.h>
#include "lib/Distance/annoylib.h"
#include "lib/Distance/kissrandom.h"
#include "lib/JSONnlohmann/json.hpp"
#include "lib/Clustering/fastcluster.h"
//#include "lib/NewickComparator/newick_comparator.h" //https://github.com/MaciejSurowiec/Maximum_agreement_subtree_problem
#include <stack>
#include <sstream>
#include <QString>
#include <cstdio>
#ifdef _WIN32
#include <execution>
#endif

#include <random>
#include <atomic>
#include <limits>
#include <QCoreApplication>
#include <QEventLoop>

namespace
{
template<typename PointDataset>
std::vector<float> streamSelectedColumn(const PointDataset& dataset, const std::size_t dimension, const std::vector<std::uint64_t>& rows)
{
    std::vector<float> column;
    column.reserve(rows.size());
    dataset->visitColumns(dimension, 1, rows, [&column](const PointDataAccessView& view) {
        if (view.columns != 1)
            throw std::runtime_error("Point-data column visitor returned an unexpected shape");
        for (std::uint64_t row = 0; row < view.rows; ++row)
            column.push_back(xsc::detail::readPointAccessValue(view, row));
    });
    if (column.size() != rows.size())
        throw std::runtime_error("Point-data column visitor returned an unexpected number of selected values");
    return column;
}
}

bool areSameIgnoreOrder(const QStringList& list1, const QStringList& list2) {
    if (list1.size() != list2.size()) {
        return false;
    }

    QStringList sortedList1 = list1;
    QStringList sortedList2 = list2;

    std::sort(sortedList1.begin(), sortedList1.end());
    std::sort(sortedList2.begin(), sortedList2.end());

    return sortedList1 == sortedList2;
}




std::vector<int> convertToIntVector(const std::vector<uint32_t>& input, const std::uint64_t pointCount) {
    std::vector<int> output(input.size());
    std::transform(input.begin(), input.end(), output.begin(), [pointCount](const std::uint32_t value) {
        if (value >= pointCount || value > static_cast<std::uint32_t>(std::numeric_limits<int>::max()))
            throw std::out_of_range("Hierarchy cluster contains an unsupported point index");
        return static_cast<int>(value);
    });
    return output;
}
std::string jsonToNewick(const nlohmann::json& node, const std::vector<QString>& species) {
    std::string newick;
    if (node.contains("children")) {
        newick += "(";
        for (const auto& child : node["children"]) {
            newick += jsonToNewick(child, species) + ",";
        }
        newick = newick.substr(0, newick.size() - 1);  // Remove trailing comma
        newick += ")";
    }
    if (node.contains("name")) {
        std::string nodeName = node["name"].get<std::string>();
        auto it = std::find_if(species.begin(), species.end(), [&nodeName](const QString& str) {
            return str.compare(QString::fromStdString(nodeName)) == 0;
            });
        if (it != species.end()) {
            newick += std::to_string(std::distance(species.begin(), it) + 1);  // Indices start from 1
        }
    }
    return newick;
}

void printMap(const std::map<QString, std::map<QString, float>>& map) {
    for (const auto& outerPair : map) {
        //std::cout << "Cluster Name: " << outerPair.first.toStdString() << std::endl;
        for (const auto& innerPair : outerPair.second) {
            //std::cout << "    Gene Name: " << innerPair.first.toStdString() << ", Expression Value: " << innerPair.second << std::endl;
        }
    }
}
float calculateMean(const std::vector<float>& v) {
    if (v.empty())
        return 0.0f;

    
    float sum = 0.0f;
    #ifdef _WIN32
        sum = std::reduce(std::execution::par, v.begin(), v.end());
    #else
        sum = std::reduce( v.begin(), v.end());
    #endif

    float mean = sum / v.size();

    return mean;
}
struct Statistics {
    float mean; 
    float variance;
    float stdDeviation;
};

Statistics calculateStatistics(const std::vector<float>& numbers) {
    if (numbers.empty()) {
        return { 0.0, 0.0, 0.0 };
    }

    float sum = std::accumulate(numbers.begin(), numbers.end(), 0.0);
    float mean = sum / numbers.size();
    float sq_sum = std::inner_product(numbers.begin(), numbers.end(), numbers.begin(), 0.0);
    float variance = sq_sum / numbers.size() - mean * mean;
    float stdDeviation = std::sqrt(variance);

    return { mean, variance, stdDeviation };
}


std::string SettingsAction::mergeToNewick(int* merge, int numOfLeaves) {
    std::vector<std::string> labels(numOfLeaves);
    for (int i = 0; i < numOfLeaves; ++i) {
        labels[i] = std::to_string(i + 1);
    }

    std::stack<std::string> stack;

    for (int i = 0; i < 2 * (numOfLeaves - 1); i += 2) {
        int left = merge[i];
        int right = merge[i + 1];

        std::string leftStr;
        if (left < 0) {
            leftStr = labels[-left - 1];
        }
        else {
            leftStr = stack.top();
            stack.pop();
        }

        std::string rightStr;
        if (right < 0) {
            rightStr = labels[-right - 1];
        }
        else {
            rightStr = stack.top();
            stack.pop();
        }

        std::string merged = "(" + leftStr + "," + rightStr + ")";
        stack.push(merged);
    }

    return stack.top() + ";";
}
QString SettingsAction::createJsonTreeFromNewick(const QString& tree, const std::vector<QString>& leafNames)
{
    std::vector<std::string> names;
    names.reserve(leafNames.size());
    for (const auto& leafName : leafNames)
        names.push_back(leafName.toStdString());

    try {
        return QString::fromStdString(xsc::detail::parseNumericNewickTree(tree.toStdString(), names).dump(4));
    } catch (const std::exception& exception) {
        qWarning() << "Cannot display malformed cluster tree:" << exception.what();
        return {};
    }
}std::vector<double> SettingsAction::condensedDistanceMatrix(const std::vector<float>& items) {
    return xsc::detail::condensedAbsoluteDistanceMatrix(items);
}
/*
QVariant SettingsAction::createModelFromData(const QStringList& returnGeneList, const std::map<QString, std::map<QString, float>>& map,  const QString& treeDatasetId ,const float& treeSimilarityScore, const std::map<QString, std::vector<QString>>& geneCounter, const int& n) {

    if (returnGeneList.isEmpty() || map.empty()) {
        return QVariant();
    }

    QStandardItemModel* model = new QStandardItemModel();
    QStringList initColumnNames = { "ID",  "Variance", "Newick tree","Top "+QString::number(n)+" Appearances","Similarity with Reference Tree", "Standard Deviation","Grand Mean","Gene Apearance Species"};
    model->setHorizontalHeaderLabels(initColumnNames);
    int numOfSpecies = map.size();
    std::map<QString, std::map<QString, float>>::const_iterator it = map.begin();
    for (int i = 0 + initColumnNames.size(); i < numOfSpecies + initColumnNames.size(); i++, it++) {
        QString headerTitle = it->first;
        headerTitle.replace("_", " ");
        headerTitle = QString("Mean ") + headerTitle;
        model->setHorizontalHeaderItem(i, new QStandardItem(headerTitle));
    }
    

    std::map<QString, QString> newickTrees;
    for (auto gene : returnGeneList)
    {
        QList<QStandardItem*> row;
        std::vector<float> numbers;


        for (const auto& outerPair : map) {
            QString outerKey = outerPair.first;
            const std::map<QString, float>& innerMap = outerPair.second;
            try {
                numbers.push_back(innerMap.at(gene));
            }
            catch (const std::out_of_range& e) {
                numbers.push_back(0);
            }



        }

        const std::unordered_map<std::string, int> clusteringTypeMap = {
    {"Complete", HCLUST_METHOD_COMPLETE},
    {"Average", HCLUST_METHOD_AVERAGE},
    {"Median", HCLUST_METHOD_MEDIAN}
        };
        std::string clusteringTypecurrentText = "Single";  //"Single","Complete", "Average","Median"
        int opt_method = clusteringTypeMap.count(clusteringTypecurrentText) ? clusteringTypeMap.at(clusteringTypecurrentText) : HCLUST_METHOD_SINGLE;

        auto numOfLeaves = numOfSpecies;
        double* distmat = condensedDistanceMatrix(numbers);

        int* merge = new int[2 * (numOfLeaves - 1)];
        double* height = new double[numOfLeaves - 1];
        hclust_fast(numOfLeaves, distmat, opt_method, merge, height);
        std::string newick = mergeToNewick(merge, numOfLeaves);
        int totalChars = newick.length();
        //std::cout << "\nOriginal Newick format: " << newick << std::endl;
        //add gene and newick to newickTrees
        newickTrees.insert(std::make_pair(gene, QString::fromStdString(newick)));

        delete[] distmat;
        delete[] merge;
        delete[] height;

        Statistics stats = calculateStatistics(numbers);

        row.push_back(new QStandardItem(gene));
        row.push_back(new QStandardItem(QString::number(stats.variance)));
        row.push_back(new QStandardItem(""));
        QString key = gene;
        //qDebug() << "\n**Trying to find key:" << gene << "\n";
        auto it = geneCounter.find(key);
        if (it != geneCounter.end()) {
            QString value = QString::number((it->second).size()) + "/" + QString::number(numOfSpecies) + " Species";
            //qDebug() << "Key found. Value:" << value << "\n";
            row.push_back(new QStandardItem(value));
        }
        else {
            qDebug() << "Key "<< gene<<"not found.\n";
            row.push_back(new QStandardItem("N/A"));
        }


        row.push_back(new QStandardItem(QString::number(-1)));
        
        row.push_back(new QStandardItem(QString::number(stats.stdDeviation)));
        row.push_back(new QStandardItem(QString::number(stats.mean)));
        QString speciesGeneAppearancesComb;
        for (const auto& str : it->second) {
            if (!speciesGeneAppearancesComb.isEmpty()) {
                speciesGeneAppearancesComb += ";";
            }
            speciesGeneAppearancesComb += str;
        }

        row.push_back(new QStandardItem(speciesGeneAppearancesComb));
        for (auto numb : numbers)
        {
            row.push_back(new QStandardItem(QString::number(numb)));
        }

        // Create a new item for the vertical header
        //QStandardItem* verticalHeaderItem = new QStandardItem(QString::number(geneCounter[gene]));

        // Add the new item to the model's vertical header
       // model->setVerticalHeaderItem(model->rowCount(), verticalHeaderItem);

        // Add the row to the model
        model->appendRow(row);
    }

    //qDebug() << "***********Access location\n";
    //for (auto& pair : geneCounter) {
    //    std::cout << "Gene: " << pair.first.toStdString() << ", Count: " << pair.second << std::endl;
    //}

    //print newickTrees
    //for (auto& pair : newickTrees) {
    //    std::cout << "Gene: " << pair.first.toStdString() << ", Newick: " << pair.second.toStdString() << std::endl;
    //}



    //check which newick trees are exactly similar to "(((((((20,(((24,((25,9),(12,11))),(19,15)),(22,21))),((1,17),23)),((2,18),(8,6))),(14,10)),(3,16)),(7,5)),(13,4));" and add color "#00a2ed" to the genes
    // Define the target newick tree and color
    //std::string targetNewick = "((((((20,(((((18,24),(19,17)),16),(11,25)),(9,6))),(23,4)),((3,1),(15,(22,((13,2),7))))),(10,5)),(8,21)),(12,14));";
    QString targetColor = "#fdb900";
    std::string targetNewick="";
    QStringList fullTreeNames;

    //iterate std::map<QString, std::map<QString, float>> map and fill keys in std::vector<QString> leafNames 
    std::vector<QString> leafnames;
    for (const auto& outerPair : map) {
        leafnames.push_back(outerPair.first);
    }



    std::map<QString, std::pair<QString, float>> treeSimilarities;
    if (treeDatasetId != "")
    {
        auto fullTreeData = mv::data().getDataset<XSCTree>(treeDatasetId);
        if (fullTreeData.isValid())
        {
            fullTreeNames = fullTreeData->getTreeLeafNames();
            auto treeData = fullTreeData->getTreeData();

            QJsonDocument jsonDoc(treeData);
            auto temp = jsonDoc.toJson(QJsonDocument::Compact).toStdString();
            auto jsonTree = nlohmann::json::parse(temp);
            targetNewick = jsonToNewick(jsonTree, leafnames);
            targetNewick += ";";  // End of Newick string
        }

    }

    /*

    auto jsonTree = nlohmann::json::parse(jsonString);
    std::string targetNewick = jsonToNewick(jsonTree, leafnames);
    targetNewick += ";";  // End of Newick string

    */
    /*if (fullTreeNames.size()>0 && leafnames.size()>0 && targetNewick != "")
    {

   //convert  std::vector<QString> to QStringList leafnames
        QStringList copyleafNames;
        for (auto& leaf : leafnames) {
            copyleafNames.push_back(leaf);
        }

       

    if(areSameIgnoreOrder(fullTreeNames, copyleafNames)){
    // Iterate over the newickTrees map
    for (auto& pair : newickTrees) {
/*
        qDebug() << "\n*****************";
        qDebug() << "First tree: " << pair.second;
        qDebug() << "Second tree: " << QString::fromStdString(targetNewick);
        qDebug() << "*****************\n";
        */
        //add a ";" to the end of the string pair.second.toStdString()
        /*std::string modifiedNewick = pair.second.toStdString();
        

       const char* string1 = targetNewick.c_str();
       const char* string2 = modifiedNewick.c_str();
        
        //const char* string1 = "(((((((20,(((24,((25,9),(12,11))),(19,15)),(22,21))),(23,(1,17))),((2,18),(8,6))),(14,10)),(3,16)),(7,5)),(13,4));";
        //const char* string2 = "(((((((20,(((24,((25,9),(12,11))),(19,15)),(22,21))),((1,17),23)),((2,18),(8,6))),(14,10)),(16,3)),(7,5)),(13,4));";

    // Create two Tree objects
        Tree t1;
        Tree t2;

        // Change the standard input to read from the strings
        freopen("CON", "r", stdin);
        FILE* file1;
        FILE* file2;
        fopen_s(&file1, "file1.txt", "w");
        fputs(string1, file1);
        if (file1 != nullptr) {
            fclose(file1);
        }
        
        fopen_s(&file2, "file2.txt", "w");
        fputs(string2, file2);
        if (file1 != nullptr) {
            fclose(file2);
        }

        // Read tree structures from the strings
        freopen("file1.txt", "r", stdin);
        t1.CreateTree();
        freopen("file2.txt", "r", stdin);
        t2.CreateTree();

        // Calculate and print the similarity
        int sim = Calculate(&t1, &t2); // sim is the minimum number of leaves to remove to make the trees isomorphic
        
       /* qDebug() << "\n*****************\n"
            << "First tree: " << string1
            << "\nSecond tree: " << string2
            << "\nSimvalue: " << sim
            << "\n*****************\n"; */

        //qDebug()<<"\n****Simvalue: "<<sim<<"****\n";

        // If the current newick tree is the same as the target

        /*float similarity = 1.0 - static_cast<float>(sim) / static_cast<float>(numOfSpecies); //the similarity between two Newick trees,


        //insert pair.first modifiedNewick similarity to treeSimilarities
        std::pair<QString, float>  temp;
        temp.first = createJsonTreeFromNewick(QString::fromStdString(modifiedNewick), leafnames);
        temp.second = similarity;
        treeSimilarities.insert(std::make_pair(pair.first, temp));
        /*
         1.	Calculate(&t1, &t2) is a function that takes two trees in Newick format and returns the minimum number of leaves that need to be removed to make them isomorphic.
2.	sim is the result of this calculation.
3.	numOfSpeciesLeaves is presumably the total number of leaves in the tree (or in both trees if they have the same number of leaves).
4.	static_cast<float>(sim) / static_cast<float>(numOfSpeciesLeaves) calculates the proportion of leaves that need to be removed to make the trees isomorphic.
5.	1.0 - static_cast<float>(sim) / static_cast<float>(numOfSpeciesLeaves) then subtracts this proportion from 1 to give the proportion of leaves that do not need to be removed, which can be interpreted as a measure of similarity between the trees.
         if no leaves need to be removed (i.e., the trees are already isomorphic), sim will be 0, and the similarity will be 1.0. If all leaves need to be removed, sim will be equal to numOfSpeciesLeaves, and the similarity will be 0.
        */
        /*
        int x= (1-treeSimilarityScore)*numOfSpecies;
        
        if (sim <= x) {
            // Find the corresponding gene in the model
            QList<QStandardItem*> items = model->findItems(pair.first);
            for (auto& item : items) {
                // Get the row of the item
                int row = item->row();
                // Set the background color of each item in the row
                for (int i = 0; i < model->columnCount(); i++) {
                    QStandardItem* itemInRow = model->item(row, i);
                    if (itemInRow) {
                        itemInRow->setBackground(QBrush(QColor(targetColor)));
                    }
                }
            }
        }

        */
    /*}

}
    }

    //check which newick trees are the same and group them together
    /*
    std::map<QString, std::vector<QString>> clusteringMap;

    for (auto it = newickTrees.begin(); it != newickTrees.end(); ++it) {
        QString currentNewick = it->second;
        QString currentGene = it->first;
        if (clusteringMap.empty()) {
            clusteringMap[currentNewick] = { currentGene };
        }
        else {
            bool found = false;
            for (auto& cluster : clusteringMap) {
                QString clusterNewick = cluster.first;
                if (currentNewick == clusterNewick) {
                    cluster.second.push_back(currentGene);
                    found = true;
                    break;
                }
            }
            if (!found) {
                clusteringMap[currentNewick] = { currentGene };
            }
        }
    }
    */
    //QStringList colorCodes = {"#8dd3c7" ,"#ffffb3"}

    //colors
    // left right color codes https://encycolorpedia.com/00a2ed #ff5d12 and #00a2ed  or #0fb1e0 and #f04e1f
    //testing
    //clusteringMap[clusteringMap.begin()->first] = { "VSTM5", "REC8", "TPGS2" }; 
    //clusteringMap[(++clusteringMap.begin())->first] = { "FGD6", "ANGEL1","FANCC" };
    
    
    //print clusteringMap    '
    /*for (auto& cluster : clusteringMap) {
        QString newick = cluster.first;
        std::vector<QString> genes = cluster.second;

        if (genes.size() > 1) {
            std::cout << "Newick: " << newick.toStdString() << std::endl;
            std::cout << "Genes: ";
            for (auto& gene : genes) {
                std::cout << gene.toStdString() << ", ";
            }
            std::cout << std::endl;
        }

    }
    */
    /*
    QStringList colorCodes = { "#8dd3c7", "#ffffb3", "#bebada", "#fb8072", "#80b1d3", "#fdb462", "#b3de69", "#fccde5", "#d9d9d9", "#bc80bd", "#ccebc5", "#ffed6f", "#a6cee3", "#1f78b4", "#b2df8a", "#33a02c", "#fb9a99", "#e31a1c", "#fdbf6f", "#ff7f00", "#cab2d6", "#6a3d9a", "#ffff99", "#b15928" };
    int colorIndex = 0;
    for (auto& cluster : clusteringMap) {
        QString newick = cluster.first;
        std::vector<QString> genes = cluster.second;

        if (genes.size() > 1) {
            for (auto& gene : genes) {
                for (int i = 0; i < model->rowCount(); i++) {
                    if (model->item(i, 0)->text() == gene) {
                        for (int j = 0; j < model->columnCount(); j++) {
                            model->item(i, j)->setBackground(QBrush(QColor(colorCodes[colorIndex])));
                        }
                    }
                }
            }
            colorIndex = (colorIndex + 1) % colorCodes.size();
        }
    }

    */

    //based on first column string value from  model, update the 4th column vaLUE   from treeSimilarities
    /*for (int i = 0; i < model->rowCount(); i++) {
        QString gene = model->item(i, 0)->text();
        //qDebug() <<"Gene: " << gene;
        //qDebug() << "Tree Similarity: " << treeSimilarities[gene];
        auto it = treeSimilarities.find(gene);
        auto map = it->second;
        auto similarity = map.second;
        auto newick= map.first;

        if (it != treeSimilarities.end()) {

            model->item(i, 2)->setText(newick);
            model->item(i, 4)->setText(QString::number(similarity));
        }
    }



    return QVariant::fromValue(model);

}
*/
/*QVariant SettingsAction::findTopNGenesPerCluster(const std::map<QString, std::map<QString, float>>& map, int n, QString datasetId, float treeSimilarityScore) {
    
    if (map.empty() || n <= 0) {
        return QVariant();
    }

    QSet<QString> geneList;
    QStringList returnGeneList;
    std::map<QString, std::vector<QString>> geneAppearanceCounter;

    for (const auto& outerPair : map) {
        // Convert map to vector of pairs
        std::vector<std::pair<QString, float>> geneExpressionVec(outerPair.second.begin(), outerPair.second.end());

        // Sort the vector in descending order based on the expression value
        std::sort(geneExpressionVec.begin(), geneExpressionVec.end(), [](const auto& a, const auto& b) {
            return a.second > b.second;
        });

        // Add the top n genes to the geneList and initialize their count in geneAppearanceCounter
        for (int i = 0; i < std::min(n, static_cast<int>(geneExpressionVec.size())); ++i) {
            geneList.insert(geneExpressionVec[i].first);
        }
    }

    // Convert QSet<QString> geneList to QStringList returnGeneList
    returnGeneList = QStringList(geneList.begin(), geneList.end());

    // Increment count for each gene in geneList for the geneAppearanceCounter for top n genes
    for (const auto& outerPair : map) {
        // Convert map to vector of pairs
        std::vector<std::pair<QString, float>> geneExpressionVec(outerPair.second.begin(), outerPair.second.end());

        // Sort the vector in descending order based on the expression value
        std::sort(geneExpressionVec.begin(), geneExpressionVec.end(), [](const auto& a, const auto& b) {
            return a.second > b.second;
        });

        for (int i = 0; i < std::min(n, static_cast<int>(geneExpressionVec.size())); ++i) {
            // If geneExpressionVec[i].first is present in the key of geneAppearanceCounter, push the outerpair.first in the vector
            if (geneList.contains(geneExpressionVec[i].first)) {
                geneAppearanceCounter[geneExpressionVec[i].first].push_back(outerPair.first);
            }

        }
    }

    //qDebug() << "***********Insert location\n";
    //for (auto& pair : geneAppearanceCounter) {
    //    std::cout << "Gene: " << pair.first.toStdString() << ", Count: " << pair.second << std::endl;
    //}
    QVariant returnValue;
    //QVariant returnValue = createModelFromData(returnGeneList, map, datasetId, treeSimilarityScore, geneAppearanceCounter,n);

    return returnValue;
}
*/



SettingsAction::~SettingsAction()
{
    delete _subsamplingPopupMessage;
}

SettingsAction::SettingsAction(XSCClusterRankPlugin& XSCClusterRankPlugin) :
    WidgetAction(&XSCClusterRankPlugin, "XSCClusterRankPlugin Settings"),
    _XSCClusterRankPlugin(XSCClusterRankPlugin),
    _mainPointsDataset(this, "Main Points"),
    _hierarchyTopClusterDataset(this, "Top Hierarchy"),
    _hierarchyMiddleClusterDataset(this, "Middle Hierarchy"),
    _hierarchyBottomClusterDataset(this, "Bottom Hierarchy"),
    _selectedClusterNamesVariant(this, "Selected Cluster Names Variant"),
    //_filteredGeneNamesVariant(this, "Filtered Gene Names Variant"),
    //_updateButtonForGeneFiltering(this, "Filter Genes Trigger"),
    _speciesNamesDataset(this, "Species Names"),
    //_topNGenesFilter(this, "Top N Genes Filter"),
    _optionSelectionAction(*this),
    _referenceTreeDataset(this, "Reference Tree"),
    _filterEditTreeDataset(this, "Filter Tree"),
    _geneNamesConnection(this, "Gene Names Connection"),
    _createPointSelectTree(this, "Create Point Select Tree"),
    _embeddingDataset(this, "Low Dim Embedding"),
    _topHierarchyRelativeClusterCountInclusion(this, "Limit processing to the top-level clusters that meet this relative size."),
    _statusChangedAction(this, "Current hierarchy calculation status."),
    _removeTableSelection(this, "Remove Table Selection"),
    _clusterOrder(this, "Cluster Order"),
    _subsampleDataStart(this, "Subsample Data"),
    _subsampleByLevel(this, "Subsample By Level"),
    _subsamplePercentValue(this, "Percentage of points to keep when creating the sample."),
    _subsampleInplace(this, "Replace the current point dataset with sampled points."),
    _generateTreeDataFilesPerClusterStart(this, "Generate Tree Data Files Per Cluster"),
    _rightClickedCluster(this, "Right Clicked Cluster"),
    _clearRightClickedCluster(this, "Clear Right Clicked Cluster"),
    _topSelectedHierarchyStatus(this, "Top Selected Hierarchy Status")
    //_treeSimilarity(this, "Tree Similarity")
{
    setSerializationName("CSCCR:XSC Cluster Rank Settings");
    _mainPointsDataset.setSerializationName("CSCCR:MainPointsDataset");
    _embeddingDataset.setSerializationName("CSCCR:EmbeddingDataset");
    _topHierarchyRelativeClusterCountInclusion.setSerializationName("CSCCR:TopHierarchyRelativeClusterCountInclusion");
    _statusChangedAction.setSerializationName("CSCCR:StatusChangedAction");
    _hierarchyTopClusterDataset.setSerializationName("CSCCR:HierarchyTopClusterDataset");
    _hierarchyMiddleClusterDataset.setSerializationName("CSCCR:HierarchyMiddleClusterDataset");
    _hierarchyBottomClusterDataset.setSerializationName("CSCCR:HierarchyBottomClusterDataset");
    _selectedClusterNamesVariant.setSerializationName("CSCCR:SelectedClusterNamesVariant");
    //_filteredGeneNamesVariant.setSerializationName("CSCCR:FilteredGeneNamesVariant");
    //_updateButtonForGeneFiltering.setSerializationName("CSCCR:UpdateButtonForGeneFiltering");
    _speciesNamesDataset.setSerializationName("CSCCR:SpeciesNamesDataset");
    //_topNGenesFilter.setSerializationName("CSCCR:TopNGenesFilter");
    _referenceTreeDataset.setSerializationName("CSCCR:ReferenceTreeDataset");
    _filterEditTreeDataset.setSerializationName("CSCCR:FilterTreeDataset");
    _createPointSelectTree.setSerializationName("CSCCR:CreatePointSelectTreeTrigger");
    _geneNamesConnection.setSerializationName("CSCCR:GeneNamesConnection");
    _removeTableSelection.setSerializationName("CSCCR:RemoveTableSelection");
    _clusterOrder.setSerializationName("CSCCR:ClusterOrder");
    _rightClickedCluster.setSerializationName("CSCCR:RightClickedCluster");
    _clearRightClickedCluster.setSerializationName("CSCCR:ClearRightClickedCluster");
    _topSelectedHierarchyStatus.setSerializationName("CSCCR:TopSelectedHierarchyStatus");
    //_treeSimilarity.setSerializationName("CSCCR:TreeSimilarity");

    setText("XSC Cluster Rank Settings");
    _mainPointsDataset.setIconByName("database");
    qttooltipkit::set(_mainPointsDataset, tr("Main point dataset"), tr("Choose the cells assigned to the hierarchy. Use the same source for the cluster levels and scatterplot embedding."));
    qttooltipkit::set(_embeddingDataset, _embeddingDataset.text(), tr("Embedding of the same points. It is used to keep selections linked to the scatterplot."));
    qttooltipkit::set(_topHierarchyRelativeClusterCountInclusion, _topHierarchyRelativeClusterCountInclusion.text(), tr("Choose which top-level clusters are included when selected-cell counts are normalized."));
    qttooltipkit::set(_statusChangedAction, _statusChangedAction.text(), tr("Link status used to coordinate selection updates with GeneDetect."));
    qttooltipkit::set(_hierarchyTopClusterDataset, _hierarchyTopClusterDataset.text(), tr("Cluster dataset for the top level. It must belong to the selected point dataset."));
    qttooltipkit::set(_hierarchyMiddleClusterDataset, _hierarchyMiddleClusterDataset.text(), tr("Cluster dataset for the middle level. It must belong to the selected point dataset."));
    qttooltipkit::set(_hierarchyBottomClusterDataset, _hierarchyBottomClusterDataset.text(), tr("Cluster dataset for the leaf level. It must belong to the selected point dataset."));
    qttooltipkit::set(_selectedClusterNamesVariant, tr("Selected clusters"), tr("Cluster names shared with linked analysis views."));
    //_filteredGeneNamesVariant.setToolTip("Filtered Gene Names Variant");
    //_updateButtonForGeneFiltering.setToolTip("Filter Genes Trigger");
    qttooltipkit::set(_speciesNamesDataset, _speciesNamesDataset.text(), tr("Species clusters used to summarize how many selected cells belong to each species."));
    qttooltipkit::set(_filterEditTreeDataset, _filterEditTreeDataset.text(), tr("Species tree that receives the selected-cell counts for GeneDetect."));
    qttooltipkit::set(_createPointSelectTree, _createPointSelectTree.text(), tr("Send the current point selection to the species tree and update GeneDetect."));
    //_topNGenesFilter.setToolTip("Top N Genes Filter");
    //_topNGenesFilter.initialize(1, 100, 10);
    qttooltipkit::set(_referenceTreeDataset, _referenceTreeDataset.text(), tr("Reference species tree used to order species in the hierarchy view."));
    qttooltipkit::set(_geneNamesConnection, _geneNamesConnection.text(), tr("Gene selection shared with GeneDetect."));
    qttooltipkit::set(_clusterOrder, _clusterOrder.text(), tr("Current cluster order used by the hierarchy chart."));
    qttooltipkit::set(_rightClickedCluster, _rightClickedCluster.text(), tr("Cluster most recently opened from the chart."));
    qttooltipkit::set(_clearRightClickedCluster, _clearRightClickedCluster.text(), tr("Clear the current chart cluster highlight."));
    qttooltipkit::set(_topSelectedHierarchyStatus, _topSelectedHierarchyStatus.text(), tr("Selected top-level hierarchy item shared with GeneDetect."));
    _topSelectedHierarchyStatus.setString("");
    qttooltipkit::set(_removeTableSelection, _removeTableSelection.text(), tr("Remove Table Selection"));
    qttooltipkit::set(_subsampleDataStart, _subsampleDataStart.text(), tr("Create a smaller dataset from the chosen hierarchy level."));
    qttooltipkit::set(_subsampleByLevel, _subsampleByLevel.text(), tr("Choose whether to sample top, middle, or leaf clusters."));
    qttooltipkit::set(_subsamplePercentValue, _subsamplePercentValue.text(), tr("Percentage of points to keep from each selected cluster."));
    qttooltipkit::set(_subsampleInplace, _subsampleInplace.text(), tr("Replace the current point dataset with sampled points instead of adding a separate dataset."));
    qttooltipkit::set(_generateTreeDataFilesPerClusterStart, _generateTreeDataFilesPerClusterStart.text(), tr("Export one tree-data file for each cluster."));
    //_treeSimilarity.setToolTip("Tree Similarity");
   // _treeSimilarity.initialize(0.0, 1.0, 1.0, 2);
    _subsamplePercentValue.initialize(1.00, 100.00, 15.00, 2);
    _rightClickedCluster.setString("");
    _subsampleByLevel.initialize(QStringList{ "Top","Middle","Bottom" }, "Bottom");
    _subsampleInplace.setChecked(true);
    _mainPointsDataset.setFilterFunction([this](mv::Dataset<DatasetImpl> dataset) -> bool {
        return dataset->getDataType() == PointType;
        });
    _embeddingDataset.setFilterFunction([this](mv::Dataset<DatasetImpl> dataset) -> bool {
        return dataset->getDataType() == PointType;
        });
    _hierarchyTopClusterDataset.setFilterFunction([this](mv::Dataset<DatasetImpl> dataset) -> bool {
        return dataset->getDataType() == ClusterType;
        });
    _hierarchyMiddleClusterDataset.setFilterFunction([this](mv::Dataset<DatasetImpl> dataset) -> bool {
        return dataset->getDataType() == ClusterType;
        });

    _hierarchyBottomClusterDataset.setFilterFunction([this](mv::Dataset<DatasetImpl> dataset) -> bool {
        return dataset->getDataType() == ClusterType;
        });

    _speciesNamesDataset.setFilterFunction([this](mv::Dataset<DatasetImpl> dataset) -> bool {
        return dataset->getDataType() == ClusterType;
        });
    _filterEditTreeDataset.setFilterFunction([this](mv::Dataset<DatasetImpl> dataset) -> bool {
        return dataset->getDataType() == XSCTreeType;
        });
    _referenceTreeDataset.setFilterFunction([this](mv::Dataset<DatasetImpl> dataset) -> bool {
        return dataset->getDataType() == XSCTreeType;
        });
    const auto filterTreedatasetUpdate = [this]() -> void {};
    connect(&_filterEditTreeDataset, &DatasetPickerAction::currentIndexChanged, this, filterTreedatasetUpdate);
    const auto referenceTreedatasetUpdate = [this]() -> void {};
    connect(&_referenceTreeDataset, &DatasetPickerAction::currentIndexChanged, this, referenceTreedatasetUpdate);
    const auto hierarchyTopClusterDatasetUpdate = [this]() -> void
        {

        };
    connect(&_hierarchyTopClusterDataset, &DatasetPickerAction::currentIndexChanged, this, hierarchyTopClusterDatasetUpdate);

    const auto hierarchyMiddleClusterDatasetUpdate = [this]() -> void
        {

        };
    connect(&_hierarchyMiddleClusterDataset, &DatasetPickerAction::currentIndexChanged, this, hierarchyMiddleClusterDatasetUpdate);



    const auto hierarchyBottomClusterDatasetUpdate = [this]() -> void
        {

        };
    connect(&_hierarchyBottomClusterDataset, &DatasetPickerAction::currentIndexChanged, this, hierarchyBottomClusterDatasetUpdate);



    _subsamplingPopupMessage = new QMessageBox();
    _subsamplingPopupMessage->setIcon(QMessageBox::Information);
    _subsamplingPopupMessage->setWindowTitle("Preparing cluster data");
    _subsamplingPopupMessage->setText("Selecting a representative sample");
    _subsamplingPopupMessage->setInformativeText(
        "This window closes when the sample is ready."
    );
    _subsamplingPopupMessage->setTextFormat(Qt::RichText); // Enable rich text formatting
    _subsamplingPopupMessage->setTextInteractionFlags(Qt::TextBrowserInteraction); // Enable link interaction
    _subsamplingPopupMessage->setStandardButtons(QMessageBox::NoButton);
    _subsamplingPopupMessage->setModal(true);

    //const auto filteredGeneNamesVariantUpdate = [this]() -> void
    //    {

    //    };
    //connect(&_filteredGeneNamesVariant, &VariantAction::changed, this, filteredGeneNamesVariantUpdate);

    const auto selectedClusterNamesVariantUpdate = [this]() -> void
        {

        };
    connect(&_selectedClusterNamesVariant, &VariantAction::changed, this, selectedClusterNamesVariantUpdate);

    const auto updateGenerateTreeDataFilesPerClusterStart = [this]() -> void
        {
            updateButtonTriggeredForTreeCreation();
        };
    connect(&_generateTreeDataFilesPerClusterStart, &TriggerAction::triggered, this, updateGenerateTreeDataFilesPerClusterStart);


    const auto updateSubsampleDataStart = [this]() -> void {
        _subsampleDataStart.setDisabled(true);
        auto mainPointsDataset = _mainPointsDataset.getCurrentDataset();
        auto mainPointsDatasetId = mainPointsDataset->getId();
        auto speciesNamesDataset = _speciesNamesDataset.getCurrentDataset();
        auto topHierarchyDataset = _hierarchyTopClusterDataset.getCurrentDataset();
        auto middleHierarchyDataset = _hierarchyMiddleClusterDataset.getCurrentDataset();
        auto bottomHierarchyDataset = _hierarchyBottomClusterDataset.getCurrentDataset();

        if (!speciesNamesDataset.isValid() || !mainPointsDataset.isValid() || !topHierarchyDataset.isValid() || !middleHierarchyDataset.isValid() || !bottomHierarchyDataset.isValid()) {
            qDebug() << "Datasets not valid! Cannot perform subsample operation. Select all datasets.";
            _subsampleDataStart.setDisabled(false);

            return;
        }

        auto start = std::chrono::high_resolution_clock::now();
        auto subsampleLevel = _subsampleByLevel.getCurrentText();
        auto subsamplePercent = _subsamplePercentValue.getValue();
        auto subsampleInplace = _subsampleInplace.isChecked();
        auto mainPointsData = mv::data().getDataset<Points>(mainPointsDataset->getId());
        auto topLevelData = mv::data().getDataset<Clusters>(topHierarchyDataset->getId());
        auto middleLevelData = mv::data().getDataset<Clusters>(middleHierarchyDataset->getId());
        auto bottomLevelData = mv::data().getDataset<Clusters>(bottomHierarchyDataset->getId());

        auto tophierarchyClusters = topLevelData->getClusters();
        auto middlehierarchyClusters = middleLevelData->getClusters();
        auto bottomhierarchyClusters = bottomLevelData->getClusters();
        auto mainPointsDimensions = mainPointsData->getDimensionNames();
        auto mainPointsNumofDims = mainPointsData->getNumDimensions();
        auto mainPointsNumofPoints = mainPointsData->getNumPoints();

        if (!std::isfinite(subsamplePercent) || subsamplePercent <= 0.0 || subsamplePercent > 100.0 || mainPointsNumofPoints == 0 ||
            mainPointsNumofPoints > static_cast<std::uint64_t>(std::numeric_limits<int>::max())) {
            qWarning() << "Cannot subsample an empty dataset, an invalid percentage, or a dataset outside the supported index range.";
            auto end = std::chrono::high_resolution_clock::now();
            std::chrono::duration<double> elapsed = end - start;
            qDebug() << "Elapsed time: " << elapsed.count() << " seconds";
            _subsampleDataStart.setDisabled(false);
            return;
        }

        const auto maxNumOfPointsRequiredbySampling = static_cast<std::uint64_t>(std::floor(
            static_cast<long double>(subsamplePercent) * static_cast<long double>(mainPointsNumofPoints) / 100.0L));
        qDebug() << "Total indices in the dataset:" << mainPointsNumofPoints;
        qDebug() << "Number of points that will be generated by sampling should be less than or equal to:" << maxNumOfPointsRequiredbySampling;
        _subsamplingPopupMessage->show();
        std::map<QString, std::vector<int>> selectedhierarchyIndicesMap;

        try {
            if (subsampleLevel == "Top") {
                for (auto& cluster : tophierarchyClusters) {
                    auto clusterIndices = cluster.getIndices();
                    selectedhierarchyIndicesMap[cluster.getName()] = convertToIntVector(clusterIndices, mainPointsNumofPoints);
                }
            }
            else if (subsampleLevel == "Middle") {
                for (auto& cluster : middlehierarchyClusters) {
                    auto clusterIndices = cluster.getIndices();
                    selectedhierarchyIndicesMap[cluster.getName()] = convertToIntVector(clusterIndices, mainPointsNumofPoints);
                }
            }
            else if (subsampleLevel == "Bottom") {
                for (auto& cluster : bottomhierarchyClusters) {
                    auto clusterIndices = cluster.getIndices();
                    selectedhierarchyIndicesMap[cluster.getName()] = convertToIntVector(clusterIndices, mainPointsNumofPoints);
                }
            }
            else {
                qDebug() << "Invalid subsample level. Cannot perform subsampling.";
                _subsamplingPopupMessage->hide();
                _subsampleDataStart.setDisabled(false);
                return;
            }
        }
        catch (const std::exception& exception) {
            qWarning() << "Cannot subsample invalid hierarchy point indices:" << exception.what();
            _subsamplingPopupMessage->hide();
            _subsampleDataStart.setDisabled(false);
            return;
        }
        qDebug() << "Number of clusters in the hierarchy:" << selectedhierarchyIndicesMap.size();

        std::vector<int> finalIndices;
        std::random_device rd;
        std::mt19937 g(rd());
        qDebug() << "Shuffling and selecting points for subsampling...";
        std::vector<std::size_t> clusterSizes;
        clusterSizes.reserve(selectedhierarchyIndicesMap.size());
        for (const auto& [key, indices] : selectedhierarchyIndicesMap)
            clusterSizes.push_back(indices.size());
        const auto sampleCounts = xsc::detail::stratifiedSampleCounts(clusterSizes, subsamplePercent);
        std::size_t clusterIndex = 0;
        for (const auto& [key, val] : selectedhierarchyIndicesMap) {
            auto indices = val;
            std::shuffle(indices.begin(), indices.end(), g);
            const auto count = sampleCounts[clusterIndex++];
            finalIndices.insert(finalIndices.end(), indices.begin(), indices.begin() + count);
        }
        if (finalIndices.empty()) {
            qWarning() << "No points were available in the selected hierarchy level.";
            _subsamplingPopupMessage->hide();
            _subsampleDataStart.setDisabled(false);
            return;
        }
        auto finalIndicesSize = finalIndices.size();
        if (finalIndicesSize > static_cast<std::size_t>(std::numeric_limits<int>::max()) ||
            mainPointsNumofDims == 0 ||
            mainPointsNumofDims > static_cast<std::size_t>(std::numeric_limits<int>::max()) ||
            finalIndicesSize > std::vector<float>().max_size() / mainPointsNumofDims) {
            qWarning() << "The selected dataset exceeds the supported subsampling dimensions.";
            _subsamplingPopupMessage->hide();
            _subsampleDataStart.setDisabled(false);
            return;
        }
        std::vector<std::uint64_t> selectedPointRows;
        selectedPointRows.reserve(finalIndicesSize);
        for (const int pointIndex : finalIndices) {
            if (pointIndex < 0 || static_cast<std::uint64_t>(pointIndex) >= mainPointsNumofPoints) {
                qWarning() << "Selected hierarchy indices contain a point outside the source dataset.";
                _subsamplingPopupMessage->hide();
                _subsampleDataStart.setDisabled(false);
                return;
            }
            selectedPointRows.push_back(static_cast<std::uint64_t>(pointIndex));
        }
        qDebug() << "Subsampling process started please wait...";
        qDebug() << finalIndicesSize << " indices will be generated by subsampling.";
        std::map<QString, std::map<QString, std::pair<QColor, std::vector<int>>>> childrenClusterDatasets;
        std::map<QString, PointDataStructChild> childrenPointDatasets;
        std::map<QString, PointDataStructParent> parentPointDataset;
        PointDataStructParent parentPointDataValues;
        parentPointDataValues.numPoints = static_cast<int>(finalIndicesSize);
        parentPointDataValues.numDimensions = static_cast<int>(mainPointsNumofDims);
        parentPointDataValues.dimensionNames = mainPointsDimensions;
        std::vector<float> parentPointVector(finalIndicesSize * mainPointsNumofDims);
        qDebug() << "Parent point dataset created.";
        const auto populateSelectedMatrix = [&](const auto& pointDataset, const std::size_t dimensionCount, std::vector<float>& matrix) {
            std::vector<std::size_t> dimensions(dimensionCount);
            std::iota(dimensions.begin(), dimensions.end(), std::size_t{ 0 });
            std::atomic<bool> readSucceeded{ true };
            QThreadPool readPool;
            const auto workerCount = std::max(1, std::min({ QThread::idealThreadCount(), static_cast<int>(dimensionCount), 4 }));
            readPool.setMaxThreadCount(workerCount);
            constexpr std::size_t dimensionsPerBatch = 4;
            for (std::size_t batchStart = 0; batchStart < dimensions.size(); batchStart += dimensionsPerBatch) {
                const auto batchEnd = std::min(dimensions.size(), batchStart + dimensionsPerBatch);
                std::vector<std::size_t> batch(dimensions.begin() + batchStart, dimensions.begin() + batchEnd);
                QtConcurrent::blockingMap(&readPool, batch, [&](const std::size_t dimension) {
                    try {
                        const auto column = streamSelectedColumn(pointDataset, dimension, selectedPointRows);
                        if (!xsc::detail::copySelectedColumn(column, dimension, dimensionCount, matrix))
                            readSucceeded.store(false, std::memory_order_relaxed);
                    } catch (...) {
                        readSucceeded.store(false, std::memory_order_relaxed);
                    }
                });
                QCoreApplication::processEvents(QEventLoop::ExcludeUserInputEvents);
                if (!readSucceeded.load(std::memory_order_relaxed))
                    return false;
            }
            return true;
        };
        if (!populateSelectedMatrix(mainPointsData, mainPointsNumofDims, parentPointVector)) {
            qWarning() << "Failed to stream selected rows from the parent points dataset.";
            _subsamplingPopupMessage->hide();
            _subsampleDataStart.setDisabled(false);
            return;
        }
        qDebug() << "Parent point dataset populated.";
        parentPointDataValues.pointVector = parentPointVector;
        parentPointDataset.insert(std::make_pair(mainPointsDatasetId, parentPointDataValues));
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
                    auto clusters = clusterData->getClusters();
                    for (auto& cluster : clusters)
                    {
                        auto clusterIndices = cluster.getIndices();
                        auto clusterColor = cluster.getColor();
                        auto clusterName = cluster.getName();
                        //map indices position that are present from finalIndices to the cluster indices
                        std::vector<int> clusterIndicesSelected = xsc::detail::selectedOutputRowsForCluster(finalIndices, clusterIndices);
                        clusterMap.insert(std::make_pair(clusterName, std::make_pair(clusterColor, clusterIndicesSelected)));


                    }
                    
                    childrenClusterDatasets.insert(std::make_pair(idVal, clusterMap));
                }
                else if (child->getDataType() == PointType)
                {
                    PointDataStructChild pointDataValues;
                    auto childData = mv::data().getDataset<Points>(idVal);
                    auto childNumofDims = childData->getNumDimensions();
                    if (childNumofDims == 0 || childNumofDims > static_cast<std::size_t>(std::numeric_limits<int>::max()) ||
                        finalIndicesSize > std::vector<float>().max_size() / childNumofDims) {
                        qWarning() << "Child points dataset dimensions exceed the supported subsampling shape:" << child->getGuiName();
                        _subsamplingPopupMessage->hide();
                        _subsampleDataStart.setDisabled(false);
                        return;
                    }
                    pointDataValues.numPoints = static_cast<int>(finalIndicesSize);
                    pointDataValues.numDimensions = static_cast<int>(childNumofDims);
                    pointDataValues.dimensionNames = childData->getDimensionNames();
                    std::vector<float> pointVector(finalIndicesSize * childNumofDims);
                    if (childNumofDims > static_cast<std::size_t>(std::numeric_limits<int>::max()) ||
                        !populateSelectedMatrix(childData, childNumofDims, pointVector)) {
                        qWarning() << "Failed to stream selected rows from child points dataset:" << child->getGuiName();
                        _subsamplingPopupMessage->hide();
                        _subsampleDataStart.setDisabled(false);
                        return;
                    }
                    pointDataValues.pointVector = pointVector;
                    childrenPointDatasets.insert(std::make_pair(idVal, pointDataValues));
                }
                qDebug() << "Child dataset processed.";
            }
        }
        
        qDebug() << "Number of children cluster datasets: " << childrenClusterDatasets.size();
        qDebug() << "Number of children point datasets: " << childrenPointDatasets.size();
        if (subsampleInplace) {
            qDebug() << "Replacing points inplace.";
            qDebug() << "Replacing parent point dataset inplace.";
            populatePointDataParent(mainPointsDatasetId, parentPointDataValues);
            qDebug() << "Replacing children point datasets inplace.";
            
            for (auto& childData : childrenPointDatasets)
            {
                QString dataId = childData.first;
                PointDataStructChild dataValues = childData.second;
                populatePointDataChild(dataId, dataValues);
            }
            qDebug() << "Replacing children cluster datasets inplace.";
            
            for (auto& childData : childrenClusterDatasets)
            {
                QString dataId = childData.first;
                std::map<QString, std::pair<QColor, std::vector<int>>> dataValues = childData.second;
                populateClusterData(dataId, dataValues);
            }
            qDebug() << "Inplace subsampling completed.";
        }
        else {
            qDebug() << "Creating new datasets for subsampled data.";
            //create parentPointDataset then children point datasets then childrencluster datasets
            qDebug() << "Creating parent point dataset.";
            auto parentDataset = mv::data().createDataset("Points", mainPointsDataset->getGuiName() + "_subsampled");
            events().notifyDatasetAdded(parentDataset);
            QString parentID = parentDataset->getId();
            qDebug() << "Populating parent point dataset.";
            populatePointDataParent(parentID, parentPointDataValues);
            qDebug() << "Creating children point datasets.";
            for (auto& childData : childrenPointDatasets)
            {
                QString dataId = childData.first;
                PointDataStructChild dataValues = childData.second;
                auto childDataset = mv::data().createDataset("Points", dataId + "_subsampled", parentDataset);
                events().notifyDatasetAdded(childDataset);
                QString childID = childDataset->getId();
                populatePointDataChild(childID, dataValues);
            }
            qDebug() << "Creating children cluster datasets.";
            for (auto& childData : childrenClusterDatasets)
            {
                QString dataId = childData.first;
                std::map<QString, std::pair<QColor, std::vector<int>>> dataValues = childData.second;
                auto childDataset = mv::data().createDataset("Clusters", dataId + "_subsampled", parentDataset);
                events().notifyDatasetAdded(childDataset);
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
        }
        qDebug() << "Subsampling process: elapsed time:" << elapsed.count() << " seconds";
        _subsampleDataStart.setDisabled(false);
        };


    connect(&_subsampleDataStart, &TriggerAction::triggered, this, updateSubsampleDataStart);






    _mainPointsDataset.setDefaultWidgetFlags(DatasetPickerAction::WidgetFlag::ComboBox);
    _embeddingDataset.setDefaultWidgetFlags(DatasetPickerAction::WidgetFlag::ComboBox);
    _topHierarchyRelativeClusterCountInclusion.setDefaultWidgetFlags(OptionsAction::ComboBox || OptionsAction::File);
    _statusChangedAction.setDefaultWidgetFlags(StringAction::WidgetFlag::LineEdit);
    _hierarchyTopClusterDataset.setDefaultWidgetFlags(DatasetPickerAction::WidgetFlag::ComboBox);
    _hierarchyMiddleClusterDataset.setDefaultWidgetFlags(DatasetPickerAction::WidgetFlag::ComboBox);
    _hierarchyBottomClusterDataset.setDefaultWidgetFlags(DatasetPickerAction::WidgetFlag::ComboBox);
    _selectedClusterNamesVariant.setDefaultWidgetFlags(StringAction::WidgetFlag::LineEdit);
    //_filteredGeneNamesVariant.setDefaultWidgetFlags(StringAction::WidgetFlag::LineEdit);
    //_updateButtonForGeneFiltering.setDefaultWidgetFlags(TriggerAction::WidgetFlag::IconText);
    _speciesNamesDataset.setDefaultWidgetFlags(DatasetPickerAction::WidgetFlag::ComboBox);
    //_topNGenesFilter.setDefaultWidgetFlags(IntegralAction::WidgetFlag::SpinBox | IntegralAction::WidgetFlag::Slider);
    _referenceTreeDataset.setDefaultWidgetFlags(DatasetPickerAction::WidgetFlag::ComboBox);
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
    _subsamplePercentValue.setDefaultWidgetFlags(DecimalAction::WidgetFlag::SpinBox | DecimalAction::WidgetFlag::Slider);
    _subsampleInplace.setDefaultWidgetFlags(ToggleAction::CheckBox );
    _generateTreeDataFilesPerClusterStart.setDefaultWidgetFlags(TriggerAction::WidgetFlag::IconText);
    //_treeSimilarity.setDefaultWidgetFlags(DecimalAction::WidgetFlag::SpinBox | DecimalAction::WidgetFlag::Slider);
    _statusChangedAction.setString("M");
}


void SettingsAction::populatePointDataParent(QString& datasetId, PointDataStructParent& pointDataValues)
{
    auto pointDataset = mv::data().getDataset<Points>(datasetId);

    if (pointDataset.isValid())
    {
        pointDataset->setSelectionIndices({});
        if (pointDataValues.pointVector.size() > 0 && pointDataValues.numPoints > 0 && pointDataValues.numDimensions > 0) {

            pointDataset->setData(pointDataValues.pointVector.data(), pointDataValues.numPoints, pointDataValues.numDimensions);
            pointDataset->setDimensionNames(pointDataValues.dimensionNames);
            mv::events().notifyDatasetDataChanged(pointDataset);
        }
    }
}

void SettingsAction::populatePointDataChild(QString& datasetId, PointDataStructChild& pointDataValues)
{
    auto pointDataset = mv::data().getDataset<Points>(datasetId);

    if (pointDataset.isValid())
    {
        pointDataset->setSelectionIndices({});
        if (pointDataValues.pointVector.size() > 0 && pointDataValues.numPoints > 0 && pointDataValues.numDimensions > 0) {

            pointDataset->setData(pointDataValues.pointVector.data(), pointDataValues.numPoints, pointDataValues.numDimensions);
            pointDataset->setDimensionNames(pointDataValues.dimensionNames);
            mv::events().notifyDatasetDataChanged(pointDataset);
        }
    }
}


void SettingsAction::populateClusterData(QString& datasetId, std::map<QString, std::pair<QColor, std::vector<int>>>& clusterMap)
{

    auto colorDataset = mv::data().getDataset<Clusters>(datasetId);
    if (colorDataset.isValid())
    {
        colorDataset->getClusters() = QVector<Cluster>();
        for (const auto& pair : clusterMap)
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
void SettingsAction::updateButtonTriggeredForTreeCreation()
{

}

SettingsAction::Widget::Widget(QWidget* parent, SettingsAction* SettingsAction) :
    WidgetActionWidget(parent, SettingsAction)
{ }

SettingsAction::OptionSelectionAction::Widget::Widget(QWidget* parent, OptionSelectionAction* optionSelectionAction) :
    WidgetActionWidget(parent, optionSelectionAction)
{ }

inline SettingsAction::OptionSelectionAction::OptionSelectionAction(SettingsAction& SettingsAction) :
    GroupAction(nullptr, "XSCGeneDetectPluginOptionSelectionAction"),
    _settingsAction(SettingsAction)
{
    setText("Options");
    setIcon(mv::util::StyledIcon("wrench"));
    //addAction(&_settingsAction.getMainPointsDataset());
    //addAction(&_settingsAction.getHierarchyTopClusterDataset());
    //addAction(&_settingsAction.getHierarchyMiddleClusterDataset());
    //addAction(&_settingsAction.getHierarchyBottomClusterDataset());
    //addAction(&_settingsAction.getSpeciesNamesDataset());
   ///addAction(&_settingsAction.getReferenceTreeDataset());
   // addAction(&_settingsAction.getSelectedClusterNames());
    //addAction(&_settingsAction.getFilteredGeneNames());
    //addAction(&_settingsAction.getTopNGenesFilter());
   // addAction(&_settingsAction.getUpdateButtonForGeneFiltering());
   
}


void SettingsAction::fromVariantMap(const QVariantMap& variantMap)
{
    WidgetAction::fromVariantMap(variantMap);

    const auto restoreDataset = [&variantMap](mv::gui::DatasetPickerAction& picker) {
        const auto saved = variantMap.value(picker.getSerializationName()).toMap();
        if (saved.isEmpty())
            return;
        picker.mv::gui::WidgetAction::fromVariantMap(saved);
        picker.setCurrentDataset(saved.value(QStringLiteral("Value")).toString());
    };
    restoreDataset(_mainPointsDataset);
    restoreDataset(_embeddingDataset);
    _topHierarchyRelativeClusterCountInclusion.fromParentVariantMap(variantMap);
    _statusChangedAction.fromParentVariantMap(variantMap);
    restoreDataset(_hierarchyTopClusterDataset);
    restoreDataset(_hierarchyMiddleClusterDataset);
    restoreDataset(_hierarchyBottomClusterDataset);
    _selectedClusterNamesVariant.fromParentVariantMap(variantMap);
    //_filteredGeneNamesVariant.fromParentVariantMap(variantMap);
    //_updateButtonForGeneFiltering.fromParentVariantMap(variantMap);
    //_topNGenesFilter.fromParentVariantMap(variantMap);
    restoreDataset(_speciesNamesDataset);
    restoreDataset(_filterEditTreeDataset);
    _createPointSelectTree.fromParentVariantMap(variantMap);
    restoreDataset(_referenceTreeDataset);
    _geneNamesConnection.fromParentVariantMap(variantMap);
    _removeTableSelection.fromParentVariantMap(variantMap);
    _clusterOrder.fromParentVariantMap(variantMap);
    _rightClickedCluster.fromParentVariantMap(variantMap);
    _clearRightClickedCluster.fromParentVariantMap(variantMap);
    _topSelectedHierarchyStatus.fromParentVariantMap(variantMap);
    //_treeSimilarity.fromParentVariantMap(variantMap);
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
    //_filteredGeneNamesVariant.insertIntoVariantMap(variantMap);
    //_updateButtonForGeneFiltering.insertIntoVariantMap(variantMap);
    //_topNGenesFilter.insertIntoVariantMap(variantMap);
    _speciesNamesDataset.insertIntoVariantMap(variantMap);
    _referenceTreeDataset.insertIntoVariantMap(variantMap);
    _geneNamesConnection.insertIntoVariantMap(variantMap);
    _filterEditTreeDataset.insertIntoVariantMap(variantMap);
    _createPointSelectTree.insertIntoVariantMap(variantMap);
    _removeTableSelection.insertIntoVariantMap(variantMap);
    _clusterOrder.insertIntoVariantMap(variantMap);
    _rightClickedCluster.insertIntoVariantMap(variantMap);
    _clearRightClickedCluster.insertIntoVariantMap(variantMap);
    _topSelectedHierarchyStatus.insertIntoVariantMap(variantMap);
    //_treeSimilarity.insertIntoVariantMap(variantMap);
    return variantMap;
}
