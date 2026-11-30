# XSCClusterRankPlugin

A ManiVault view for examining genes through the cross-species cluster structure of their expression profiles. It builds a gene-wise hierarchical clustering from expression values, presents the resulting trees and summary statistics, and can compare a generated tree with a supplied `XSCTree` reference.

## Inputs and results

The view consumes point data, cluster data, and an `XSCTree` dataset. The code constructs gene-level trees from species expression profiles and provides a chart/table-oriented inspection workflow, including gene summaries and tree similarity information when a reference tree is available. Input compatibility depends on how species and expression dimensions are represented in the selected datasets.

## Follow the implementation

- [`src/XSCClusterRankPlugin.cpp`](src/XSCClusterRankPlugin.cpp): view lifecycle and input loading.
- [`src/SettingsAction.cpp`](src/SettingsAction.cpp): data preparation, clustering, Newick/tree conversion, and table model.
- [`src/ChartWidget.cpp`](src/ChartWidget.cpp): embedded tree chart.
- [`src/lib/Clustering/`](src/lib/Clustering/): bundled hierarchical-clustering implementation.
- [`CMakeLists.txt`](CMakeLists.txt): Qt/ManiVault requirements and XSCTreeData linkage.

## Build

Build with CMake 3.22+ in a ManiVault development environment with Qt 6 Widgets, WebEngineWidgets, and Concurrent; ManiVault Core, PointData, and ClusterData; and the `XSCTreeData` plugin available at build and runtime. The target requests C++17. `MV_CSCTD_INSTALL_DIR` can point to the installation containing XSCTreeData; `XSCTREEDATA_LINK_LIBRARY` can override its library path.

```powershell
cmake -S . -B build -DManiVault_INSTALL_DIR="C:/Path/To/ManiVault"
cmake --build build --config Release
```
