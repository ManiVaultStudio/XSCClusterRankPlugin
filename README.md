# XSCClusterRankPlugin

A ManiVault view for exploring a three-level cluster hierarchy over point data. It renders an interactive icicle chart, maps chart selections back to the source point dataset, writes selected-cell counts into an `XSCTree` dataset, and can create a subsampled dataset while preserving child point and cluster data.

## Inputs and results

The view uses a point dataset with top-, middle-, and bottom-level cluster datasets. An optional point embedding links selection updates, and a species cluster dataset plus an `XSCTree` target enable the selected-cell summary action. Subsampling can replace the source data or create a separate dataset.

## Follow the implementation

- [`src/XSCClusterRankPlugin.cpp`](src/XSCClusterRankPlugin.cpp): view lifecycle and input loading.
- [`src/SettingsAction.cpp`](src/SettingsAction.cpp): data preparation, clustering, Newick/tree conversion, and table model.
- [`src/ChartWidget.cpp`](src/ChartWidget.cpp): embedded tree chart.
- [`src/lib/Clustering/`](src/lib/Clustering/): bundled hierarchical-clustering implementation.
- [`CMakeLists.txt`](CMakeLists.txt): Qt/ManiVault requirements and XSCTreeData linkage.

## Build

Build with CMake 3.22+ in a ManiVault development environment with Qt 6 Widgets and WebEngineWidgets; ManiVault Core, PointData, and ClusterData; and the `XSCTreeData` plugin available at build and runtime. The target requires at least C++17; linked ManiVault targets may require a newer standard. `MV_CSCTD_INSTALL_DIR` can point to the installation containing XSCTreeData; `XSCTREEDATA_LINK_LIBRARY` can override its library path.

```powershell
cmake -S . -B build -DManiVault_INSTALL_DIR="C:/Path/To/ManiVault"
cmake --build build --config Release
```
