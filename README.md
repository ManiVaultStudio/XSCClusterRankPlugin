# XSC Cluster Rank Plugin

Displays species cluster hierarchies and supports ranking, cluster selection, and point subsampling for cross-species exploration.

## Build and test

This plugin is built from the source workspace with ManiVault Core and its declared Qt and data-plugin dependencies. Enable the workspace test option to build its GoogleTest suite and register it with CTest.

```powershell
cmake -S source -B build -DMV_BUILD_TESTING=ON
cmake --build build --config Release --target XSCClusterRankPlugin
ctest --test-dir build -R XSCClusterRankPluginStreamingApiGTest --output-on-failure
```

The streaming API contract test checks row-major view layout, row stride, and payload lifetime. ClusterRank unit tests cover all stored numeric element types, stratified sample-count accuracy, selected-matrix construction, and cluster membership mapping.

Run `cmake --build build --target lint_streaming_api` to check that requested plugin sources do not use legacy random-access point reads. The workspace `.clang-format` file defines the C++ formatting policy.

## License

This project is distributed under the GNU Lesser General Public License, version 3. See [LICENSE](LICENSE).
