# Keep the format dependency portable too. No algorithm or format changes.
file(READ "${SOURCE}/CMakeLists.txt" _cmake)
string(REPLACE "add_compile_options(-march=native)" "# Compiler target architecture baseline." _cmake "${_cmake}")
file(WRITE "${SOURCE}/CMakeLists.txt" "${_cmake}")
