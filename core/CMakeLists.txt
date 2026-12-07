# Portable core engine: no platform or third-party dependencies.
add_library(latticer_core STATIC
  src/beams.cpp
  src/bvh.cpp
  src/distance_field.cpp
  src/field.cpp
  src/lattices.cpp
  src/layer_mesher.cpp
  src/mesh.cpp
  src/mesher.cpp
  src/paint.cpp
  src/pipeline.cpp
  src/recipe.cpp
  src/stochastic.cpp
  src/stl.cpp
  src/voronoi.cpp
)
target_include_directories(latticer_core PUBLIC include)
find_package(Threads REQUIRED)
target_link_libraries(latticer_core PUBLIC Threads::Threads)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  # -ffp-contract=off: identical float results in every code path, so mesh chunks that share a
  # grid edge compute bit-identical vertices (keeps streamed STL output watertight).
  target_compile_options(latticer_core PRIVATE -Wall -Wextra -ffp-contract=off)
endif()
