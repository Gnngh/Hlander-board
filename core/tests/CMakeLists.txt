add_executable(latticer_tests
  test_main.cpp
  test_mesh.cpp
  test_fields.cpp
  test_mesher.cpp
  test_pipeline.cpp
  test_lattices.cpp
  test_support.cpp
  test_voronoi.cpp
  test_stochastic.cpp
)
target_link_libraries(latticer_tests PRIVATE latticer_core)
add_test(NAME latticer_tests COMMAND latticer_tests)
