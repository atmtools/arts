add_library(geodesy STATIC
  geodetic.cpp
  irregular_spherical_grid.cpp
)

target_link_libraries(geodesy PUBLIC matpack legendre)
target_include_directories(geodesy PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
