add_library(operators STATIC field_model.cc spectral_radiance_unit.cc)
target_link_libraries(operators PUBLIC rtepack path functional)
target_include_directories(operators PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
