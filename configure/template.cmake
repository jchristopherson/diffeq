@PACKAGE_INIT@

include(CMakeFindDependencyMacro)
find_dependency(linalg REQUIRED)
find_dependency(OpenMP REQUIRED COMPONENTS Fortran)
find_dependency(autodiff CONFIG REQUIRED)

if(NOT TARGET "@PROJECT_NAME@::@PROJECT_NAME@")
  include("${CMAKE_CURRENT_LIST_DIR}/@PROJECT_NAME@-targets.cmake")
endif()