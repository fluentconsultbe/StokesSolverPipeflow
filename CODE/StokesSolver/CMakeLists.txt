# CMakeList.txt : CMake project for StokesSolver, include source and define
# project specific logic here.
#

# Add source to this project's executable.
add_executable (StokesSolver "StokesSolver.cpp" "StokesSolver.h" "Utilities/Plotting.h" "Utilities/operators.h")

if (CMAKE_VERSION VERSION_GREATER 3.12)
  set_property(TARGET StokesSolver PROPERTY CXX_STANDARD 20)
endif()

# TODO: Add tests and install targets if needed.
