# CMakeList.txt : CMake project for Simplex, include source and define
# project specific logic here.
#
cmake_minimum_required (VERSION 3.10)

# Enable Hot Reload for MSVC compilers if supported.
if (POLICY CMP0141)
  cmake_policy(SET CMP0141 NEW)
  set(CMAKE_MSVC_DEBUG_INFORMATION_FORMAT "$<IF:$<AND:$<C_COMPILER_ID:MSVC>,$<CXX_COMPILER_ID:MSVC>>,$<$<CONFIG:Debug,RelWithDebInfo>:EditAndContinue>,$<$<CONFIG:Debug,RelWithDebInfo>:ProgramDatabase>>")
endif()

project (Simplex)

find_package(Eigen3 REQUIRED)

# Add source to this project's executable.
add_executable (Simplex "src/Simplex.cpp" "src/Knapsack.cpp" "src/Gomory.cpp")

target_link_libraries(Simplex PRIVATE Eigen3::Eigen)

target_include_directories(Simplex PRIVATE "${CMAKE_SOURCE_DIR}/include")

if (CMAKE_VERSION VERSION_GREATER 3.12)
  set_property(TARGET Simplex PROPERTY CXX_STANDARD 20)
endif()

# TODO: Add tests and install targets if needed.
