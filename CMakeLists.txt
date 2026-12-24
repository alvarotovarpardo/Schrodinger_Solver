cmake_minimum_required(VERSION 3.16)
project(SchrodingerSolver LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

set(OUTPUT_DIR ${PROJECT_SOURCE_DIR}/output)
file(MAKE_DIRECTORY ${OUTPUT_DIR})

file(GLOB SOURCES CONFIGURE_DEPENDS ${PROJECT_SOURCE_DIR}/src/*.cpp)
add_executable(schrodinger_solver ${SOURCES})

target_include_directories(schrodinger_solver PRIVATE ${PROJECT_SOURCE_DIR}/include)
target_compile_options(schrodinger_solver PRIVATE $<IF:$<CXX_COMPILER_ID:MSVC>,/W4,-Wall;-Wextra>)
target_compile_definitions(schrodinger_solver PRIVATE OUTPUT_DIR="${OUTPUT_DIR}")

# Python for plotting
find_package(Python3 COMPONENTS Interpreter REQUIRED)

# `cmake --build build --target run`: runs the solver and then the plots
add_custom_target(run
    COMMAND $<TARGET_FILE:schrodinger_solver>
    COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/python/plot_results.py
            ${OUTPUT_DIR}/results_N_20.dat ${OUTPUT_DIR}
    COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/python/plot_convergence.py
            ${OUTPUT_DIR}/convergence.dat ${OUTPUT_DIR}
    DEPENDS schrodinger_solver
    WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
    USES_TERMINAL
    COMMENT "Solving BVP and generating plots"
)

# cmake -S . -B build
# cmake --build build --target run