cmake_minimum_required(VERSION 3.16)
project(SchrodingerSolver LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

set(OUTPUT_DIR "${PROJECT_SOURCE_DIR}/output")
file(MAKE_DIRECTORY "${OUTPUT_DIR}")

file(GLOB SOURCES CONFIGURE_DEPENDS "${PROJECT_SOURCE_DIR}/src/*.cpp")
add_executable(schrodinger_solver ${SOURCES})

target_include_directories(schrodinger_solver PRIVATE "${PROJECT_SOURCE_DIR}/include")

if(MSVC)
    target_compile_options(schrodinger_solver PRIVATE /W4)
else()
    target_compile_options(schrodinger_solver PRIVATE -Wall -Wextra)
endif()

target_compile_definitions(schrodinger_solver PRIVATE "OUTPUT_DIR=\"${OUTPUT_DIR}\"")

# `cmake --build build --target run`: compila y ejecuta el solver
add_custom_target(run
    COMMAND $<TARGET_FILE:schrodinger_solver>
    DEPENDS schrodinger_solver
    WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}"
    USES_TERMINAL
    COMMENT "Running SchrodingerSolver"
)

# Uso:
# cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
# cmake --build build --target run
