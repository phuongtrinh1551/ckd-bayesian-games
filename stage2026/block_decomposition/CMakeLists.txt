
cmake_minimum_required(VERSION 3.8)

project(sdmsBlock VERSION 0.1 LANGUAGES C CXX)

#-- compiler
# if(NOT CMAKE_BUILD_TYPE) # Set the build type
#     set(CMAKE_BUILD_TYPE "Release" CACHE STRING
#         "Choose the type of build, options are: Debug Release RelWithDebInfo."
#     FORCE)
# endif(NOT CMAKE_BUILD_TYPE)
message(STATUS "=== Build type: ${CMAKE_BUILD_TYPE}")

set(SOURCES
    simple_sat_program.cc
    simple_sat_program.hpp
    ast_adapted.hpp
    ast.hpp
    error_handler.hpp
    parser_def.hpp
    printer.hpp
    helper.hpp
    helper.cpp
    generator.hpp
    generator.cpp
    dfs.hpp
    dfs.cpp
    GomoryHu.cpp
    min_cut.hpp
    min_cut.cpp
    parser.hpp
    parser.cpp
    printer.hpp
    two_players_bayesian_game.hpp
    two_players_bayesian_game.cpp
    bayesian_game_interface.hpp
    bayesian_game_solver.hpp
    bayesian_game_solver.cpp
    cp_bg_solver.cpp
    cp_bg_solver.hpp
    #block_decomposition.hpp
    #block_decomposition.cpp
    block_decomposition_using_sat.cpp
    block_decomposition_using_sat.hpp
)
#-- executable	
#add_executable(sdmsBlock ${SOURCES})

#target_link_libraries(sdmsBlock ${Boost_LIBRARIES} ${CPLEX_LIBRARIES})
add_library(sdmsBlock ${SOURCES})
