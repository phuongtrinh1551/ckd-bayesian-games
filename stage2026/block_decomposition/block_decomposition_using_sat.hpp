#pragma once

#ifndef BLOCK_DECOMPOSITION_USING_SAT
#define BLOCK_DECOMPOSITION_USING_SAT

#include "bayesian_game_solver.hpp"
#include "two_players_bayesian_game.hpp"
#include "parser.hpp"
#include "cp_bg_solver.hpp"
#include "helper.hpp"
#include "generator.hpp"
#include "simple_sat_program.hpp"
#include "dfs.hpp"

#include "../decPOMDP/simultaneous/occupancy_state.hpp"
#include "../core/_module.hpp"
#include "../core/common.hpp"
#include "../decPOMDP/core/decision_rule.hpp"

#include <chrono>
#include <fstream>

#include <boost/archive/text_iarchive.hpp>
#include <boost/program_options.hpp>
#include <boost/timer/timer.hpp>


using block=std::vector<std::vector<float>>;

#define debug_main 1
#define debug_gomory_hu_main 0
#define solving_status_original 0
#define solving_status 0
#define debug_cut 1
#define scale_constant 1e5
#define debug_block_game 0
#define logging 0
#define generation 0
#define homogeneity_heuristic 0
#define verbose_decomp_using_sat 1
#define low_verbose_decomp_using_sat 1

#define TIMEOUT 60000

using namespace decPOMDP::simultaneous;
using namespace common;

inline map<int,Support> map_hist_int_p1;
inline map<int,Support> map_hist_int_p2;


inline map<Support,int> map_int_hist_p1;
inline map<Support,int> map_int_hist_p2;

cpBgSolver build_bg_from_problem_and_occ(Occupancy_State oState);


void print_matrix_int(std::vector<std::vector<int>> m, double c);

std::vector<std::pair<Occupancy_State,double>> decompose_using_sat(Occupancy_State oState, int NB_BLOCK, int L_MAX, int epsilon_block_decom=50);

#endif
