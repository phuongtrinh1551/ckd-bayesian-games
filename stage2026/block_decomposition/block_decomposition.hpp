#include "bayesian_game_solver.hpp"
#include "two_players_bayesian_game.hpp"
#include "parser.hpp"
#include "GomoryHu.cpp"
#include "cp_bg_solver.hpp"
#include "min_cut.hpp"
#include "helper.hpp"
#include "dfs.hpp"
#include "generator.hpp"

#include "../decPOMDP/simultaneous/occupancy_state.hpp"
#include "../core/_module.hpp"
#include "../core/common.hpp"
#include "../decPOMDP/core/decision_rule.hpp"

#include <chrono>
#include <fstream>

#include <boost/archive/text_iarchive.hpp>
#include <boost/program_options.hpp>
#include <boost/timer/timer.hpp>

#include "../decPOMDP/core/support.hpp"

using block=std::vector<std::vector<float>>;

#define debug_main 1
#define debug_gomory_hu_main 1
#define solving_status_original 1
#define solving_status 1
#define debug_cut 1
#define scale_constant 1e5
#define debug_block_game 1
#define logging 1
#define generation 1
#define homogeneity_heuristic 1

#define TIMEOUT 60000


using namespace decPOMDP::simultaneous;
using namespace common;

map<std::pair<int,int>, float> mapCutHomogeneityValue;
map<int,Support> map_hist_int_p1;
map<int,Support> map_hist_int_p2;


map<Support,int> map_int_hist_p1;
map<Support,int> map_int_hist_p2;


void print_matrix_int(std::vector<std::vector<int>> m, double c);



/**
 * performs a min cut on a given graph, MODIFIES THE occupancy state POINTER accordingly 
 *
 * @param occ: the occupancy state 
 * @param graph_occ: the graph representation of the occupancy state
 * @param n: number of types for P1
 * @param p: number of types for P2
 * @param sol: a Gomory-Hu tree for graph_occ
 * @param error_cut: the tolerance error for cutting
 * @return loss (norm 1) in occupancy state  
 */
double performMinCut(std::vector<std::vector<int>> & occ, std::vector<std::vector<int>>graph_occ, int n, int p, std::vector<std::vector<int>> & sol, double error_cut);


/**
 * takes as input an occ and compute an homogeneity measure w.r.t. its blocks (cut already made) 
 *
 * @param occ: the occupancy state 
 * @returns: difference between biggest and smallest block
 */
float compute_homogeneity_mesure(std::vector<std::vector<int>> & occ);

/**
 * transforms a Gomory-Hu tree to proportionally give more importance to cutting edges that create uniform blocks 
 *
 * @param occ: the occupancy state 
 * @param ghtree: a Gomory-Hu tree 
 */
void enhanceGHTree(std::vector<std::vector<int>> & occ, std::vector<std::vector<int>>graph_occ, int n, int p, std::vector<std::vector<int>> & ghtree);



/**
 * computes a Gomory-Hu tree for a given graph, THEN CALLS MIN CUT to MODIFY the occupancy state POINTER  
 *
 * @param occ: the occupancy state 
 * @param error_cut: the tolerance error for cutting
 * @return loss (norm 1) in occupancy state  
 */

double buildGHTree(cpBgSolver bayesian_game,std::vector<vector<int>> & occ, double error_cut);

cpBgSolver build_bg_from_problem_and_occ(Occupancy_State oState);

std::vector<std::pair<Occupancy_State,double>> decompose_with_blocks(Occupancy_State oState,double error_cut);


