#pragma once

#include <iostream>
#include <memory>
#include "cp_bg_solver.hpp"
#include <climits> 
#include <cfloat>

#define debug_helper 0
#define scaling_constant 1e5

void populate(std::vector<std::vector<int>> & occ, cpBgSolver bg);

void print_occ(std::vector<std::vector<int>> occ);

void print_occ(std::vector<std::vector<float>> occ);

void print_modified_occ(std::vector<std::vector<int>> occ);

void print_modified_occ(std::vector<std::vector<float>> occ);

std::vector<std::vector<float>> unscale(std::vector<std::vector<int>> occ);

void helper_normalize(std::vector<std::vector<float>> & occ);

std::vector<std::vector<int>> deep_copy_occ(std::vector<std::vector<int>> & occ);

void do_cut(std::vector<std::vector<int>> & occ,std::vector<std::vector<int>> & edges_to_cut);

std::vector<std::vector<float>> normalize_int_to_float(std::vector<std::vector<int>> occ);
