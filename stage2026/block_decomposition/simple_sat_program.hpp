#pragma once

#ifndef SIMPLE_SAT_PROGRAM
#define SIMPLE_SAT_PROGRAM

#include "ortools/sat/cp_model.h"
#include "ortools/sat/boolean_problem.h"



std::map<int,int> decomposeUsingSat(const std::vector<std::vector<int>> costs, const int NP1, const int NP2, const int NB_BLOCK, int L_MAX, const int epsilon); 

#endif
