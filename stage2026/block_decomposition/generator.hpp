#include <iostream>
#include <cstdlib>
#include <vector>
#include "helper.hpp"
#include "cp_bg_solver.hpp"

std::vector<std::vector<float>> generate_random_occ(int n, int p, int a, int b, int nb_blocks, float alpha, int seed);

std::vector<std::vector<float>> generate_random_rewards(int n, int p, int a, int b, int nb_blocks, float alpha, int seed);

void normalize(std::vector<std::vector<float>> occ);

cpBgSolver generate_random_bg(int n, int p, int a, int b, int nb_blocks, float alpha, int seed);
