/*=============================================================================
  Copyright (c) 2016 Jilles Steeve Dibangoye
  ==============================================================================*/
#pragma once

#include "bayesian_game_interface.hpp"
#include "cp_bg_solver.hpp"
#include <boost/spirit/home/x3.hpp>

  namespace x3 = boost::spirit::x3;

  /**
   * @brief Namespace grouping all functions for parsing files.
   */
  namespace parser
  {

    std::shared_ptr<BayesianGameInterface> parse_file_bayesian(std::string);
    std::shared_ptr<cpBgSolver> parse_file_common_payoff_bg(std::string);
    std::shared_ptr<BayesianGameInterface> parse_file_normal_form(std::string filename);

  } // namespace parser
