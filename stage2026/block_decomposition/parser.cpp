/*=============================================================================
Copyright (C) 2016 Jilles Steeve Dibangoye
==============================================================================*/

#include "two_players_bayesian_game.hpp"
#include "cp_bg_solver.hpp"

#include <boost/spirit/home/x3.hpp>
#include <boost/fusion/include/io.hpp>
#include <boost/config/warning_disable.hpp>

#include <regex>
#include <string>
#include <fstream>
#include <iostream>
#include <limits>

  namespace parser
  {

    std::shared_ptr<BayesianGameInterface> parse_file_bayesian(std::string filename)
    {

      auto split = [](const std::string chaine, char delimiteur)
      {
        std::vector<std::string> elements;
        std::stringstream ss(chaine);
        std::string sousChaine;
        while (getline(ss, sousChaine, delimiteur))
        {
          elements.push_back(sousChaine);
        }
        return elements;
      };
      std::shared_ptr<TwoPlayersBayesianGame> game;
      if (regex_match(filename, std::regex(".*\\.byg$")) || regex_match(filename, std::regex(".*\\.BYG$")))
      {
        game = std::make_shared<TwoPlayersBayesianGame>(TwoPlayersBayesianGame());
      }
      else
      {
        return nullptr; // right way ?
      }
      std::ifstream inputFile(filename);
      if (!inputFile)
      {
	std::cout << "problem with input file";
	std::exit(1);
      }
      std::string line;
      getline(inputFile, line);
      std::vector<std::string> lineElements(split(line, ' '));

      // get problem dimensions
      game->setTypeNumbers(lineElements);

      std::vector<int> typesNumbers = game->getTypesNumbers();

      getline(inputFile, line);
      lineElements = split(line, ' ');
      game->setGameDimensions(lineElements);
      std::vector<int> matrixDimensions = game->getGameDimensions();

      // get payoffMatrix
      // *2 because there are two players, both with potential different
      // payoff functions !!
      for (int i = 0; i < typesNumbers[0] * typesNumbers[1] * matrixDimensions[0] * 2; i++)
      {
        getline(inputFile, line);
        lineElements = split(line, ' ');
        game->addPayoffLine(lineElements);
      }
      // get joint probabilities
      for (int i = 0; i < typesNumbers[0]; i++)
      {
        getline(inputFile, line);
        lineElements = split(line, ' ');
        game->addJointTypeProbabilities(lineElements);
      }

      return game;
    }





    ////////////////////////////////////////////////////////////////////
    ///
    ///
    ///
    ///
    ///
    ///
    ///
    ///////////////////////////////////////////////////////////////////////
    
    std::shared_ptr<cpBgSolver> parse_file_common_payoff_bg(std::string filename)
    {

      auto split = [](const std::string chaine, char delimiteur)
      {
        std::vector<std::string> elements;
        std::stringstream ss(chaine);
        std::string sousChaine;
        while (getline(ss, sousChaine, delimiteur))
        {
          elements.push_back(sousChaine);
        }
        return elements;
      };
      std::shared_ptr<cpBgSolver> game;
      if (regex_match(filename, std::regex(".*\\.byg$")) || regex_match(filename, std::regex(".*\\.BYG$")))
      {
        game = std::make_shared<cpBgSolver>(cpBgSolver(2));
      }
      else
      {
        return nullptr; // right way ?
      }
      std::ifstream inputFile(filename);
      if (!inputFile)
      {
	std::cout << "problem with input file";
	std::exit(1);
      }
      std::string line;
      getline(inputFile, line);
      std::vector<std::string> lineElements(split(line, ' '));

      // get problem dimensions
      game->setTypeNumbers({stoi(lineElements[0]),stoi(lineElements[1])});

      std::vector<int> typesNumbers = game->getTypesNumbers();

      getline(inputFile, line);
      lineElements = split(line, ' ');
      game->setGameDimensions(lineElements);
      std::vector<int> matrixDimensions = game->getGameDimensions();

      // get payoffMatrix
      /*
      for (int i = 0; i < typesNumbers[0] * typesNumbers[1] * matrixDimensions[0] * 2; i++)
      {
        getline(inputFile, line);
        lineElements = split(line, ' ');
        game->addPayoffLine(lineElements);
      }
      */

	int nb_actions_p1=game->getGameDimensions()[0];
	int nb_actions_p2=game->getGameDimensions()[1];
	int nb_obs_p1=game->getTypesNumbers()[0];
	int nb_obs_p2=game->getTypesNumbers()[1];

	//int nb_actions_p2=solver_cp_bis.gameDimensions[1];
	//std::vector<std::vector<float>> payoff_matrix_bis(n_block*nb_actions_p1,std::vector<float>(p_block*nb_actions_p2,0.0));
	std::vector<std::vector<float>> payoff_matrix(nb_obs_p1*nb_actions_p1,std::vector<float>(nb_obs_p2*nb_actions_p2));
	for (int i=0; i<nb_obs_p1;i++){
	    for (int j=0; j<nb_obs_p2;j++){
		for (int u =0; u< nb_actions_p1; u++){
		    getline(inputFile,line);
		    lineElements=split(line,' ');
		    for (int v =0; v< nb_actions_p2; v++){
			float val=stof(lineElements[v]);
			payoff_matrix[i*nb_actions_p1+u][j*nb_actions_p2+v]=val;
		    }
		}
	    } 
	}
	game->payoffMatrixes=payoff_matrix;
	//erase some lines, it's common payoff here
	/*
	for (int i=0; i<nb_obs_p1;i++){
	    for (int u =0; u< nb_actions_p1; u++){
		for (int j=0; j<nb_obs_p2;j++){
		    getline(inputFile,line);
		}
	    }
	}
	*/

      // get joint probabilities
      for (int i = 0; i < typesNumbers[0]; i++)
      {
        getline(inputFile, line);
        lineElements = split(line, ' ');
        game->addJointTypeProbabilities(lineElements);
      }

      return game;
    }
  } // namespace parser

  // parser::dpomdp_type const& dpomdp(){
  //   return parser::dpomdp_t;
  // }

