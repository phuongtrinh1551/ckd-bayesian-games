#pragma once 

#include "../decPOMDP/core/decision_rule.hpp"
#include <vector>

using namespace decPOMDP;
class cpBgSolver 
{
    public: 

    cpBgSolver(int nb_players);

    void initialize(); 

    int _check_time_maybe_quit(std::chrono::time_point<std::chrono::high_resolution_clock> time1, double timeout);
    std::vector<Decision_Rule> solve(double timeout);

    float get_value(vector<Decision_Rule> dr);

    int getNombreAgents();

    void setTypeNumbers(std::vector<int> strTypes);

    void setGameDimensions(std::vector<std::string> strMatrixDimensions);

    void addJointTypeProbabilities(std::vector<std::string> strProbabilities);

    void addPayoffLine(std::vector<std::string> strPayoffs);

    float getJointTypesProba(std::vector<int> types);

    float getPayoff(std::vector<int> types, std::vector<int> actions);
	
    std::vector<int> getGameDimensions();

    std::vector<int> getTypesNumbers();

    //protected:
    
    std::vector<std::vector<float>> jointTypeProbabilities;
    std::vector<int> gameDimensions;
    std::vector<int> typesNumbers;
    std::vector<std::vector<float>> payoffMatrixes;
    int nb_players;


    double opt_value=-100;


    bool isTimeout;
};
