#include "bayesian_game_interface.hpp"
#include <ilcplex/ilocplex.h>
#include <memory>

class TwoPlayersBayesianGameSolver 
{
    public: 

    TwoPlayersBayesianGameSolver(std::shared_ptr<BayesianGameInterface> _game, int playerIndex);

    void initialize(); 

    bool getLPFromBayesianGame(std::shared_ptr<BayesianGameInterface> game, int playerIndex);

    void solve();

    void test();
    
    void save();

    void terminate();

    std::string getAlgorithmName();

    protected:

    IloEnv env; 
    IloModel model; 
    IloNumVarArray vars;
    std::shared_ptr<BayesianGameInterface> game;
    int playerIndex;
};
