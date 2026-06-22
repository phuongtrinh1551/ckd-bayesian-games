#include <iostream>
#include <limits>
#include <fstream>
#include <algorithm>
#include "cp_bg_solver.hpp"

cpBgSolver::cpBgSolver(int nb_players){
    gameDimensions = std::vector<int>();
    typesNumbers = std::vector<int>();
    payoffMatrixes = std::vector<std::vector<float>>();
    jointTypeProbabilities = std::vector<std::vector<float>>();
    this->nb_players=nb_players;
}

int cpBgSolver::getNombreAgents() {
    return this->nb_players;
}

void cpBgSolver::setTypeNumbers(std::vector<int> strTypes){
    this->typesNumbers=strTypes;
}

void cpBgSolver::setGameDimensions(std::vector<std::string> strMatrixDimensions){
    transform(strMatrixDimensions.begin(), strMatrixDimensions.end(), std::back_inserter(gameDimensions),
        [](const std::string& str) { return std::stoi(str); });
}

void cpBgSolver::addPayoffLine(std::vector<std::string> strPayoffs){
    payoffMatrixes.push_back({});
    transform(strPayoffs.begin(), strPayoffs.end(), std::back_inserter(payoffMatrixes[payoffMatrixes.size()-1]),
    [](const std::string& str) { return std::stof(str);});
}

void cpBgSolver::addJointTypeProbabilities(std::vector<std::string> strProbabilities){
    jointTypeProbabilities.push_back({});
    transform(strProbabilities.begin(), strProbabilities.end(), std::back_inserter(jointTypeProbabilities[jointTypeProbabilities.size()-1]),
    [](const std::string& str) { return std::stof(str);});
}

float cpBgSolver::getJointTypesProba(std::vector<int> types){
    try
    {
        return jointTypeProbabilities[types[0]][types[1]];
    }
    catch(const std::exception& e)
    {
        std::cerr << e.what() << '\n';
    }
    return -1;
}

/*
float cpBgSolver::getPayoff(std::vector<int> types, std::vector<int> actions, int whichPlayer){
    int type1(types[0]); int type2(types[1]);
    int action1(actions[0]); int action2(actions[1]);
    int playerOffset = 0;
    if (whichPlayer == 1) playerOffset = gameDimensions[0];
    try {
        return payoffMatrixes[type1*typesNumbers[1]*gameDimensions[0]*2 + type2*gameDimensions[0]*2 + action1 + playerOffset][action2];
    }
    catch(const std::exception& e)
    {
        std::cerr << e.what() << '\n';
    }
    return - std::numeric_limits<float>::infinity();
}
*/

float cpBgSolver::getPayoff(std::vector<int> types, std::vector<int> actions){
    int nb_actions_p1=getGameDimensions()[0];
    int nb_actions_p2=getGameDimensions()[1];
    int nb_obs_p1=getTypesNumbers()[0];
    int nb_obs_p2=getTypesNumbers()[1];
    float val =  payoffMatrixes[types[0]*nb_actions_p1+actions[0]][types[1]*nb_actions_p2+actions[1]];
    //std::cout << "\n types: " << types[0] <<","<< types[1] << "; actions:" << actions[0] << actions[1] << "; val: " << val;
    return payoffMatrixes[types[0]*nb_actions_p1+actions[0]][types[1]*nb_actions_p2+actions[1]];
}

std::vector<int> cpBgSolver::getGameDimensions(){
    return gameDimensions;
}

std::vector<int> cpBgSolver::getTypesNumbers(){
    return typesNumbers;
}

float cpBgSolver::get_value(vector<Decision_Rule> dr){
    float res=0.0;
    for (int types_p1=0; types_p1 < getTypesNumbers()[0] ; types_p1++){
	for (int types_p2=0; types_p2 < getTypesNumbers()[1] ; types_p2++){
	    float proba=this->getJointTypesProba({types_p1,types_p2});
	    res+=proba*this->getPayoff({types_p1,types_p2},{dr[0].get_action(types_p1),dr[1].get_action(types_p2)});
	}
    }
    return res;
}



int cpBgSolver::_check_time_maybe_quit(std::chrono::time_point<std::chrono::high_resolution_clock> time1, double timeout){

    auto time2 = std::chrono::high_resolution_clock::now();
    auto duration = duration_cast<std::chrono::milliseconds>(time2 - time1);
    if (duration.count()>timeout){
	ofstream myfile;
	myfile.open ("log.txt",ios::app);
	myfile << "\n TIMEOUT";
	this->isTimeout=true;
	myfile.close();
	return 1;
    }
    return 0;
}



std::vector<Decision_Rule> cpBgSolver::solve(double timeout){

    auto time1 = std::chrono::high_resolution_clock::now();

    vector<unordered_set<Support>> vec_types_bg(this->nb_players);
    for (int agent=0; agent < this->nb_players;agent++){
	cout << "\n nb types of agent:" << this->getTypesNumbers()[agent];
//exit(1);
	fflush(0);
	unordered_set<Support> tmp;
	for (int i = 0; i<this->getTypesNumbers()[agent];i++)
	    tmp.insert(i);
	fflush(0);
	vec_types_bg[agent]=unordered_set<Support>(tmp);

    }

    Decision_Rules_Enumeration drs_enum(this->nb_players);

    for (int agent = 0; agent < this->nb_players; agent++){
	unordered_set<Support> types_bg=vec_types_bg[agent];
        drs_enum.add_agent(types_bg, this->gameDimensions[agent]);
	if (this->_check_time_maybe_quit(time1,timeout))
	{
	    return std::vector<Decision_Rule>();
	}
    }
    double max_value=-100000;
    vector<Decision_Rule> opt_dr;

    cout << "\n drs_enum_size: " << drs_enum.size;
    if (drs_enum.size==0){
	cout << "\n \033[1;31m COMPUTATION OF OPTIMAL SOLUTION SKIPPED, TOO MUCH DRS (number does not fit in integer) \033[0m \n "<<endl;
    }

    for (int i = 0; i < drs_enum.size; i++){
	if (this->_check_time_maybe_quit(time1,timeout))
	{
	    return std::vector<Decision_Rule>();
	}
	float val_drs = 0;
	vector<Decision_Rule> drs = drs_enum.get(i);
	//cout << "\n dr:";
	//for (auto & dr:drs)
	//    //cout << dr;
	//    dr.print();
	//cout << "\n value of dr: " << this->get_value(drs);
	if (this->get_value(drs)>max_value){
	    max_value=this->get_value(drs);
	    opt_dr=drs;
	}
	/*
    for (auto & dr: drs)
	cout << "\n dr of i:"<<i<<": " << dr.get_action(1);
*/
    }
    cout << "\n optimal value : " << max_value;
    this->opt_value=max_value;
    //cout << "\n opt dr:\n";
    //for (auto & dr:opt_dr)
	//dr.print();
    return opt_dr;
}

