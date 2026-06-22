#include "block_decomposition_using_sat.hpp"

cpBgSolver build_bg_from_problem_and_occ(Occupancy_State oState){

    
    map_hist_int_p1 = *(new std::map<int,Support>());
    map_hist_int_p2 = *(new std::map<int,Support>());

    map_int_hist_p1 = *(new std::map<Support, int>());
    map_int_hist_p2 = *(new std::map<Support, int>());


    cpBgSolver res(2);

    int nb_types_p1 = oState.get_iHistories(0,0).size();
    int nb_types_p2 = oState.get_iHistories(1,0).size();
    //std::cout << "\n nb types p1:" << nb_types_p1;
    //std::cout << "\n nb types p2:" << nb_types_p2;
    res.typesNumbers={nb_types_p1,nb_types_p2};

    res.jointTypeProbabilities=*(new std::vector<std::vector<float>>(nb_types_p1,std::vector<float>(nb_types_p2,0.0)));

    int i=0;
    int j=0;
    for (auto & hist_p1 : oState.get_iHistories(0,0)){
	j=0;
	for (auto & hist_p2 : oState.get_iHistories(1,0)){
	    float val_proba=0.0;
	    for (int x=0; x<PROBLEM.states_number; x++){
		Support supp;
		//std::cout << "\n hist_p1: " << hist_p1;
		supp.set_iHistory(0,hist_p1);
		supp.set_iHistory(1,hist_p2);
		supp.set_hiddenState(x);

		if (oState.get_supports_probas(0).find(supp)!=oState.get_supports_probas(0).end()){ 
		    val_proba+=oState.get_supports_probas(0).at(supp);
		}
		
		map_hist_int_p1[i]=supp.get_iHistory(0);
		map_hist_int_p2[j]=supp.get_iHistory(1);


		map_int_hist_p1[supp.get_iHistory(0)]=i;
		map_int_hist_p2[supp.get_iHistory(1)]=j;

	    }
	    res.jointTypeProbabilities[i][j] = val_proba;
	    j++;
	}
	i++;
    }


    int nb_actions_p1=PROBLEM.actions_number_byAgent[0];
    int nb_actions_p2=PROBLEM.actions_number_byAgent[1];
    res.gameDimensions={nb_actions_p1,nb_actions_p2};

   res.payoffMatrixes= *(new std::vector<std::vector<float>>(nb_types_p1*nb_actions_p1,std::vector<float>(nb_types_p2*nb_actions_p2,0.0)));

    //for (int i=0; i<nb_types_p1;i++){
    i=0;
    for (auto & hist_p1: oState.get_iHistories(0,0)){
	for (int u =0; u< nb_actions_p1; u++){
	    std::vector<float> payoff_vector;//(p_block*nb_actions_p2,0.0);
	    //for (int j=0; j<nb_types_p2;j++){
	    j=0;
	    for (auto & hist_p2: oState.get_iHistories(1,0)){
		for (int v =0; v< nb_actions_p2; v++){
		    float r=0.0;
		    for (int x=0; x<PROBLEM.states_number; x++){
			Support supp;
			supp.set_iHistory(0,hist_p1);
			supp.set_iHistory(1,hist_p2);
			supp.set_hiddenState(x);
			Support supp_without_hidden_state;
			supp_without_hidden_state.set_iHistory(0,hist_p1);
			supp_without_hidden_state.set_iHistory(1,hist_p2);
			supp_without_hidden_state.set_hiddenState(0);
			//std::cout << "\n hist: " << supp_without_hidden_state;
			//std::fflush(0);
			//std::cout << "\n bstate: " << oState.get_beliefState(0).at(supp_without_hidden_state).first;
		if (oState.get_supports_probas(0).find(supp)!=oState.get_supports_probas(0).end()){ 
			r+=oState.get_supports_probas(0).at(supp)*oState.get_beliefState(0).at(supp_without_hidden_state).first[x];
		}
		    }
		    res.payoffMatrixes[i*nb_actions_p1+u][j*nb_actions_p2+v]=r;
		}
		j++;
	    }
	}
	i++;
    }


    return res;

}

void print_matrix_int(std::vector<std::vector<int>> m, double c){

    for (auto & row : m){
	std::cout << "\n";
	for (auto val: row){
	    std::cout << " "<< val/c;
	}
    }
    std::cout << "\n----------------------------------------" << std::endl;
}


std::vector<std::pair<Occupancy_State,double>> decompose_using_sat(Occupancy_State oState, int NB_BLOCK, int L_MAX, int epsilon_block_decom){

    //std::cout << "\n NB BLOCK REQUIRED: " << NB_BLOCK << std::endl;
    //std::cout << "\n number of histories maximum in a block " << L_MAX << std::endl;


    cpBgSolver bayesian_game=build_bg_from_problem_and_occ(oState);

    
    int nb_act_p1=PROBLEM.actions_number_byAgent[0];
    int nb_act_p2=PROBLEM.actions_number_byAgent[1];
    int n = bayesian_game.getTypesNumbers()[0];
    int p = bayesian_game.getTypesNumbers()[1];

    std::vector<vector<int>> occ(n,vector<int>(p,0));

    populate(occ,bayesian_game);

    if (low_verbose_decomp_using_sat)
	print_occ(occ);

    /////////////////////// START GOMORY HU ///////////////////////

    //std::cout << "----------------------------------------" << std::endl;
    //std::cout << "#> Solving original game" << std::endl;

    std::vector<std::vector<float>> matrixProba(n,std::vector<float>(p,0.0)); 
    matrixProba=unscale(occ);

    cpBgSolver solver_cp(2);
    solver_cp.typesNumbers={n,p};
    solver_cp.jointTypeProbabilities=matrixProba;
    solver_cp.gameDimensions=bayesian_game.gameDimensions;
    solver_cp.payoffMatrixes=bayesian_game.payoffMatrixes;

    bayesian_game.jointTypeProbabilities=matrixProba; // normalize bayesian_game's type probability distribution too !!

/*
    if (solving_status_original){
	auto time1 = std::chrono::high_resolution_clock::now();
	solver_cp.solve(TIMEOUT);
	auto time2 = std::chrono::high_resolution_clock::now();
	auto duration = duration_cast<std::chrono::milliseconds>(time2 - time1);
	ofstream myfile;
	myfile.open ("log.txt",ios::app);
	myfile << "\n time:" << duration.count()/(double) 1000 << " second(s)"<< endl;
	myfile.close();
    }
*/
    //std::cout << "\n----------------------------------------" << std::endl;

    //std::cout << "\n----------------------------------------" << std::endl;


    //std::cout << "#> Solving modified game" << std::endl;


    auto time_debut_modified = std::chrono::high_resolution_clock::now();
    std::vector<std::vector<float>> matrixProbaBis(n,std::vector<float>(p,0.0)); 


    if (verbose_decomp_using_sat)
	std::cout << "\n n,p,nbblock,lmax:" << n <<";"<< p <<";"<< NB_BLOCK <<";"<< L_MAX; 
    std::map<int,int> map_support_block=decomposeUsingSat(occ,n,p,NB_BLOCK,L_MAX,epsilon_block_decom);

     
    if (verbose_decomp_using_sat){
	std::cout << "\n showing block info\n";
	for (auto & tmp:map_support_block){
	    std::cout << tmp.first << "," << tmp.second << "\n";
	}
    }
   

    for (int i=0; i<n;i++){
	for (int j=n; j<n+p; j++){
	    if (map_support_block[i]==map_support_block[j]){// i and j belong to the same block
		matrixProbaBis[i][j-n] = matrixProba[i][j-n];
	    }
	}
    }

    
    if (low_verbose_decomp_using_sat){
	std::cout << "\n----------------------------------------" << std::endl;
	std::cout << "#>Showing block matrix\n";
	for (int k=0;k<n;k++){
	    std::cout << "\n";
	    for (int l=0;l<p;l++){
		std::cout << matrixProbaBis[k][l] << "\t\t"; 
	    }
	}
	std::cout << endl;
	std::cout << "----------------------------------------" << std::endl;
    }
   

    std::vector<std::vector<int>> listBlocks = getListBlocks(matrixProbaBis);    

    
    std::vector<double> probabilitiesBlock;
    std::vector<double> values_block;


    auto time_after_decomposition= std::chrono::high_resolution_clock::now();
    auto duration = duration_cast<std::chrono::milliseconds>(time_after_decomposition - time_debut_modified);
    if (logging){
	ofstream myfile;
	myfile.open ("log.txt",ios::app);
	myfile << "\n time to perform decomposition:" << duration.count()/(double) 1000 << " second(s)"<< endl;
	myfile.close();
    }

    bool has_timeout=false;

    std::vector<std::pair<Occupancy_State,double>> res_list_occupancy_states; 

    for (int i =0; i< listBlocks.size();i++){
	
	//std::cout << "----------------------------------------" << std::endl;
	//std::cout << "#> block " << i << std::endl;

	if (listBlocks[i].size()>1){

	    //in a block (i.e. an occupancy state)
	    std::vector<int> supportsP1;
	    std::vector<int> supportsP2;
	    
	    for(int j=0;j<listBlocks[i].size();j++){
		if (listBlocks[i][j]<n){
		    supportsP1.push_back(listBlocks[i][j]);
		}
		else{
		    supportsP2.push_back(listBlocks[i][j]);
		}
	    }

	    double proba_block=0.0;
	    for (int k=0; k<supportsP1.size();k++){
		for (int l=0; l<supportsP2.size();l++){
		    if (debug_block_game){
			std::cout << "\n \t support P1:" << (int) supportsP1[k] << " corresponds to hist " << map_hist_int_p1[supportsP1[k]];
			std::cout << "\n \t support P2:" << (int) supportsP2[l] << " corresponds to hist " << map_hist_int_p2[supportsP2[l]-n];
		    }
		    proba_block+=matrixProbaBis[supportsP1[k]][supportsP2[l]-n];
		}
	    }

	    probabilitiesBlock.push_back(proba_block);


	    int n_block=supportsP1.size();
	    int p_block=supportsP2.size();

	    std::vector<std::vector<float>> matrixProbaBisBlock(n_block,std::vector<float>(p_block,0.0)); 

/*
	    std::cout << "\n \t block: ";
	    for (int k=0;k<n_block;k++){
		for (int l=0;l<p_block;l++){
		    matrixProbaBisBlock[k][l]=matrixProbaBis[supportsP1[k]][supportsP2[l]-n];
		}
	    }
	    std::vector<std::vector<float>> probas_block(n_block,std::vector<float>(p_block,0.0));
	    for (int k=0;k<n_block;k++){
		std::cout << "\n\t ";
		for (int l=0;l<p_block;l++){
		    std::cout << matrixProbaBisBlock[k][l] << "\t\t"; 
		}
	    }

	    cout << "\n \t -- proba block:" << proba_block;
	    std::fflush(0);
*/


	    //here construct an occupancy state on the basis of the block
	    Occupancy_State oState_block=*(new Occupancy_State(oState.get_step()));

	   
	    for (int k=0; k<supportsP1.size();k++){
		for (int l=0; l<supportsP2.size();l++){
		    //oState_block._update_proba(map_hist_int_p1[k],map_hist_int_p2[l],matrixProbaBisBlock[k][l]);
		    //ASK JOHAN HERE TO IMPLEMENT THE LATTER FUNCTION
		    //ONE PROBLEM IS THAT I DISCARDED THE HIDDEN STATE FROM SUPPORTS, WHICH SHOULD BE REINCORPORED
		    //s.set_hiddenState();
		    double val_proba=0.0;
		    for (int x=0; x<PROBLEM.states_number; x++){
			Support s;
			s.set_iHistory(0,map_hist_int_p1[supportsP1[k]]);
			s.set_iHistory(1,map_hist_int_p2[supportsP2[l]-n]);
			if (oState.get_beliefState(false).find(s) != oState.get_beliefState(false).end()){

			    val_proba =  oState.get_beliefState(false)[s].second * oState.get_beliefState(false)[s].first[x];//P(x,o1,o2) = P(o1,o2)*p(x|o1,o2) 
			}
			s.set_hiddenState(x);
			
			if (val_proba>0.0){
			    oState_block._update_proba(s,val_proba);
			}
		    }

		}
	    }


	    res_list_occupancy_states.push_back(std::pair(oState_block,proba_block));



	    //std::cout << "\n\t----------------------------------------" << std::endl;

	}
    
    }
    
    return res_list_occupancy_states;

    


    cout << "\n \033[1;34m TODO: evaluate the drs on blocs w.r.t. the original game\033[0m \n "<<endl;
    cout << "\n \033[1;31m CAREFUL HERE, SUM OF VALUES IN BLOCK OK BUT VALUE FINAL DR WRONG game\033[0m \n "<<endl;
    cout << "\n \033[1;31m BIG WARNING: DECOMPOSITION FAILS WHEN IT REMOVES HISTORIES (IE PUTS ROWS OR COLUMN TO FULL ZEROS)\033[0m \n "<<endl;
    std::cout << "\n----------------------------------------" << std::endl;

}
