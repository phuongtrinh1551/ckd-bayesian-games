#include "block_decomposition.hpp"



void print_matrix_int(std::vector<std::vector<int>> m, double c){

    for (auto & row : m){
	std::cout << "\n";
	for (auto val: row){
	    std::cout << " "<< val/c;
	}
    }
    std::cout << "\n----------------------------------------" << std::endl;
}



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
double performMinCut(std::vector<std::vector<int>> & occ, std::vector<std::vector<int>>graph_occ, int n, int p, std::vector<std::vector<int>> & sol, double error_cut){


    //finding the edge to cut
    double minEdge = DBL_MAX;
    int i_cut=-1;
    int j_cut=-1;

    for(int i = 0; i < n+p; i++){
	for(int j = 0; j < n+p; j++){
	    if (sol[i][j]<minEdge&& sol[i][j]>0) {
		minEdge=sol[i][j]; 
		i_cut=i;
		j_cut=j;
	    }
	}
    }
    //end finding the edge to cut


    if (debug_cut){
	std::cout << "\n doing min cut on i:" << i_cut << ", j:"<<j_cut<<", with loss: "<<minEdge;
	fflush(0);
    }

    //Perfoming min-cut
    std::vector<std::vector<int>> res= minCut(graph_occ,i_cut,j_cut,n+p);

    cout << "\n \033[1;34m TODO: handle the case where the occupancy state is already block diagonal, \\ie some edges in the Gomory Hu tree are 0 \033[0m \n "<<endl;
    cout << "\033[1;34m TODO: for now, that case needs to be hard encoded, for example by setting error_cut=0 \033[0m \n "<<endl;

    if (((double)minEdge/(double)scale_constant)<=error_cut)
    {
	for (int i=0; i<n;i++)
		for (int j=0;j<p;j++)
		{
			for (int k = 0;k<res.size();k++)
			{
				if (i==res[k][0] && n+j==res[k][1])
				{
					occ[i][j]=0;
				}
				if (i==res[k][1] && n+j==res[k][0])
				{
					occ[i][j]=0;
				}
			}
	}

    }
    if (debug_cut){
	cout << "\n ---------------- modified occ before normalization---------------";
	for (int i = 0;i<n;i++)
	{
	   cout << "\n";
	   for (int j=0;j<p;j++)
	   {
	       printf("%d\t",occ[i][j]);
	   }
	}
    }


    sol[i_cut][j_cut] = -1;
    sol[j_cut][i_cut] = -1;

    if (homogeneity_heuristic)
	return (((double) minEdge/(double) scale_constant)/mapCutHomogeneityValue[std::pair(i_cut,j_cut)]);

    return ((double) minEdge/(double) scale_constant);

}


/**
 * takes as input an occ and compute an homogeneity measure w.r.t. its blocks (cut already made) 
 *
 * @param occ: the occupancy state 
 * @returns: difference between biggest and smallest block
 */
float compute_homogeneity_mesure(std::vector<std::vector<int>> & occ){

    std::vector<std::vector<float>> occ_float = normalize_int_to_float(occ); 
    std::vector<std::vector<int>> listBlocks = getListBlocks(occ_float);

    int min_size_block=INT_MAX;
    int max_size_block=INT_MIN;

    for (auto & block: listBlocks){
	if (((int) block.size())>max_size_block)
	    max_size_block=(int) block.size();

	if (((int) block.size())<min_size_block)
	    min_size_block=(int) block.size();

    }

    return (float) (max_size_block-min_size_block);
}

/**
 * transforms a Gomory-Hu tree to proportionally give more importance to cutting edges that create uniform blocks 
 *
 * @param occ: the occupancy state 
 * @param ghtree: a Gomory-Hu tree 
 */
void enhanceGHTree(std::vector<std::vector<int>> & occ, std::vector<std::vector<int>>graph_occ, int n, int p, std::vector<std::vector<int>> & ghtree){

    for (int i=0; i<ghtree.size();i++){
	for (int j=0; j<ghtree[0].size();j++){
	    if (ghtree[i][j]>0){
		//try cutting and check homogeneity
		std::vector<std::vector<int>> tmp_occ=deep_copy_occ(occ);

		std::cout << "\n cut: " << i<<"<->"<<j;//<<" homogeneity: " << homogeneity_measure;
		std::vector<std::vector<int>> res = minCut(graph_occ,i,j,n+p);
		
		//try cutting
		do_cut(tmp_occ, res);

		float homogeneity_measure=compute_homogeneity_mesure(tmp_occ);

		mapCutHomogeneityValue[std::pair(i,j)]=homogeneity_measure;


		ghtree[i][j]*=(homogeneity_measure+1);
	    }
	}
    }
}



/**
 * computes a Gomory-Hu tree for a given graph, THEN CALLS MIN CUT to MODIFY the occupancy state POINTER  
 *
 * @param occ: the occupancy state 
 * @param error_cut: the tolerance error for cutting
 * @return loss (norm 1) in occupancy state  
 */

double buildGHTree(cpBgSolver bayesian_game,std::vector<vector<int>> & occ, double error_cut){


    int n = bayesian_game.getTypesNumbers()[0];
    int p = bayesian_game.getTypesNumbers()[1];

    std::vector<std::vector<int>> pointer_occ; 

    for (int i=0; i<n;i++){
	std::vector<int> tmp={};
	for (int j=0; j<p;j++){
	    tmp.push_back(occ[i][j]);
	}
	pointer_occ.push_back(tmp);
    }

    std::vector<std::vector<int>> graph_occ(n+p,std::vector<int>(n+p,0)); 
    for (int i=0; i<n;i++){
	for (int j=0; j<p;j++){
	    graph_occ[i][n+j] = pointer_occ[i][j];
	    graph_occ[n+j][i] = pointer_occ[i][j];
	}
    }

    cout << "\n ############# WARNING: GomoryHuTree is not modified to account for block homogeneity yet ###########\n";
    if (debug_gomory_hu_main){
	std::cout << "----------------------------------------" << std::endl;
	std::cout << "#> Printing Graph Occ" << std::endl;
	print_matrix_int(graph_occ,1.0);
    }


    GomoryHuTree gomoryHuTree = GomoryHuTree(n+p,graph_occ);

    std::vector<std::vector<int>> sol = gomoryHuTree.buildGomoryHuTree();



    if (debug_gomory_hu_main){
	std::cout << "----------------------------------------" << std::endl;
	std::cout << "#> Printing Solution " << std::endl;
	print_matrix_int(sol,scale_constant);
	std::cout << "\n----------------------------------------" << std::endl;
    }
   
    double loss=0.0;
    int nb_try=0;

    if (homogeneity_heuristic)
	enhanceGHTree(occ,graph_occ,n,p,sol);
    
    while (loss < error_cut && nb_try<n){
	nb_try++;
	loss += performMinCut(occ,graph_occ,n,p,sol,error_cut);
	std::cout << "loss:" << loss;
    }
    return loss;
}

cpBgSolver build_bg_from_problem_and_occ(Occupancy_State oState){

    cpBgSolver res(2);

    int nb_types_p1 = oState.get_iHistories(0,0).size();
    int nb_types_p2 = oState.get_iHistories(1,0).size();
    std::cout << "\n nb types p1:" << nb_types_p1;
    std::cout << "\n nb types p2:" << nb_types_p2;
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
		supp.set_iHistory(0,hist_p1);
		supp.set_iHistory(1,hist_p2);
		supp.set_hiddenState(x);
		val_proba+=oState.get_supports_probas(0).at(supp);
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
			r+=oState.get_supports_probas(0).at(supp)*oState.get_beliefState(0).at(supp_without_hidden_state).first[x];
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


Occupancy_State build_occ_state_from_block(std::vector<std::vector<float>> matrix, Occupancy_State occ){

    Occupancy_State res;

    for (int i=0;i<matrix.size();i++){
	for (int j=0;j<matrix[0].size();j++){
	    for (int x=0; x<PROBLEM.states_number; x++){

		Support supp;
		supp.set_iHistory(0,map_int_hist_p1[i]);
		supp.set_iHistory(1,map_int_hist_p2[j]);
		supp.set_hiddenState(0);

		double proba=matrix[i][j]*occ.get_beliefState(0).at(supp).first[x];
		res._update_proba(supp,proba);
	    }
	}
    }
    return res;
}

std::vector<std::pair<Occupancy_State,double>> decompose_with_blocks(Occupancy_State oState,double error_cut){

    cout << "\n \033[1;34m TODO: Block Decomposition to produce more than two blocks \033[0m \n "<<endl;
    cout << "\n \033[1;34m TODO: Block Decomposition should absolutely avoid returning isolated individual histories \033[0m \n "<<endl;
    cout << "\n \033[1;34m TODO: Block Decomposition should rescale value of cuts in GH tree proportionally to the homogeneity of blocks that would be created \033[0m \n "<<endl;

    cout << "\n \033[1;34m For now, only 2 players is supported \033[0m \n "<<endl;

    std::vector<std::pair<Occupancy_State,double>> res;

    cpBgSolver bayesian_game=build_bg_from_problem_and_occ(oState);

    
    int nb_act_p1=PROBLEM.actions_number_byAgent[0];
    int nb_act_p2=PROBLEM.actions_number_byAgent[1];
    int n = bayesian_game.getTypesNumbers()[0];
    int p = bayesian_game.getTypesNumbers()[1];

    std::vector<vector<int>> occ(n,vector<int>(p,0));

    populate(occ,bayesian_game);

    print_occ(occ);

    /////////////////////// START GOMORY HU ///////////////////////

    std::cout << "----------------------------------------" << std::endl;
    std::cout << "#> Solving original game" << std::endl;

    std::vector<std::vector<float>> matrixProba(n,std::vector<float>(p,0.0)); 
    matrixProba=unscale(occ);

    bayesian_game.jointTypeProbabilities=matrixProba; // normalize bayesian_game's type probability distribution too !!

    std::cout << "\n----------------------------------------" << std::endl;

    std::cout << "#> Decomposing" << std::endl;


    auto time_debut_modified = std::chrono::high_resolution_clock::now();

    std::vector<std::vector<float>> matrixProbaBis(n,std::vector<float>(p,0.0)); 

    std::cout << "\n----------------------------------------" << std::endl;
    std::cout << "#> Cutting" << std::endl;

    double loss = buildGHTree(bayesian_game,occ,error_cut);


    std::cout << "\n----------------------------------------" << std::endl;

    if (debug_cut)
	std::cout << "\n after cutting joint histories";

    double etaNormalization=0.0;
    for (int i=0; i<n;i++){
	for (int j=0; j<p;j++){
		etaNormalization+=occ[i][j];
	}
    }

    if (debug_cut)
	std::cout << "\n normalizing with eta:"<<etaNormalization;

    for (int i=0; i<n;i++){
	if (debug_cut)
	    std::cout << "\n";
	for (int j=0; j<p;j++){
	    if (debug_cut)
		std::cout << " "<< occ[i][j]/etaNormalization;
	    matrixProbaBis[i][j]=occ[i][j]/etaNormalization;
	}
    }
    std::cout << "\n----------------------------------------" << std::endl;

    cout << "\n ---------------- modified occ ---------------";
    for (int i = 0;i<n;i++)
    {
       cout << "\n";
       for (int j=0;j<p;j++)
       {
	   printf("%f\t",matrixProbaBis[i][j]);
       }
    }
    std::cout << "\n----------------------------------------" << std::endl;


    std::vector<std::vector<int>> listBlocks = getListBlocks(matrixProbaBis);    
    std::vector<double> probabilitiesBlock;
    std::vector<double> values_block;


    auto time_after_decomposition= std::chrono::high_resolution_clock::now();
    auto duration = duration_cast<std::chrono::milliseconds>(time_after_decomposition - time_debut_modified);
    ofstream myfile;
    myfile.open ("log.txt",ios::app);
    myfile << "\n time to perform decomposition:" << duration.count()/(double) 1000 << " second(s)"<< endl;
    myfile.close();

    bool has_timeout=false;

    for (int i =0; i< listBlocks.size();i++){
	std::cout << "----------------------------------------" << std::endl;
	std::cout << "#> block " << i << std::endl;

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
			std::cout << "\n \t support P1:" << supportsP1[k];
			std::cout << "\n \t support P2:" << supportsP2[l];
		    }
		    proba_block+=matrixProbaBis[supportsP1[k]][supportsP2[l]-n];
		}
	    }

	    probabilitiesBlock.push_back(proba_block);


	    int n_block=supportsP1.size();
	    int p_block=supportsP2.size();


	    std::vector<std::vector<float>> matrixProbaBisBlock(n_block,std::vector<float>(p_block,0.0)); 
	    for (int k=0;k<n_block;k++){
		for (int l=0;l<p_block;l++){
		    matrixProbaBisBlock[k][l]=matrixProbaBis[(int) supportsP1[k]][((int)supportsP2[l])-n];
		}
	    }

	    std::cout << "\n \t block: ";
	    for (int k=0;k<n_block;k++){
		std::cout << "\n\t ";
		for (int l=0;l<p_block;l++){
		    std::cout << matrixProbaBisBlock[k][l] << "\t\t"; 
		}
	    }

	    cout << "\n \t -- proba block:" << proba_block;

	    Occupancy_State occ_state_block=build_occ_state_from_block(matrixProbaBisBlock,oState);
	    res.push_back(std::pair(occ_state_block,proba_block));

	}

    
    }

    return res;

    std::cout << "\n----------------------------------------" << std::endl;
}






/**
 * checks whether one of the vertex of the edge {i<->j} only has one neighbor in the GH tree
 *
 * @param i,j : vertices 
 * @param sol: a Gomory-Hu tree
 * @return 0 if i or j isolated; 1 else 
 */
/*
bool not_isolated_cut(int i, int j,std::vector<std::vector<int>>graph_occ,int n,int p){

   if (!test_isolation){
       return true;
   }

   int nb_neighbors_x=0;
   int nb_neighbors_y=0;

   for (int x=0;x<n+p;x++){
       for (int y=0;y<n+p;y++){

	   if (x==i && graph_occ[x][y]>0){
	       nb_neighbors_x++;
	   }

	   if (y==j && graph_occ[x][y]>0){
	       nb_neighbors_y++;
	   }

       }
   }

   std::cout << "\n nb neighors: " << nb_neighbors_x << "," << nb_neighbors_y;

    return (nb_neighbors_x>1 && nb_neighbors_y>1);
}
*/
