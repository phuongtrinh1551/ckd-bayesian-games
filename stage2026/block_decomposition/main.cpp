#include "bayesian_game_solver.hpp"
#include "two_players_bayesian_game.hpp"
#include "parser.hpp"
#include "GomoryHu.cpp"
#include "decision_rule.hpp"
#include "cp_bg_solver.hpp"
#include "min_cut.hpp"
#include "helper.hpp"
#include "dfs.hpp"
#include "generator.hpp"
#include <chrono>
#include <fstream>

#include <boost/archive/text_iarchive.hpp>
#include <boost/program_options.hpp>
#include <boost/timer/timer.hpp>


using support = uint64_t;
using block=std::vector<std::vector<float>>;

#define debug_main 1
#define debug_gomory_hu_main 1
#define solving_status_original 0
#define solving_status 1
#define debug_cut 1
#define scale_constant 1e5
#define debug_block_game 1
#define logging 1
#define generation 1
#define homogeneity_heuristic 0

#define TIMEOUT 60000


map<std::pair<int,int>, float> mapCutHomogeneityValue;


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
    std::vector<std::vector<support>> listBlocks = getListBlocks(occ_float);    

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

		std::vector<std::vector<int>> res = minCut(graph_occ,i,j,n+p);
		
		//try cutting
		do_cut(tmp_occ, res);

		float homogeneity_measure=compute_homogeneity_mesure(tmp_occ);

		mapCutHomogeneityValue[std::pair(i,j)]=homogeneity_measure;


		std::cout << "\n cut: " << i<<"<->"<<j<<" homogeneity: " << homogeneity_measure;
		ghtree[i][j]*=homogeneity_measure;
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



int main(int argc,char * argv[]){

    cout << "\n \033[1;34m TODO: Block Decomposition to produce more than two blocks \033[0m \n "<<endl;
    cout << "\n \033[1;34m TODO: Block Decomposition should absolutely avoid returning isolated individual histories \033[0m \n "<<endl;
    cout << "\n \033[1;34m TODO: Block Decomposition should rescale value of cuts in GH tree proportionally to the homogeneity of blocks that would be created \033[0m \n "<<endl;

    std::cout << "----------------------------------------" << std::endl;
    std::cout << "#> parsing program options" << std::endl;

    namespace po = boost::program_options;
    po::options_description desc("Allowed options");

    double error_cut;
    int seed;
    int n_players;
    int nb_obs_p1;
    int nb_obs_p2;
    int nb_act_p1;
    int nb_act_p2;
    float alpha;
    int nb_blocks_wanted;

    desc.add_options()
      ("error,e", po::value<double>(&error_cut)->default_value(1e-1), "error for cutting")
      ("alpha,A", po::value<float>(&alpha)->default_value(1e-1), "alpha constant for random generation")
      ("seed,s", po::value<int>(&seed)->default_value(42), "seed")
      ("nbBlocksWanted,d", po::value<int>(&nb_blocks_wanted)->default_value(2), "number of blocks wanted")
      ("nbplayers,N", po::value<int>(&n_players)->default_value(2), "number of players")
      ("nbobsp1,o", po::value<int>(&nb_obs_p1)->default_value(3), "number of observations player 1")
      ("nbobsp2,z", po::value<int>(&nb_obs_p2)->default_value(3), "number of observations player 2")
      ("nbactp1,a", po::value<int>(&nb_act_p1)->default_value(3), "number of actions player 1")
      ("nbactp2,b", po::value<int>(&nb_act_p2)->default_value(3), "number of actions player 2");

    po::variables_map vm;
    po::store(po::parse_command_line(argc, argv, desc), vm);
    if(vm.count("help")){
	    cout << "Basic Command Line Parameter" << endl << desc << endl;
	    return 0;
    }
    po::notify(vm);
    cout << "\t - error: " << error_cut;
    cout << "\t - seed: " << seed;
    cout << "\t - nb players: " << n_players;
    cout << "\t - nb actions p1: " << nb_act_p1;
    cout << "\t - nb actions p2: " << nb_act_p2;
    cout << "\t - nb observations p1: " << nb_obs_p1;
    cout << "\t - nb observations p2: " << nb_obs_p2;

    if (logging){
	ofstream myfile;
	myfile.open ("log.txt",ios::app);
	myfile << "\n\n\n new bench \n";
	myfile << "\t - error: " << error_cut;
	myfile << "\t - seed: " << seed;
	myfile << "\t - nb players: " << n_players;
	myfile << "\t - nb actions p1: " << nb_act_p1;
	myfile << "\t - nb actions p2: " << nb_act_p2;
	myfile << "\t - nb observations p1: " << nb_obs_p1;
	myfile << "\t - nb observations p2: " << nb_obs_p2 << "\n";
	myfile.close();
    }

    std::cout << "\n----------------------------------------" << std::endl;
    
    cpBgSolver bayesian_game(2);

    if (!generation){
	//std::string bayesian_file = (argc > 1) ? argv[1] :  "../ex1.byg";
	std::string bayesian_file = "../ex4.byg";
	// Instanciate a two players bayesian game from a ".byg" file
	std::cout << "----------------------------------------" << std::endl;
	std::cout << "#> Instanciate a cp-bg" << std::endl;
	std::cout << "----------------------------------------" << std::endl;
	
	bayesian_game=* parser::parse_file_common_payoff_bg(bayesian_file);
    }

    //int nb_blocks_required=2;
    
    if (generation){
	bayesian_game = generate_random_bg(nb_obs_p1,nb_obs_p2,nb_act_p1,nb_act_p2,nb_blocks_wanted,alpha,seed);
    }
    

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

    cpBgSolver solver_cp(2);
    solver_cp.typesNumbers={n,p};
    solver_cp.jointTypeProbabilities=matrixProba;
    solver_cp.gameDimensions=bayesian_game.gameDimensions;
    solver_cp.payoffMatrixes=bayesian_game.payoffMatrixes;

    bayesian_game.jointTypeProbabilities=matrixProba; // normalize bayesian_game's type probability distribution too !!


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

    std::cout << "\n----------------------------------------" << std::endl;

    std::cout << "\n----------------------------------------" << std::endl;

    if (logging){
	ofstream myfile;
	myfile.open ("log.txt",ios::app);
	myfile << "value original game: "<<solver_cp.opt_value;
	myfile.close();
    }


    std::cout << "#> Solving modified game" << std::endl;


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


    std::vector<std::vector<support>> listBlocks = getListBlocks(matrixProbaBis);    
    std::vector<double> probabilitiesBlock;
    std::vector<double> values_block;


    auto time_after_decomposition= std::chrono::high_resolution_clock::now();
    auto duration = duration_cast<std::chrono::milliseconds>(time_after_decomposition - time_debut_modified);
    ofstream myfile;
    myfile.open ("log.txt",ios::app);
    myfile << "\n time to perform decomposition:" << duration.count()/(double) 1000 << " second(s)"<< endl;
    myfile.close();

    std::vector<Decision_Rule> final_dr;
    final_dr.push_back(Decision_Rule(nb_act_p1));
    final_dr.push_back(Decision_Rule(nb_act_p2));
    bool has_timeout=false;

    for (int i =0; i< listBlocks.size();i++){
	std::cout << "----------------------------------------" << std::endl;
	std::cout << "#> block " << i << std::endl;

	if (listBlocks[i].size()>1){

	    //in a block (i.e. an occupancy state)
	    std::vector<support> supportsP1;
	    std::vector<support> supportsP2;
	    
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
			std::cout << "\n \t support P1:" << (int) supportsP1[k];
			std::cout << "\n \t support P2:" << (int) supportsP2[l];
		    }
		    proba_block+=matrixProbaBis[supportsP1[k]][supportsP2[l]-n];
		}
	    }

	    probabilitiesBlock.push_back(proba_block);


	    int n_block=supportsP1.size();
	    int p_block=supportsP2.size();

	    std::vector<std::vector<float>> matrixProbaBisBlock(n_block,std::vector<float>(p_block,0.0)); 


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

	    cpBgSolver solver_cp_bis(2); //here, 2 is the number of players
	    solver_cp_bis.setTypeNumbers({n_block,p_block});

	    solver_cp_bis.jointTypeProbabilities=matrixProbaBisBlock;
	    solver_cp_bis.gameDimensions=bayesian_game.gameDimensions; // game dimensions is the number of actions per player, right?
									
	    ////////////////////// modify payoff matrixes /////////////
	    ///
	    ///
	    if (debug_block_game){
		cout << "\n modifying payoff function";
	    }
	    
	    int nb_actions_p1=solver_cp_bis.gameDimensions[0];
	    int nb_actions_p2=solver_cp_bis.gameDimensions[1];

	    for (int o=0; o<n_block;o++){
		for (int u =0; u< nb_actions_p1; u++){
		    std::vector<float> payoff_vector;//(p_block*nb_actions_p2,0.0);
		    for (int j=0; j<p_block;j++){
			for (int v =0; v< nb_actions_p2; v++){
			    float val=bayesian_game.getPayoff({(int) supportsP1[o], (int) supportsP2[j]-n},{u,v});
			    payoff_vector.push_back(val);
			}
		    }
		    solver_cp_bis.payoffMatrixes.push_back(payoff_vector);
		}
	    }



	    ///
	    ///
	    ///////////////////////////////////////////////////////////
	    std::cout << "\n\t----------------------------------------" << std::endl;
	    std::cout << "\n\t#> solving\n";
	    std::vector<Decision_Rule> opt_dr_block;
	    if (solving_status){
		opt_dr_block = solver_cp_bis.solve(TIMEOUT);
	    }

	    has_timeout=solver_cp_bis.isTimeout||has_timeout;

	    std::cout << "\n solving done";
	    /*
	    for (auto & dr: opt_dr_block)
		std::cout << "\n dr: " << dr;
	    */

	    for (auto & pairSuppAction : opt_dr_block[0].iHist_action_map)
		final_dr[0].iHist_action_map[supportsP1[pairSuppAction.first]] = pairSuppAction.second;

	    for (auto & pairSuppAction : opt_dr_block[1].iHist_action_map)
		final_dr[1].iHist_action_map[supportsP2[pairSuppAction.first]-n] = pairSuppAction.second;

	    std::cout << "\n\t----------------------------------------" << std::endl;

	}
    
    }


    if (!has_timeout){
	/*
	for (auto & dr : final_dr)
	    //cout << "\n dr:" << dr;
	    dr.print();
	*/
	cout << "\n ------- evaluate dr ------- \n";
	final_dr[0].nb_actions=nb_act_p1;
	final_dr[1].nb_actions=nb_act_p2;
	cout << "\n final value : " << bayesian_game.get_value(final_dr);

	if (logging){
	    ofstream myfile;
	    myfile.open ("log.txt",ios::app);
	    myfile << "\n final value : " << solver_cp.get_value(final_dr);
	    auto time_end_modified = std::chrono::high_resolution_clock::now();
	    auto duration = duration_cast<std::chrono::milliseconds>(time_end_modified - time_debut_modified);
	    myfile<< "\n whole time with block decomposition:" << duration.count()/(double) 1000 << " second(s)"<< endl;
	    myfile.close();
	}
    }


    cout << "\n \033[1;34m TODO: evaluate the drs on blocs w.r.t. the original game\033[0m \n "<<endl;
    cout << "\n \033[1;31m CAREFUL HERE, SUM OF VALUES IN BLOCK OK BUT VALUE FINAL DR WRONG game\033[0m \n "<<endl;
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
