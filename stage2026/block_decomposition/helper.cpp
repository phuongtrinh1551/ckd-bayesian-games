#include "helper.hpp"


void populate(std::vector<std::vector<int>> & occ, cpBgSolver bayesian_game){

    for (int i=0;i<bayesian_game.getTypesNumbers()[0];i++){

	if (debug_helper)
	    std::cout << "\n";

	for (int j=0;j<bayesian_game.getTypesNumbers()[1];j++){
	    occ[i][j]=bayesian_game.getJointTypesProba({i,j})*scaling_constant;
	    if (debug_helper)
		std::cout << occ[i][j]*scaling_constant << "\t";

	}
    }
}

/*
double compute_min_value(std::shared_ptr<TwoPlayersBayesianGame> bg, int n, int p){

    double min_value = DBL_MAX;

    for (int i=0;i<n;i++){
	for (int j=0;j<p;j++){
	    //if (occ[i][j]<min_value && occ[i][j]>0.0)
	    if (bg->getJointTypesProba({i,j})<min_value &&  bg->getJointTypesProba({i,j})>0.0)
		    min_value=bg->getJointTypesProba({i,j});
	}
    }
    if (debug_helper)
	std::cout << "\n min value:" << min_value;
    return min_value;
}
*/


std::vector<std::vector<float>> unscale(std::vector<std::vector<int>> occ){

    int n = occ.size();
    int p = occ[0].size();

    std::vector<std::vector<float>> res(n,std::vector<float>(p,0.0));
    for (int i=0;i<n;i++){
	for (int j=0;j<p;j++){
	    res[i][j] = occ[i][j]/scaling_constant;
	}
    }
    return res;
}


void print_occ(std::vector<std::vector<int>> occ){
    
    //std::cout << "\n########### printing occ #######";
    std::cout << "----------------------------------------" << std::endl;
    std::cout << "#> Printing Occ" << std::endl;
    int n = occ.size();
    int p = occ[0].size();

    for (int i=0;i<n;i++){
	std::cout << "\n";
	for (int j=0;j<p;j++){
	    std::cout << occ[i][j]/scaling_constant << "\t";
	}
    }
    std::cout << "\n----------------------------------------" << std::endl;
}

void print_occ(std::vector<std::vector<float>> occ){
    
    //std::cout << "\n########### printing occ #######";
    std::cout << "----------------------------------------" << std::endl;
    std::cout << "#> Printing Occ" << std::endl;
    int n = occ.size();
    int p = occ[0].size();

    for (int i=0;i<n;i++){
	std::cout << "\n";
	for (int j=0;j<p;j++){
	    printf("%f\t", occ[i][j]);
	}
    }
    std::cout << "\n----------------------------------------" << std::endl;
}

void print_modified_occ(std::vector<std::vector<int>> occ){
    
    //std::cout << "\n########### printing occ #######";
    std::cout << "----------------------------------------" << std::endl;
    std::cout << "#> Printing Modified Occ" << std::endl;
    int n = occ.size();
    int p = occ[0].size();

    for (int i=0;i<n;i++){
	std::cout << "\n";
	for (int j=0;j<p;j++){
	    std::cout << occ[i][j]/scaling_constant << "\t";
	}
    }
    std::cout << "\n----------------------------------------" << std::endl;
}

void print_modified_occ(std::vector<std::vector<float>> occ){
    
    //std::cout << "\n########### printing occ #######";
    std::cout << "----------------------------------------" << std::endl;
    std::cout << "#> Printing Modified Occ" << std::endl;
    int n = occ.size();
    int p = occ[0].size();

    for (int i=0;i<n;i++){
	std::cout << "\n";
	for (int j=0;j<p;j++){
	    printf("%f\t", occ[i][j]);
	}
    }
    std::cout << "\n----------------------------------------" << std::endl;
}

void helper_normalize(std::vector<std::vector<float>> & occ){

    double sum_values=0.0;
    for (auto row: occ)
	for (auto val: row)
	    sum_values+=val;

    for (auto & row: occ)
	for (auto & val: row)
	    val=val/sum_values;


}

std::vector<std::vector<float>> normalize_int_to_float(std::vector<std::vector<int>> occ){

    int n=occ.size();
    int p=occ[0].size();
    std::vector<std::vector<float>> res(occ.size(),std::vector<float>(occ[0].size()));

    double etaNormalization=0.0;
    for (int i=0; i<n;i++){
	for (int j=0; j<p;j++){
		etaNormalization+=occ[i][j];
	}
    }


    for (int i=0; i<n;i++){
	for (int j=0; j<p;j++){
	    res[i][j]=occ[i][j]/etaNormalization;
	}
    }

    return res;
}


std::vector<std::vector<int>> deep_copy_occ(std::vector<std::vector<int>> & occ){

    std::vector<std::vector<int>> res(occ.size(),std::vector<int>(occ[0].size()));

    for (int i = 0; i< occ.size(); i++){
	for (int j = 0; j< occ[0].size(); j++){
	    res[i][j] = occ[i][j];
	}
    }
    return res;
}




void do_cut(std::vector<std::vector<int>> & tmp_occ,std::vector<std::vector<int>> & edges_to_cut){
    int n=tmp_occ.size();
    int p=tmp_occ[0].size();


    for (int i=0; i<n;i++){
	for (int j=0;j<p;j++)
	{
	    for (int k = 0;k<edges_to_cut.size();k++)
	    {
		if (i==edges_to_cut[k][0] && n+j==edges_to_cut[k][1])
		{
			tmp_occ[i][j]=0;
		}
		if (i==edges_to_cut[k][1] && n+j==edges_to_cut[k][0])
		{
			tmp_occ[i][j]=0;
		}
	    }
	}
    }

}
