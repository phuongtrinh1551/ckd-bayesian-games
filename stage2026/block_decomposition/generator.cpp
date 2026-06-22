#include "generator.hpp"

/**
 * Generates random occupancy states with the form \alpha Diag(nb_blocks)+ 1-\alpha Random(..) 
 *
 * @param n: number of types P1 
 * @param p: number of types P2 
 * @param a: number of actiions P1
 * @param b: number of actions P2
 * @param nb_blocks: number of "near" blocks required
 * @param alpha: random coefficient 
 * @param seed: seed used for randomness 
 * @return a normalized occupancy state 
 */

std::vector<std::vector<float>> generate_random_occ(int n, int p, int a, int b, int nb_blocks, float alpha, int seed){

    cout << "\n \033[1;31m WARNING: precision on random generation should be checked \033[0m \n "<<endl;
    cout << "\n \033[1;31m WARNING: random generation should take as input a homogeneous factor to random more or less homogeneous blocks in the block-diagonal matrix\033[0m \n "<<endl;
    cout << "\n \033[1;34m TODO: change lots of stuff from floats to doubles \033[0m \n "<<endl;

    std::vector<std::vector<float>> occ(n, std::vector<float>(p,0.0)); 

    std::vector<std::vector<float>> diagonal_occ(n, std::vector<float>(p,0.0)); 
    std::vector<std::vector<float>> random_occ(n, std::vector<float>(p,0.0)); 

    for (int i=0; i<n; i++){
	for (int j=0; j<p; j++){
	    int random_real = rand();
	    random_occ[i][j]= (float) ((float) random_real)/ RAND_MAX; //\in [0,1]
	}
    }


//tirer au hasard les supports ?

    std::vector<int> supportP1(n);
    std::iota(supportP1.begin(),supportP1.end(),0);//supportsP1={0,1,\dots,n-1}

    std::vector<int> supportP2(p);
    std::iota(supportP2.begin(),supportP2.end(),n);//supportsP2={n,n+1,\dots,n+p-1}
    
    for (int id_block=0;id_block<nb_blocks;id_block++){
	cout << "\n new block\n";
	std::vector<int> supportsP1Block;
	std::vector<int> supportsP2Block;

	//std::vector<int> size_block_P1 = {n/2,n-(n/2)};	
	//std::vector<int> size_block_P2 = {p/2,p-(p/2)};	
	//
	std::vector<int> size_block_P1;
	std::vector<int> size_block_P2;
	int sum_P1=0;
	int sum_P2=0;
	for (int i=0; i<nb_blocks-1;i++){
	    size_block_P1.push_back(n/nb_blocks);
	    sum_P1+=n/nb_blocks;
	    size_block_P2.push_back(p/nb_blocks);
	    sum_P2+=p/nb_blocks;
	}
	size_block_P1.push_back(n-sum_P1);
	size_block_P2.push_back(p-sum_P2);
	

	for (int i=0;i<size_block_P1[id_block];i++){
	    int val=rand()%supportP1.size();
	    supportsP1Block.push_back(supportP1[val]);
	    supportP1.erase(find(supportP1.begin(), supportP1.end(), supportP1[val]));
	}

	for (int i=0;i<size_block_P2[id_block];i++){
	    int val=rand()%supportP2.size();
	    supportsP2Block.push_back(supportP2[val]);
	    supportP2.erase(find(supportP2.begin(), supportP2.end(), supportP2[val]));
	}
	cout << "\n bloc P1:\t";
	for (auto y : supportsP1Block)
	    cout << "\t" << y;
	cout << "\n bloc P2:\t";
	for (auto y : supportsP2Block)
	    cout << "\t" << y;

	for (auto x : supportsP1Block)
	    for (auto y : supportsP2Block)
		diagonal_occ[x][y-n] = (float) ((double) rand()/RAND_MAX);


    }

    helper_normalize(random_occ);
    helper_normalize(diagonal_occ);

    print_occ(random_occ);
    print_occ(diagonal_occ);

    
    for (int i=0;i<n;i++)
	for (int j=0; j<p;j++)
	    occ[i][j] = (1-alpha)*diagonal_occ[i][j] + alpha*random_occ[i][j];


    print_occ(occ);
    return occ;

}

std::vector<std::vector<float>> generate_random_rewards(int n, int p, int a, int b, int nb_blocks, float alpha, int seed){

    std::vector<std::vector<float>> rewards;//(n*a, std::vector<float>(p*b,0.0)); 
    
    for (int i=0; i<n;i++){
	for (int u =0; u< a; u++){
	    std::vector<float> payoff_vector;//(p_block*nb_actions_p2,0.0);
	    for (int j=0; j<p;j++){
		for (int v =0; v< b; v++){
		    float val= rand() %10; //rewards between 0 and 10
		    payoff_vector.push_back(val);
		}
	    }
	rewards.push_back(payoff_vector);
	}
    }

    return rewards;
}



cpBgSolver generate_random_bg(int n, int p, int a, int b, int nb_blocks, float alpha, int seed){


    std::vector<std::vector<float>> occ = generate_random_occ(n,p,a,b,nb_blocks,alpha,seed);

    std::vector<std::vector<float>> rewards = generate_random_rewards(n,p,a,b,nb_blocks,alpha,seed);


    cpBgSolver bayesian_game(2);

    bayesian_game.jointTypeProbabilities=occ;
    bayesian_game.gameDimensions={a,b};
    bayesian_game.typesNumbers={n,p};
    bayesian_game.payoffMatrixes=rewards;

    return bayesian_game;
}
