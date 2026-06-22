// Copyright 2010-2018 Google LLC
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
//     http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.

// [START program]
//

#include "simple_sat_program.hpp"

using namespace operations_research;
using namespace sat;

std::map<int,int> decomposeUsingSat(const std::vector<std::vector<int>> costs, const int NP1, const int NP2, const int NB_BLOCK, int L_MAX, const int epsilon)  {


  // [START model]
  CpModelBuilder cp_model;
  // [END model]

  // [START variables]
  const Domain binary_domain(0, 1);
  /*
  const IntVar x = cp_model.NewIntVar(binary_domain).WithName("theta11");
  const IntVar y = cp_model.NewIntVar(binary_domain).WithName("theta12");
  const IntVar z = cp_model.NewIntVar(binary_domain).WithName("theta13");
  */
  IntVar tab_histories[(NP1+NP2)*NB_BLOCK];
  for (int i=0; i<NP1;i++)
      for (int k=0; k<NB_BLOCK; k++)
	  tab_histories[i*NB_BLOCK+k] = cp_model.NewIntVar(binary_domain).WithName("theta1"+std::to_string(i)+"b"+std::to_string(k));

  for (int j=NP1; j<(NP1+NP2); j++)
      for (int k=0; k<NB_BLOCK; k++)
	  tab_histories[j*NB_BLOCK+k] = cp_model.NewIntVar(binary_domain).WithName("theta2"+std::to_string(j)+"b"+std::to_string(k));

  //TRICK HERE, MY PROBLEMS WILL NEVER HAVE MORE THAN N^2 EDGES
  IntVar tab_edges[NP1*NP2];
  for (int i=0; i<NP1;i++)
      for (int j=NP1; j<(NP1+NP2);j++)
	  tab_edges[i*NP2+(j-NP1)]=cp_model.NewIntVar(binary_domain).WithName("e"+std::to_string(i)+";"+std::to_string(j));



  // CONSTRAINT EQUALITY
    
    ////////// EACH VERTEX ONLY BELONGS TO ONE BLOCK (\sum_k v_{i,k} = 1)
  std::vector<int64_t> weights(NB_BLOCK);
  for (int i=0;i<NB_BLOCK;i++)
      weights[i]=1;

  std::vector<std::vector<IntVar>> tab_tmp_block(NP1+NP2,std::vector<IntVar>(NB_BLOCK));
  for (int i=0; i<(NP1+NP2);i++){
      for (int k=0; k<NB_BLOCK;k++)
      {
	  tab_tmp_block[i][k]=tab_histories[i*NB_BLOCK+k];
      }
      cp_model.AddEquality(LinearExpr::WeightedSum(tab_tmp_block[i],weights),1);
  }

  /*
  ////////// EACH BLOC CONTAINS AT LEAST ONE HISTORY (\forall k, \sum_\theta v_{i,k} = 1)
  
  std::vector<int64_t> weights_blocs_not_void(NP1+NP2);
  for (int i=0;i<NP1+NP2;i++)
      weights_blocs_not_void[i]=1;

  std::vector<std::vector<IntVar>> tab_tmp_block_blocs_not_void(NB_BLOCK,std::vector<IntVar>(NP1+NP2));
  for (int k=0; k<NB_BLOCK;k++){
      for (int i=0; i<(NP1+NP2);i++)
      {
	  tab_tmp_block_blocs_not_void[k][i]=tab_histories[i*NB_BLOCK+k];
      }
      cp_model.AddGreaterOrEqual(LinearExpr::WeightedSum(tab_tmp_block_blocs_not_void[k],weights_blocs_not_void),1);
  }
  */

    //////// CUTS COHERENCE CONSTRAINTS
 
  IntVar tab_tmp_cuts[NP1][NP2][NB_BLOCK][3];
  for (int i=0; i<NP1;i++)
  {
      for (int j=0; j<NP2;j++)
      {
	  for (int k=0; k<NB_BLOCK;k++)
	  {
	      int64_t weights[3] = {1,-1,1};
	      int64_t weights_bis[3] = {1,1,-1};

	      //IntVar tab_tmp_cuts[3]={tab_edges[i*N+j],tab_histories[i*NB_BLOCK+k], tab_histories[j*NB_BLOCK+k]};
	      //
	      tab_tmp_cuts[i][j][k][0]=tab_edges[i*NP2+j];
	      tab_tmp_cuts[i][j][k][1]=tab_histories[i*NB_BLOCK+k];
	      tab_tmp_cuts[i][j][k][2]=tab_histories[(j+NP1)*NB_BLOCK+k];

	      cp_model.AddGreaterOrEqual(LinearExpr::WeightedSum(tab_tmp_cuts[i][j][k],weights),0);
	      cp_model.AddGreaterOrEqual(LinearExpr::WeightedSum(tab_tmp_cuts[i][j][k],weights_bis),0);

	  }
      }
  }

    /////// DO NOT CREATE TOO INHOMOGENEOUS BLOCKS
  

  std::vector<IntVar> tab_block_homogeneity(NP1+NP2);
  for (int k=0; k<NB_BLOCK;k++)
  {
      std::vector<int64_t> weights(NP1+NP2);
      for (int i=0; i<(NP1+NP2);i++)
      {
	  weights[i]=1;
	  tab_block_homogeneity[i]=tab_histories[i*NB_BLOCK+k];
      }
      //cp_model.AddLessOrEqual(LinearExpr::WeightedSum(tab_block_homogeneity,weights),L_MAX);
      cp_model.AddLessOrEqual(LinearExpr::WeightedSum(tab_block_homogeneity,weights),1.5*L_MAX);
      cp_model.AddGreaterOrEqual(LinearExpr::WeightedSum(tab_block_homogeneity,weights),0.5*L_MAX);
  }

   
  /////// MINIMZATION

  // [END variables]

  std::vector<int64_t> weights_minimization(NP1*NP2);
  std::vector<IntVar> tab_histories_minimization(NP1*NP2);
  for (int i=0; i<NP1;i++){
      for (int j=0; j<NP2;j++){
	  tab_histories_minimization[i*NP2+j] = tab_edges[i*NP2+j];
	  weights_minimization[i*NP2+j] = costs[i][j];
      }
  }

  //cp_model.AddLessOrEqual(LinearExpr::WeightedSum(tab_histories_minimization,weights_minimization),epsilon);
  //

  //cp_model.ExportToFile("log_file.txt");

  //cp_model.ExportToFile("a.txt");//("bad_presolve.pb.txt");
  cp_model.Minimize(LinearExpr::WeightedSum(tab_histories_minimization,weights_minimization));

  // Solving part.
  // [START solve]
  
  SatParameters parameters;
  parameters.set_log_search_progress(true);
  parameters.set_use_timetabling_in_no_overlap_2d(true);
  parameters.set_use_energetic_reasoning_in_no_overlap_2d(true);
  const CpSolverResponse response = Solve(cp_model.Build());
  //LOG(INFO) << CpSolverResponseStats(response);
  // [END solve]

  std::map<int,int> blocksInfo;

  if (response.status() == CpSolverStatus::INFEASIBLE || response.status()==MODEL_INVALID)
  {
      cp_model.ExportToFile("a.txt");//("bad_presolve.pb.txt");
    std::cout << "\n WARNING ! BUG ON DECOMPOSITION; SEE \"a.txt\"";
    exit(1);
  }

  if (response.status() == CpSolverStatus::FEASIBLE || response.status()==CpSolverStatus::OPTIMAL) {
    // Get the value of x in the solution.
    //LOG(INFO) << "x = " << SolutionIntegerValue(response, x);
    //LOG(INFO) << "y = " << SolutionIntegerValue(response, y);
    //LOG(INFO) << "z = " << SolutionIntegerValue(response, z);
    
    for (int i=0; i<(NP1+NP2);i++)
    {
      for (int k=0; k<NB_BLOCK; k++)
      {
//	LOG(INFO) << "theta" << i << "b" << k << ": " << SolutionIntegerValue(response,tab_histories[i*NB_BLOCK+k]);
	
	if (SolutionIntegerValue(response,tab_histories[i*NB_BLOCK+k])==1){
	    blocksInfo[i]=k;
	}
      }
    }
    /*
    for (int i=0; i<NP1;i++)
      for (int j=0; j<NP2;j++)
	LOG(INFO) << "e" << i << ";"<<j << ": " << SolutionIntegerValue(response,tab_edges[i*NP2+j]);
    */
  }

  return blocksInfo;
}
