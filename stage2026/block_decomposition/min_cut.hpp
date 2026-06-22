// C++ program for finding minimum cut using Ford-Fulkerson
#include <iostream>
#include <limits.h>
#include <string.h>
#include <queue>
using namespace std;
 
// Number of vertices in given graph
 
/* Returns true if there is a path from source 's' to sink 't' in
  residual graph. Also fills parent[] to store the path */
int bfs(vector<vector<int>> rGraph, int s, int t, int parent[],const int V);

// A DFS based function to find all reachable vertices from s.  The function
// marks visited[i] as true if i is reachable from s.  The initial values in
// visited[] must be false. We can also use BFS to find reachable vertices
void dfs(vector<vector<int>> rGraph, int s, bool visited[], const int V);

// Prints the minimum s-t cut
vector<vector<int>> minCut(vector<vector<int>> graph, int s, int t, const int V);
