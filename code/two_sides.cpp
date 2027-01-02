// Independent common-neighbor sweep. No matrix multiplication or degree priorities.
// Each undirected projected pair is charged once per side via the endpoint with higher id.
#include <algorithm>
#include <fstream>
#include <iostream>
#include <cstdint>
#include <vector>
#include <cassert>
using namespace std;
using ll=int64_t;
using Rows=vector<vector<int>>;
ll sweep(const Rows& rows,const Rows& cols,ll& wedge) {
 vector<int> seen(rows.size()),touched;
 ll answer=0;wedge=0;
 for(int i=0;i<(int)rows.size();i++) {
  assert(!rows[i].empty());
  for(int c:rows[i])for(int j:cols[c]){
    if(j>=i)break;
    if(seen[j]==0)touched.push_back(j);
    answer+=seen[j]++;
    wedge++;
  }
  for(int j:touched)seen[j]=0;
  touched.clear();
 }
 return answer;
}
int main(int argc,char**argv) {
 cout<<"id,X,Y,edges,WX,WY,cycles_from_row_pairs,cycles_from_col_pairs\n";
 for(int k=1;k<argc;k++){
  ifstream f(string("private/reconstructed/")+argv[k]+".bin",ios::binary);
  auto get=[&](){int32_t i; f.read((char*)&i,4);assert(f);return i;};
  int x=get(),y=get(),m=get();
  Rows left(x),right(y);int a=-1,b=-1;
  for(int i=0;i<m;i++){
   int u=get(),v=get()-x;
   assert(u>=0&&v>=0&&u<x&&v<y&&(u>a||(u==a&&v>b)));
   left[u].push_back(v);right[v].push_back(u);a=u;b=v;
  }
  assert(f.peek()==EOF);
  ll wx,wy,c1=sweep(left,right,wx),c2=sweep(right,left,wy);
  assert(c1==c2);
  cout<<argv[k]<<","<<x<<","<<y<<","<<m<<","<<wx<<","<<wy<<","<<c1<<","<<c2<<endl;
 }
}
