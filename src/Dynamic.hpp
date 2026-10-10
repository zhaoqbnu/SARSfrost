#ifndef Dynamic_HPP_
#define Dynamic_HPP_
#include <string>
#include <vector>
using namespace std;
class Dynamic{
public:
Dynamic();
const int match_score=1;
const int mismatch_score=-1;
const int gap_score=-2;


void init_matrix(int **score_matrix,int t_length,int q_length);

void print_matrix(int **score_matrix,string target_str, string query_str);

void cal_score(int **score_matrix,string target_str,string query_str);

struct Result
{
    string query;
    string target;
};

pair<string,string> back_tracking(int **score_matrix,string target_str,string query_str);

void print_seq(Result result);

pair<vector<string>,vector<pair<int,string>>> Snps(Result result);

pair<vector<string>,vector<pair<int,string>>> NeedlemanWunsch(string s1,string s2);

vector<string> vector_intersection(vector<string> v1,vector<string> v2);//两个vector求交集

vector<string> vector_union(vector<string> v1,vector<string> v2);//两个vector求并集

vector<string> vector_difference(vector<string> v1,vector<string> v2);//两个v1-v2的差集

bool is_element_in_vector(vector<string> v,string element);//判读element是否存在于vector中

bool is_number_in_vector(vector<int> v,int element);//判读数值是否存在于vector中

vector<string> split(const string& str, const string& delim);//根据delim分割字符串str

double getMold(const vector<double>& vec);//求向量vec的L2范数

double cos_distance(const vector<double>& base, const vector<double>& target);//求向量base和target的余弦相似度

double eulcliden_distance(const vector<double>& base, const vector<double>& target);//求向量base和target的欧式距离

};
#endif 
