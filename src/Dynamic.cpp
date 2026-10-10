#include <iostream>
#include <fstream>
#include "Dynamic.hpp"
#include <string>
#include <iterator>
#include "algorithm"
#include "iterator"
#include <vector>
#include<string.h>
#include<cmath>
#include<cassert>
using namespace std;

Dynamic::Dynamic(){};

void Dynamic::init_matrix(int **score_matrix,int t_length,int q_length){
    for (int i=0; i<=t_length; i++)
    {
        for (int j=0; j<=q_length; j++)
        {
            if (i == 0)
            {
                score_matrix[i][j] = j*gap_score;
            }
            else if (j == 0)
            {
                score_matrix[i][j] = i*gap_score;
            }
            else
            {
                score_matrix[i][j] = 0;
            }
        }
    }
}

void Dynamic::print_matrix(int **score_matrix,string target_str,string query_str){
    int i,j;
    int t_length= target_str.length();
    int q_length = query_str.length();
    cout << "\t\t";
    for (j=0; j<=q_length; j++)
        {
            cout << query_str[j] << "\t";
        }
    cout << endl;

    for (i=0; i<=t_length; i++)
    {
        for (j=0; j<=q_length; j++)
        {
            if (j==q_length)
            {
                cout << score_matrix[i][j] << endl;
            }
            else if (j==0 && i==0)
            {
                cout << "\t" << score_matrix[i][j] << "\t";
            }
            else if (j==0 && i!=0)
            {
                cout << target_str[i-1] << "\t" << score_matrix[i][j] << "\t";
            }
            else
            {
                cout << score_matrix[i][j] << "\t";
            }
        }
    }
}

void Dynamic::cal_score(int **score_matrix,string target_str,string query_str){
    int f1,f2;
    int t_length= target_str.length();
    int q_length = query_str.length();
    for (int i=1; i<=t_length; i++)
    {
        for (int j=1; j<=q_length; j++)
        {
            f1 = ((score_matrix[i][j-1]>=score_matrix[i-1][j])?score_matrix[i][j-1]:score_matrix[i-1][j])+gap_score;
            f2 = score_matrix[i-1][j-1] + ((target_str[i-1] == query_str[j-1])?match_score:mismatch_score);
            score_matrix[i][j] = ((f1>=f2)?f1:f2);
        }
    }
}

pair<string,string> Dynamic::back_tracking(int **score_matrix,string target_str,string query_str){
    Result result;
    pair<string,string> p;
    int i= target_str.length();
    int j = query_str.length();
    while (i>0){
        if(j>0){
            if ((score_matrix[i-1][j-1]>=score_matrix[i-1][j]) && (score_matrix[i-1][j-1]>=score_matrix[i][j-1])){
                result.target += target_str[i-1];
                result.query += query_str[j-1];
                i--;
                j--;
            }
            else if (score_matrix[i][j-1]>=score_matrix[i-1][j]){
                result.target += "-";
                result.query += query_str[j-1];
                j--;
            }
            else{
                result.target += target_str[i-1];
                result.query += "-";
                i--;
            }
        }
        else{
            result.target += target_str[i-1];
            result.query += "-";
            i--;
        }
    }
    p.first= result.target;
    p.second = result.query;
    return p;
}

void Dynamic::print_seq(Result result){
    for (int i=result.query.size(); i>0; i--){
    cout<<result.query[i-1];
    }
    cout<<endl;
    for (int i=result.query.size(); i>0; i--){
        if (result.query[i-1] == result.target[i-1]){
            cout << "|";
        }
        else{
            cout << " ";
        }
    }
    cout<<endl;
    for (int i=result.target.size(); i>0; i--){
    cout<<result.target[i-1];
    }
    cout<<endl;
}

pair<vector<string>,vector<pair<int,string>>> Dynamic::Snps(Result result){
    pair<vector<string>,vector<pair<int,string>>> rlt;
    vector<pair<int,string>> indel_rlt;
    pair<int,string> indel;
    vector<pair<int,string>> indels;
    pair<int,string> indel_temp;
    vector<string> snp;
    for (int i=result.query.size(); i>0; i--){
        if(result.query.substr(i-1,1)=="-"){
            if(indels.empty()){
                indel_temp.first = i;
                indel_temp.second = result.target.substr(i-1,1);
                indels.push_back(indel_temp);
            }
            else{
                if(indels.back().first==i+1){
                    indel_temp.first = i;
                    indel_temp.second = result.target.substr(i-1,1);
                    indels.push_back(indel_temp);
                }
                else{
                    if(indels.size()==1){
                        indel.first = 1;//1表示单独一个碱基的indel，如A-T
                        indel.second=to_string(indels[0].first)+"|"+indels[0].second+"!";
                        indel_rlt.push_back(indel);
                    }
                    else{
                        string temp="";
                        for(pair<int,string> &record: indels) temp+=record.second;
                        indel.first = 2;//2表示连续多个碱基的indel，如A--T
                        indel.second=to_string(indels[0].first)+"-"+to_string(indels.back().first)+"|"+temp+"!";
                        indel_rlt.push_back(indel);
                    }
                    indels.clear();
                    indel_temp.first = i;
                    indel_temp.second = result.target.substr(i-1,1);
                    indels.push_back(indel_temp);
                }
            }

        }
        else if(result.target.substr(i-1,1)=="-"){
            if(indels.empty()){
                indel_temp.first = i;
                indel_temp.second = result.query.substr(i-1,1);
                indels.push_back(indel_temp);
            }
            else{
                if(indels.back().first==i+1){
                    indel_temp.first = i;
                    indel_temp.second = result.query.substr(i-1,1);
                    indels.push_back(indel_temp);
                }
                else{
                    if(indels.size()==1){
                        indel.first = 1;//1表示单独一个碱基的indel，如A-T
                        indel.second=to_string(indels[0].first)+"|"+indels[0].second+"!";
                        indel_rlt.push_back(indel);
                    }
                    else{
                        string temp="";
                        for(pair<int,string> &record: indels) temp+=record.second;
                        indel.first = 2;//2表示连续多个碱基的indel，如A--T
                        indel.second=to_string(indels[0].first)+"-"+to_string(indels.back().first)+"|"+temp+"!";
                        indel_rlt.push_back(indel);
                    }
                    indels.clear();
                    indel_temp.first = i;
                    indel_temp.second = result.query.substr(i-1,1);
                    indels.push_back(indel_temp);
                }
            }
        }
        else if(result.query[i-1]!=result.target[i-1]) snp.push_back("("+to_string(i)+"|"+result.query[i-1]+","+to_string(i)+"|"+result.target[i-1]+")");
	}
    if(!indels.empty()){
        if(indels.size()==1){
            indel.first = 1;//1表示单独一个碱基的indel，如A-T
            indel.second=to_string(indels[0].first)+"|"+indels[0].second+"!";
            indel_rlt.push_back(indel);
        }
        else{
            string temp="";
            for(pair<int,string> &record: indels) temp+=record.second;
            indel.first = 2;
            indel.second=to_string(indels[0].first)+"-"+to_string(indels.back().first)+"|"+temp+"!";
            indel_rlt.push_back(indel);
        }
    }
    rlt.first = snp;
    rlt.second = indel_rlt;
    return rlt;
}

pair<vector<string>,vector<pair<int,string>>> Dynamic::NeedlemanWunsch(string seq1,string seq2)
{
    string target_str,query_str;
    if(seq2.size()>seq1.size())
    {
        target_str=seq2;
        query_str=seq1;
    }
    else
    {   
        target_str=seq1;
        query_str=seq2;
    }
    int t_length = target_str.length();
    int q_length = query_str.length();
    int **score_matrix = new int *[t_length+1];
    for (int i=0; i<=t_length; i++){
        score_matrix[i] = new int [q_length+1];
    }
    Dynamic::init_matrix(score_matrix,t_length,q_length);
    //cout << "init score matrix" << endl << "--------" << endl;
    //Dynamic::print_matrix(score_matrix,target_str,query_str);
    Dynamic::cal_score(score_matrix,target_str,query_str);
    //cout << "scored matrix" << endl << "--------" << endl;
    //Dynamic::print_matrix(score_matrix,target_str,query_str);
    Result result;
    pair<string,string> p = Dynamic::back_tracking(score_matrix,target_str,query_str);
    result.target = p.first;
    result.query = p.second;
    //Dynamic::print_seq(result);
    pair<vector<string>,vector<pair<int,string>>> rlt = Dynamic::Snps(result);
    //cout<<rlt.first<<";"<<rlt.second<<endl;
    return rlt;
}

vector<string> Dynamic::vector_intersection(vector<string> v1,vector<string> v2){
    vector<string> v;
    sort(v1.begin(),v1.end());   
    sort(v2.begin(),v2.end());   
    set_intersection(v1.begin(),v1.end(),v2.begin(),v2.end(),back_inserter(v));//求交集
    return v;
}

vector<string> Dynamic::vector_union(vector<string> v1,vector<string> v2){
    vector<string> v;
    sort(v1.begin(),v1.end());   
    sort(v2.begin(),v2.end());   
    set_union(v1.begin(),v1.end(),v2.begin(),v2.end(),back_inserter(v));//求并集 
    return v;
}

vector<string> Dynamic::vector_difference(vector<string> v1,vector<string> v2){
    vector<string> v;
    sort(v1.begin(),v1.end());   
    sort(v2.begin(),v2.end());   
    set_difference(v1.begin(),v1.end(),v2.begin(),v2.end(),back_inserter(v));//求差集
    return v;
}

bool Dynamic::is_element_in_vector(vector<string> v,string element){
    vector<string>::iterator it;
    it=find(v.begin(),v.end(),element);
    if(it!=v.end()) return true;
    else return false;
}

bool Dynamic::is_number_in_vector(vector<int> v,int element){
    vector<int>::iterator it;
    it=find(v.begin(),v.end(),element);
    if(it!=v.end()) return true;
    else return false;
}

vector<string> Dynamic::split(const string& str, const string& delim) {
	vector<string> res;
	if("" == str) return res;
	//先将要切割的字符串从string类型转换为char*类型
	char * strs = new char[str.length() + 1] ; //
	strcpy(strs, str.c_str()); 
 
	char * d = new char[delim.length() + 1];
	strcpy(d, delim.c_str());
 
	char *p = strtok(strs, d);
	while(p) {
		string s = p; //分割得到的字符串转换为string类型
		res.push_back(s); //存入结果数组
		p = strtok(NULL, d);
	}
	return res;
}

double Dynamic::getMold(const vector<double>& vec)
{
	int n = vec.size();
	double sum = 0.0;
	for (int i = 0; i < n; ++i)
		sum += vec[i] * vec[i];
	return sqrt(sum);
}

double Dynamic::cos_distance(const vector<double>& base, const vector<double>& target)
{
	int n = base.size();
	assert(n == target.size());
	double tmp = 0.0;
	for (int i = 0; i < n; ++i)
		tmp += base[i] * target[i];
	double simility =  tmp / (Dynamic::getMold(base)*Dynamic::getMold(target));
	return simility;
}


double Dynamic::eulcliden_distance(const vector<double>& base, const vector<double>& target)
{
    int n = base.size();
	double sum = 0.0;
    double temp;
	for (int i = 0; i < n; ++i){
        temp = base[i] - target[i];
        sum+= temp*temp;
    }
    double distance = sqrt(sum);
    return distance;
}