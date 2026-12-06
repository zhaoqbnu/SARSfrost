#ifndef CCDBG_HPP_
#define CCDBG_HPP_

#include "ColoredCDBG.hpp"
#include "MyBool.hpp"
#include <set>
#include <unordered_set>
using namespace std;
class CCDBG{


private:
	ColoredCDBG<MyBool> & ccdbg;

public:
    struct MappingRecord {
        uint32_t superbubble_idx;
        uint32_t unitig_idx;
        uint32_t sample_idx;
    };

    std::vector<MappingRecord> mapping_buffer;

    //记录bubble中的节点
	struct bubblenodes{
        unordered_set<int> inner_nodes;
        set<pair<int,string>> sources;
        set<pair<int,string>> sinks;
    };

	struct U_msg//记录unitig的详细信息（包括序列等）
    {
        int u_id;//unitig ID
        UnitigColorMap<MyBool> u_unitig;//unitig
        string u_seq;//seq of unitig
        string u_head;//unitig中的前k-1个碱基
        string u_end;//unitig中的后k-1个碱基
        string u_seq_;//seq of unitig
        string u_head_;//unitig中的前k-1个碱基
        string u_end_;//unitig中的后k-1个碱基
        string u_strand;//strand of unitig
        int u_len;// length of the unitig seq
        int u_par=0;
        int u_predecessors = 0;//父节点数量
        int u_successors = 0;//子节点数量
        vector<string> u_colnames;//包括的序列
        vector<int> u_colids;//对应的有序样本ColorId集合（用于高效位/整型交集与在线DFS剪枝）
        int b_uid=-1;//给bubble内的每个untig再赋一个bubble内部的id，便于记录样本与unitig的相似性
        bool is_ref=false;//对应untig是否在ref中
        bool enabled=true;
        size_t u_cols;//包括的序列数量
        vector<int> u_successorsid;//对应的孩子节点id
        vector<int> u_predecessorsid;//对应的父节点id
        int pref=-1;//记录父ref节点的序号
    };

	struct BubbleDecomposeTask {
        size_t bubble_id;
        int sourceid;
        int sinkid;
        int k;
        unordered_map<int, vector<int>> bubble_graph;
        unordered_map<int, U_msg> inner_unitigs;
        vector<int> ref_unitig_path;
    };

    CCDBG(ColoredCDBG<MyBool> &ccdbg);  

	void setUnitigId(const string &outpre,const string &referencegenome);

	map<string, int> setColorId(ofstream &colorfiles);

	int getColorId(const map<string, int> &ColorIds,const string &colorname);
	
	void printInfo(const bool &verbose,const string& outpre);

	void findSuperBubble(const bool &decompose,const bool &bubble_by_len,const bool &bubble_seqs_detail,const bool &matrix,const string& outpre,const string &referencegenome, size_t max_paths = 1000, size_t nb_threads = 1);

	pair<UnitigColorMap<MyBool>, UnitigColorMap<MyBool>> extractSuperBubble(const bool &decompose,const map<string,int> &ColorIds,const vector<string> &id_to_seqid,ofstream &color_similarity_matrix,ofstream &feature_file,size_t &global_col_offset,size_t &nnz_count,const UnitigColorMap<MyBool> &s,double &alpha,ofstream &outfile,ofstream &outfile_bubble,const string &outpre,const bool &bubble_seqs_detail,const bool &bubble_by_len,const bool &matrix,const string &referencegenome,bubblenodes &noderecords,string &reference_str,ofstream &variations_file,ofstream &variations_seq_file,ofstream &variations_sqmple_file,size_t &bubble_id,ofstream &bubbles_file, ofstream &unitig_sample_mapping_file, size_t max_paths = 1000, vector<BubbleDecomposeTask> *decompose_batch = nullptr);

	pair<UnitigColorMap<MyBool>, UnitigColorMap<MyBool>> ComplexSuperBubble(const UnitigColorMap<MyBool> &s,const string &referencegenome,bubblenodes &noderecords);

	UnitigColorMap<MyBool> findUnitigdetail(const int& uid,const string &referencegenome);

	//UnitigMap<MyBool> findUnitig();
	
	void clearMarking(const unordered_set<UnitigColorMap<MyBool>, UnitigMapHash<DataAccessor<MyBool>, DataStorage<MyBool>>> &set_km_seen);

	UnitigColorMap<MyBool> findUnitig(const char* s,const size_t& pos,const size_t& len);//查找长度为len的序列s中第pos个kmer所在的unitig


};




#endif
