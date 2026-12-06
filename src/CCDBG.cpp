#include "CCDBG.hpp"
#include <string>
#include <stack>
#include <queue>
#include <thread>
#include <atomic>
#include <map>
#include <iostream>
#include "Dynamic.hpp"
#include <vector>
#include <algorithm>
#include <cstdlib>//系统调用shell脚本
#include <map>
#include <cmath>
#include<typeinfo>
using namespace std;

#include <unordered_map>//最小路径
#include <unordered_set>//最小路径
#include <tuple>
#include <set>
using namespace std;

#include <sstream>

#include <cstdio>
#include <cstring>
#include <cctype>
#include <memory>
#include <stdexcept>

//两个列表求交集
template <typename T>
std::unordered_set<T> intersect_multiple_optimized(const std::vector<std::vector<T>>& lists) {
    if (lists.empty()) return {};  // 空列表处理

    std::unordered_set<T> result(lists[0].begin(), lists[0].end());  // 初始化为第一个列表的元素
    for (size_t i = 1; i < lists.size(); ++i) {
        std::unordered_set<T> current_list(lists[i].begin(), lists[i].end());

        // 求交集，保留那些在两个集合中都有的元素
        for (auto it = result.begin(); it != result.end();) {
            if (current_list.find(*it) == current_list.end()) {
                it = result.erase(it);  // 删除不在当前列表中的元素
            } else {
                ++it;
            }
        }

        // 如果交集为空，提前退出，避免继续不必要的计算
        if (result.empty()) {
            break;
        }
    }
    return result;
}

string get_seq_id(string seq){
    // 找到最后一个斜杠和最后一个点的位置
    size_t slashPos = seq.find_last_of('/');
    size_t dotPos = seq.find_last_of('.');

    std::string result;

    // 情况 1：有斜杠，也有点
    if (slashPos != std::string::npos && dotPos != std::string::npos && dotPos > slashPos) {
        result = seq.substr(slashPos + 1, dotPos - slashPos - 1);
    }
    // 情况 2：没有斜杠，有点
    else if (slashPos == std::string::npos && dotPos != std::string::npos) {
        result = seq.substr(0, dotPos);
    }
    // 情况 3：有斜杠，没有点
    else if (slashPos != std::string::npos && dotPos == std::string::npos) {
        result = seq.substr(slashPos + 1);
    }
    // 情况 4：没有斜杠，也没有点
    else {
        result = seq;
    }
    return result;
}

string seq_str(string seqfile){
	ifstream ref;
	ref.open(seqfile, ios::in);
	if (!ref.is_open())
	{
		cout << "Can not open the file " << seqfile << endl;
		return "";
	}
	string s;
	string seqs = "";
	while (getline(ref, s))
	{
		if(s.substr(0,1)==">") continue;
		s.erase(std::remove(s.begin(), s.end(), '\n'), s.end());
		seqs+=s;
	}
	ref.close();
	return seqs;
}

vector<string> ProcessPathVars(const string& vars) {
    vector<string> result;
    // 去掉结尾的 '|'
    string input = vars;
    if (!input.empty() && input.back() == '|') {
        input.pop_back();
    }
    // 创建一个 stringstream 用于分割
    stringstream ss(input);
    string token;
    // 使用 '|' 作为分隔符分割字符串
    while (getline(ss, token, '|')) {
        result.push_back(token);
    }
    return result;
}

std::string runMuscle(const std::string& seq1, const std::string& seq2) {
    // Create the input to pass to MUSCLE as a string
    std::string input = ">seq1\n" + seq1 + "\n>seq2\n" + seq2;

    // Open a pipe to MUSCLE
    std::string command = "echo -e \"" + input + "\" | ([ -x /home/zhaoq/software/muscle ] && /home/zhaoq/software/muscle || muscle) -in - -out /dev/stdout -quiet";
    FILE* pipe = popen(command.c_str(), "r");
    if (!pipe) {
        throw std::runtime_error("Failed to spawn MUSCLE command");
    }

    // Read the output of MUSCLE from the pipe
    char buffer[256];
    std::string result;
    while (fgets(buffer, sizeof(buffer), pipe) != nullptr) {
        result += buffer;
    }

    int status = pclose(pipe);
    if (status != 0 || result.empty()) {
        throw std::runtime_error("External MUSCLE aligner failed (exit status " + std::to_string(status) + "); ensure 'muscle' is installed and executable");
    }

    return result;
}

std::string Alignment2Vars(const std::string &bestAlignedSeq1, const std::string &bestAlignedSeq2, int start_pos) {
    // 处理删除操作：找出连续的删除区域并输出
    int delStart = -1;
    std::string deletedSeq;
    int insStart = -1;
    std::string insertedSeq;
    int ins_num = 0;
    std::ostringstream result;
    for (int i = 0; i < bestAlignedSeq1.length(); i++) {
        char base1 = bestAlignedSeq1[i];
        char base2 = bestAlignedSeq2[i];
        if (base1 == '-' && base2 != '-') {  // 插入操作（在seq1中没有，seq2中有）
            if (insStart == -1) {
                insStart = i + 1;  // 插入开始位置（基于seq1位置）
            }
            insertedSeq += base2;  // 收集插入的序列

        } else if (base1 != '-' && base2 == '-') {  // 删除操作（在seq1中有，seq2中没有）
            if (delStart == -1) {
                delStart = i + 1;  // 删除开始位置（基于seq1位置）
            }
            deletedSeq += base1;  // 收集被删除的序列
        } else if (base1 != '-' && base2 != '-') {  // 处理SNP或匹配
            if (delStart != -1) {
                result << "del" << delStart-ins_num+start_pos << "_" << deletedSeq << "_" << i-ins_num+start_pos << "|";
                delStart = -1;  // 重置删除区域
                deletedSeq.clear();
            }
            if (insStart != -1) {
                result << "ins" << insStart-ins_num+start_pos << "_" << insertedSeq << "_" << insStart-ins_num+insertedSeq.length()-1+start_pos << "|";  // 合并输出连续的插入
                insStart = -1;  // 重置插入区域
                ins_num+=insertedSeq.length();
                insertedSeq.clear();
            }
            if (base1 != base2) {  // SNP（在 ins_num 更新后计算参考坐标）
                result << base1 << i + 1-ins_num + start_pos  << base2 << "|";
            }
        }
    }

    // 如果最后一个位置仍然是删除或插入区域的结束
    if (delStart != -1) {
        result << "del" << delStart-ins_num+start_pos << "_" << deletedSeq << "_" << static_cast<int>(bestAlignedSeq1.length())-ins_num+start_pos << "|";
    }
    if (insStart != -1) {
        result << "ins" << insStart-ins_num+start_pos << "_" << insertedSeq << "_" << insStart-ins_num+insertedSeq.length()-1+start_pos << "|";
    }
    std::string resultStr = result.str();
    return resultStr;
}

void extractMuscleSequences(const std::string& input, std::string& seq1, std::string& seq2) {
    std::istringstream stream(input);
    std::string line;
    bool isSeq1 = false, isSeq2 = false;

    // Read through the lines and extract sequences
    while (std::getline(stream, line)) {
        // Handle the header for seq1
        if (line == ">seq1") {
            isSeq1 = true;
            isSeq2 = false;
        }
        // Handle the header for seq2
        else if (line == ">seq2") {
            isSeq1 = false;
            isSeq2 = true;
        }
        // Append the sequence to the appropriate variable
        else if (isSeq1) {
            seq1 += line;
        }
        else if (isSeq2) {
            seq2 += line;
        }
    }
}

std::string sequenceAlignment2Vars(const std::string &bestAlignedSeq1, const std::string &bestAlignedSeq2, int start_pos) {
    // 处理删除操作：找出连续的删除区域并输出
    int delStart = -1;
    std::string deletedSeq;
    int insStart = -1;
    std::string insertedSeq;
    int ins_num = 0;
    std::ostringstream result;
    for (int i = 0; i < bestAlignedSeq1.length(); i++) {
        char base1 = bestAlignedSeq1[i];
        char base2 = bestAlignedSeq2[i];
        if (base1 == '-' && base2 != '-') {  // 插入操作（在seq1中没有，seq2中有）
            if (insStart == -1) {
                insStart = i + 1;  // 插入开始位置（基于seq1位置）
            }
            insertedSeq += base2;  // 收集插入的序列

        } else if (base1 != '-' && base2 == '-') {  // 删除操作（在seq1中有，seq2中没有）
            if (delStart == -1) {
                delStart = i + 1;  // 删除开始位置（基于seq1位置）
            }
            deletedSeq += base1;  // 收集被删除的序列
        } else if (base1 != '-' && base2 != '-') {  // 处理SNP或匹配
            if (delStart != -1) {
                result << "del" << delStart-ins_num+start_pos << "_" << deletedSeq << "_" << i-ins_num+start_pos << "|";
                delStart = -1;  // 重置删除区域
                deletedSeq.clear();
            }
            if (insStart != -1) {
                result << "ins" << insStart-ins_num+start_pos << "_" << insertedSeq << "_" << insStart-ins_num+insertedSeq.length()-1+start_pos << "|";  // 合并输出连续的插入
                insStart = -1;  // 重置插入区域
                ins_num+=insertedSeq.length();
                insertedSeq.clear();
            }
            if (base1 != base2) {  // SNP（在 ins_num 更新后计算参考坐标）
                result << base1 << i + 1-ins_num + start_pos  << base2 << "|";
            }
        }
    }

    // 如果最后一个位置仍然是删除或插入区域的结束
    if (delStart != -1) {
        result << "del" << delStart-ins_num+start_pos << "_" << deletedSeq << "_" << static_cast<int>(bestAlignedSeq1.length())-ins_num+start_pos << "|";
    }
    if (insStart != -1) {
        result << "ins" << insStart-ins_num+start_pos << "_" << insertedSeq << "_" << insStart-ins_num+insertedSeq.length()-1+start_pos << "|";
    }
    std::string resultStr = result.str();
    return resultStr;
}

std::string sequenceAlignment(const std::string &seq1, const std::string &seq2, int start_pos) {
    try {
        std::string alignmentResult = runMuscle(seq1, seq2);
        //std::cout << "MUSCLE Alignment Output:\n" << alignmentResult << std::endl;
        std::string bestAlignedSeq1, bestAlignedSeq2;
        extractMuscleSequences(alignmentResult, bestAlignedSeq1, bestAlignedSeq2);
        std::string rlt = sequenceAlignment2Vars(bestAlignedSeq1,bestAlignedSeq2,start_pos);
        return rlt;
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << std::endl;
        return "";
    }
}

struct PathUnitigInterval {
    int ustart;
    int uend;
    int uid;
    string useq;  // 该 unitig 拼入 path2_seq 时使用的、已做好链定向修正的自身序列（与 temp_seq 同源）
};

// 比较函数，用于按 ustart 排序
bool compareByUstart(const PathUnitigInterval& a, const PathUnitigInterval& b) {
    return a.ustart < b.ustart;
}

map<int,tuple<string,int,string,int>> Alignment2VarsMap(const string &bestAlignedSeq1, const string &bestAlignedSeq2, int start_pos) {
    // 处理删除操作：找出连续的删除区域并输出
    int delStart = -1;
    std::string deletedSeq;
    int insStart = -1;
    std::string insertedSeq;
    int ins_num = 0;
    int seq2_pos = 0;      // 已处理的、seq2中真实碱基数（本列之前）—— 新增：seq2原生坐标
    int ins_start_seq2 = -1;
    int del_pos_seq2 = -1;
    std::ostringstream result;
    string var_detail;
    int var_idx = 0;
    map<int,tuple<string,int,string,int>> var_rlts;//{var_idx(递增序号避免相邻Ins与SNP键冲突), var_type, var_len, var, var_pos_seq2}
    for (int i = 0; i < bestAlignedSeq1.length(); i++) {
        char base1 = bestAlignedSeq1[i];
        char base2 = bestAlignedSeq2[i];
        if (base1 == '-' && base2 != '-') {  // 插入操作（在seq1中没有，seq2中有）
            if (insStart == -1) {
                insStart = i + 1;  // 插入开始位置（基于seq1位置）
                ins_start_seq2 = seq2_pos + 1;  // 新增：该插入在seq2中的起始位置（1-indexed）
            }
            insertedSeq += base2;  // 收集插入的序列

        } else if (base1 != '-' && base2 == '-') {  // 删除操作（在seq1中有，seq2中没有）
            if (delStart == -1) {
                delStart = i + 1;  // 删除开始位置（基于seq1位置）
                del_pos_seq2 = seq2_pos;  // 新增：该缺失在seq2中的锚定位置（缺失前最后一个真实碱基的位置）
            }
            deletedSeq += base1;  // 收集被删除的序列
        } else if (base1 != '-' && base2 != '-') {  // 处理SNP或匹配
            if (delStart != -1) {
                var_detail = "del" + to_string(delStart-ins_num+start_pos) + "_" + deletedSeq+ "_" +to_string(i-ins_num+start_pos) ;
                var_rlts[var_idx++]=make_tuple("Del",deletedSeq.size(),var_detail, del_pos_seq2);
                delStart = -1;  // 重置删除区域
                deletedSeq.clear();
            }
            if (insStart != -1) {
                var_detail="ins" +to_string(insStart-ins_num+start_pos)  + "_" + insertedSeq + "_" + to_string(insStart-ins_num+insertedSeq.length()-1+start_pos);
                var_rlts[var_idx++]=make_tuple("Ins",insertedSeq.size(),var_detail, ins_start_seq2);
                insStart = -1;  // 重置插入区域
                ins_num+=insertedSeq.length();
                insertedSeq.clear();
            }
            if (base1 != base2) {  // SNP（在 ins_num 更新后计算参考坐标）
                var_detail = base1+ to_string(i + 1-ins_num + start_pos) + base2;
                var_rlts[var_idx++]=make_tuple("SNP",1,var_detail, seq2_pos + 1);
            }
        }
        if (base2 != '-') seq2_pos += 1;  // 新增：本列若消耗了一个真实seq2碱基，计数器前进
    }

    // 如果最后一个位置仍然是删除或插入区域的结束
    if (delStart != -1) {
        int end_pos = static_cast<int>(bestAlignedSeq1.length()) - ins_num + start_pos;
        var_detail = "del" + to_string(delStart - ins_num + start_pos) + "_" + deletedSeq + "_" + to_string(end_pos);
        result << var_detail << "|";
        var_rlts[var_idx++] = make_tuple("Del", deletedSeq.size(), var_detail, del_pos_seq2);
    }
    if (insStart != -1) {
        var_detail = "ins" + to_string(insStart-ins_num+start_pos) + "_" + insertedSeq + "_" + to_string(insStart-ins_num+insertedSeq.length()-1+start_pos);
        result << var_detail << "|";
        var_rlts[var_idx++]=make_tuple("Ins",insertedSeq.size(),var_detail, ins_start_seq2);
    }
    std::string resultStr = result.str();
    return var_rlts;
}

static bool alignPairwiseAffine(const std::string &seq1, const std::string &seq2,
                                std::string &aligned1, std::string &aligned2) {
    const size_t n1 = seq1.size();
    const size_t n2 = seq2.size();
    if (seq1 == seq2) {
        aligned1 = seq1;
        aligned2 = seq2;
        return true;
    }
    const size_t min_len = std::min(n1, n2);
    size_t p = 0;
    while (p < min_len && seq1[p] == seq2[p]) ++p;
    size_t q = 0;
    while (q < (min_len - p) && seq1[n1 - 1 - q] == seq2[n2 - 1 - q]) ++q;

    const size_t c1 = n1 - p - q;
    const size_t c2 = n2 - p - q;

    // Fast path 1: pure insertion
    if (c1 == 0) {
        aligned1 = seq1.substr(0, p) + std::string(c2, '-') + seq1.substr(n1 - q);
        aligned2 = seq2;
        return true;
    }
    // Fast path 2: pure deletion
    if (c2 == 0) {
        aligned1 = seq1;
        aligned2 = seq2.substr(0, p) + std::string(c1, '-') + seq2.substr(n2 - q);
        return true;
    }
    // Fast path 3: isolated single-base SNP
    if (c1 == 1 && c2 == 1) {
        aligned1 = seq1;
        aligned2 = seq2;
        return true;
    }
    // Guard memory for rare huge structural cores (>2000 x 2000) -> fallback to external aligner
    if (c1 * c2 > 4000000ULL) {
        return false;
    }

    const int SC_MATCH = 2;
    const int SC_MISMATCH = -2;
    const int SC_GAP_OPEN = -6;
    const int SC_GAP_EXTEND = -1;
    const int NEG_INF = -1000000000;

    const size_t cols = c2 + 1;
    std::vector<int> prevM(cols, NEG_INF), prevIx(cols, NEG_INF), prevIy(cols, NEG_INF);
    std::vector<int> currM(cols, NEG_INF), currIx(cols, NEG_INF), currIy(cols, NEG_INF);
    std::vector<uint8_t> trace((c1 + 1) * cols, 0);

    prevM[0] = 0;
    for (size_t j = 1; j <= c2; ++j) {
        prevIy[j] = SC_GAP_OPEN + static_cast<int>(j) * SC_GAP_EXTEND;
    }

    for (size_t i = 1; i <= c1; ++i) {
        currM[0] = NEG_INF;
        currIx[0] = SC_GAP_OPEN + static_cast<int>(i) * SC_GAP_EXTEND;
        currIy[0] = NEG_INF;
        const char a_ch = seq1[p + i - 1];
        const size_t row_off = i * cols;

        for (size_t j = 1; j <= c2; ++j) {
            const char b_ch = seq2[p + j - 1];
            const int sub = (a_ch == b_ch) ? SC_MATCH : SC_MISMATCH;

            // State M (0)
            int bestM = prevM[j - 1];
            uint8_t ptrM = 0;
            if (prevIx[j - 1] > bestM) { bestM = prevIx[j - 1]; ptrM = 1; }
            if (prevIy[j - 1] > bestM) { bestM = prevIy[j - 1]; ptrM = 2; }
            currM[j] = bestM + sub;

            // State Ix (1): deletion from seq1 (a_ch vs '-')
            int open_from_M = prevM[j] + SC_GAP_OPEN + SC_GAP_EXTEND;
            int ext_from_Ix = prevIx[j] + SC_GAP_EXTEND;
            int open_from_Iy = prevIy[j] + SC_GAP_OPEN + SC_GAP_EXTEND;
            int bestIx = open_from_M;
            uint8_t ptrIx = 0;
            if (ext_from_Ix > bestIx) { bestIx = ext_from_Ix; ptrIx = 1; }
            if (open_from_Iy > bestIx) { bestIx = open_from_Iy; ptrIx = 2; }
            currIx[j] = bestIx;

            // State Iy (2): insertion into seq1 ('-' vs b_ch)
            int open_y_M = currM[j - 1] + SC_GAP_OPEN + SC_GAP_EXTEND;
            int open_y_Ix = currIx[j - 1] + SC_GAP_OPEN + SC_GAP_EXTEND;
            int ext_y_Iy = currIy[j - 1] + SC_GAP_EXTEND;
            int bestIy = open_y_M;
            uint8_t ptrIy = 0;
            if (open_y_Ix > bestIy) { bestIy = open_y_Ix; ptrIy = 1; }
            if (ext_y_Iy > bestIy) { bestIy = ext_y_Iy; ptrIy = 2; }
            currIy[j] = bestIy;

            trace[row_off + j] = static_cast<uint8_t>(ptrM | (ptrIx << 2) | (ptrIy << 4));
        }
        prevM.swap(currM);
        prevIx.swap(currIx);
        prevIy.swap(currIy);
    }

    int end_score = prevM[c2];
    uint8_t state = 0;
    if (prevIx[c2] > end_score) { end_score = prevIx[c2]; state = 1; }
    if (prevIy[c2] > end_score) { end_score = prevIy[c2]; state = 2; }

    std::string core1_al, core2_al;
    core1_al.reserve(c1 + c2);
    core2_al.reserve(c1 + c2);
    size_t i = c1, j = c2;
    while (i > 0 || j > 0) {
        if (i == 0) {
            core1_al.push_back('-');
            core2_al.push_back(seq2[p + (--j)]);
        } else if (j == 0) {
            core1_al.push_back(seq1[p + (--i)]);
            core2_al.push_back('-');
        } else {
            const uint8_t tb = trace[i * cols + j];
            if (state == 0) {
                state = tb & 3;
                core1_al.push_back(seq1[p + (--i)]);
                core2_al.push_back(seq2[p + (--j)]);
            } else if (state == 1) {
                state = (tb >> 2) & 3;
                core1_al.push_back(seq1[p + (--i)]);
                core2_al.push_back('-');
            } else {
                state = (tb >> 4) & 3;
                core1_al.push_back('-');
                core2_al.push_back(seq2[p + (--j)]);
            }
        }
    }
    std::reverse(core1_al.begin(), core1_al.end());
    std::reverse(core2_al.begin(), core2_al.end());

    aligned1.clear();
    aligned2.clear();
    aligned1.reserve(p + core1_al.size() + q);
    aligned2.reserve(p + core2_al.size() + q);
    aligned1.append(seq1, 0, p).append(core1_al).append(seq1, n1 - q, q);
    aligned2.append(seq2, 0, p).append(core2_al).append(seq2, n2 - q, q);
    return true;
}

map<int,tuple<string,int,string,int>> sequenceAlignmentMuscle(const std::string &seq1, const std::string &seq2, int start_pos) {
    map<int,tuple<string,int,string,int>> rlts;
    std::string bestAlignedSeq1, bestAlignedSeq2;
    if (!alignPairwiseAffine(seq1, seq2, bestAlignedSeq1, bestAlignedSeq2)) {
        std::string alignmentResult = runMuscle(seq1, seq2);
        extractMuscleSequences(alignmentResult, bestAlignedSeq1, bestAlignedSeq2);
        if (bestAlignedSeq1.empty() || bestAlignedSeq2.empty() || bestAlignedSeq1.size() != bestAlignedSeq2.size()) {
            throw std::runtime_error("External MUSCLE aligner returned empty or malformed alignment");
        }
    }
    map<int,tuple<string,int,string,int>> allvars = Alignment2VarsMap(bestAlignedSeq1,bestAlignedSeq2,start_pos);
    
    for (const auto &entry : allvars) {
        int key = entry.first;
        const auto &value = entry.second;
        // 使用 std::get 访问 tuple 元素
        string var_type = std::get<0>(value);
        int var_len = std::get<1>(value);
        string var_detail = std::get<2>(value);
        int var_pos_seq2 = std::get<3>(value);  // 新增：seq2原生坐标
        rlts[key] = make_tuple(var_detail,var_len,var_type,var_pos_seq2);
    }
    return rlts;
}


vector<string> intersectMultipleVectors(vector<vector<string>>& vectors) {//多个字符向量求交集
    if (vectors.empty()) return {};
    // 初始化结果为第一个 vector
    vector<string> result = vectors[0];
    sort(result.begin(), result.end());
    for (size_t i = 1; i < vectors.size(); ++i) {
        vector<string> temp;
        // 计算当前结果与下一个 vector 的交集
        sort(vectors[i].begin(), vectors[i].end());
        set_intersection(result.begin(), result.end(),
                              vectors[i].begin(), vectors[i].end(),
                              back_inserter(temp));
        // 更新结果
        result = move(temp);
        // 如果结果为空，提前结束
        if (result.empty()) break;
    }
    return result;
}


vector<string> unionMultipleVectors(const vector<vector<string>>& vectors) {
    if (vectors.empty()) return {};
    // 初始化结果为排序后的第一个向量
    vector<string> result = vectors[0];
    sort(result.begin(), result.end());
    for (size_t i = 1; i < vectors.size(); ++i) {
        vector<string> temp = vectors[i];
        // 对当前向量排序
        sort(temp.begin(), temp.end());
        vector<string> unionResult;
        // 计算并集
        set_union(result.begin(), result.end(),
                  temp.begin(), temp.end(),
                  back_inserter(unionResult));
        // 更新结果
        result = move(unionResult);
    }
    return result;
}

vector<string> unionMultipleVectorsold(const vector<vector<string>>& vectors) {//多个字符向量求并集
    if (vectors.empty()) return {};
    // 初始化结果为第一个向量
    vector<string> result = vectors[0];
    for (size_t i = 1; i < vectors.size(); ++i) {
        vector<string> temp;
        // 计算当前结果与下一个向量的并集
        set_union(result.begin(), result.end(),
                       vectors[i].begin(), vectors[i].end(),
                       back_inserter(temp));
        // 更新结果
        result = move(temp);
    }
    return result;
}


// 比对参数
const int MATCH = 1;
const int MISMATCH = -1;
const float GAP_OPEN_PENALTY = -2.0f;
const float GAP_EXTENSION_PENALTY = -1.5f;

int getMatchScore(char a, char b) {
    return (a == b) ? MATCH : MISMATCH;
}

// 比对得分矩阵
struct AlignmentResult {
    string aligned_s1;
    string aligned_s2;
    int score;
};

// 全局比对（Needleman-Wunsch）
vector<AlignmentResult> needleman_wunsch(const string& s1, const string& s2, int match = 1, int mismatch = -1, int gap = -2) {
    int n = s1.size() + 1;
    int m = s2.size() + 1;

    // 初始化得分矩阵和回溯矩阵
    vector<vector<int>> score_matrix(n, vector<int>(m, 0));
    vector<vector<vector<pair<int, int>>>> traceback_matrix(n, vector<vector<pair<int, int>>>(m));

    // 初始化第一列和第一行
    for (int i = 1; i < n; ++i) {
        score_matrix[i][0] = gap * i;
        traceback_matrix[i][0].push_back({i - 1, 0});
    }
    for (int j = 1; j < m; ++j) {
        score_matrix[0][j] = gap * j;
        traceback_matrix[0][j].push_back({0, j - 1});
    }

    // 填充矩阵
    for (int i = 1; i < n; ++i) {
        for (int j = 1; j < m; ++j) {
            int match_score = score_matrix[i - 1][j - 1] + (s1[i - 1] == s2[j - 1] ? match : mismatch);
            int delete_score = score_matrix[i - 1][j] + gap;
            int insert_score = score_matrix[i][j - 1] + gap;

            int max_score = max({match_score, delete_score, insert_score});
            score_matrix[i][j] = max_score;

            if (max_score == match_score) traceback_matrix[i][j].push_back({i - 1, j - 1});
            if (max_score == delete_score) traceback_matrix[i][j].push_back({i - 1, j});
            if (max_score == insert_score) traceback_matrix[i][j].push_back({i, j - 1});
        }
    }

    // 回溯以生成所有最优比对
    function<vector<AlignmentResult>(int, int, string, string, int)> traceback;
    traceback = [&](int i, int j, string aligned_s1, string aligned_s2, int score) -> vector<AlignmentResult> {
        if (i == 0 && j == 0) {
            return {{string(aligned_s1.rbegin(), aligned_s1.rend()), string(aligned_s2.rbegin(), aligned_s2.rend()), score}};
        }
        vector<AlignmentResult> alignments;
        for (auto& prev : traceback_matrix[i][j]) {
            int prev_i = prev.first;
            int prev_j = prev.second;
            int new_score = score;
            if (prev_i == i - 1 && prev_j == j - 1) {
                new_score += s1[i - 1] == s2[j - 1] ? match : mismatch;
            } else {
                new_score += gap;
            }
            string new_aligned_s1 = aligned_s1 + (prev_i == i - 1 ? s1[i - 1] : '-');
            string new_aligned_s2 = aligned_s2 + (prev_j == j - 1 ? s2[j - 1] : '-');
            auto res = traceback(prev_i, prev_j, new_aligned_s1, new_aligned_s2, new_score);
            alignments.insert(alignments.end(), res.begin(), res.end());
        }
        return alignments;
    };

    return traceback(n - 1, m - 1, "", "", score_matrix[n - 1][m - 1]);
}

// 找出变异位点
vector<tuple<int, string, string, string, int,int>> find_variations(const string& aligned_s1, const string& aligned_s2, int score , int closure_source=0, int closure_sink=0) {
    vector<tuple<int, string, string, string, int,int>> variations;
    int i = 0;
    while (i < aligned_s1.size()) {
        if (aligned_s1[i] == '-' && aligned_s2[i] != '-') {
            int start = i;
            while (i < aligned_s1.size() && aligned_s1[i] == '-' && aligned_s2[i] != '-') i++;
            string insertion_seq = aligned_s2.substr(start, i - start);
            variations.push_back(make_tuple(start + 1, "Insertion", string(i - start, '-'), insertion_seq, closure_source,closure_sink));
        } else if (aligned_s1[i] != '-' && aligned_s2[i] == '-') {
            int start = i;
            while (i < aligned_s1.size() && aligned_s1[i] != '-' && aligned_s2[i] == '-') i++;
            string deletion_seq = aligned_s1.substr(start, i - start);
            variations.push_back(make_tuple(start + 1, "Deletion", deletion_seq, string(i - start, '-'), closure_source,closure_sink));
        } else if (aligned_s1[i] != aligned_s2[i]) {
            variations.push_back(make_tuple(i + 1, "SNP", string(1, aligned_s1[i]), string(1, aligned_s2[i]), closure_source,closure_sink));
        }
        i++;
    }
    return variations;
}
//  //序列比对


//######
using Graph = std::unordered_map<int, std::vector<int>>;
using Paths = std::vector<std::vector<int>>;
using Closure = std::tuple<int, int, Paths>;

int refpathindex(const std::vector<int>& ref_unitig_path, int refnode, int start){
    if (start < 0) start = 0;
    for (int i = start; i < (int)ref_unitig_path.size(); ++i) {
        if (ref_unitig_path[i] == refnode) return i;
    }
    return -1;
}

static vector<int> intersectSortedIntVectors(const vector<int>& a, const vector<int>& b) {
    vector<int> out;
    if (a.empty() || b.empty()) return out;
    out.reserve(min(a.size(), b.size()));
    set_intersection(a.begin(), a.end(), b.begin(), b.end(), back_inserter(out));
    return out;
}

static vector<int> intersectMultipleSortedIntVectors(const vector<const vector<int>*>& vecs) {
    if (vecs.empty()) return {};
    vector<int> res = *vecs[0];
    for (size_t i = 1; i < vecs.size() && !res.empty(); ++i) {
        res = intersectSortedIntVectors(res, *vecs[i]);
    }
    return res;
}

static vector<int> buildSortedColorIds(const vector<string>& colnames, const map<string, int>& ColorIds) {
    vector<int> ids;
    ids.reserve(colnames.size());
    for (const string& col : colnames) {
        auto it = ColorIds.find(col);
        if (it != ColorIds.end()) ids.push_back(it->second);
    }
    sort(ids.begin(), ids.end());
    ids.erase(unique(ids.begin(), ids.end()), ids.end());
    return ids;
}

void dfsrbvdp(const Graph& graph, int node, unordered_map<int, CCDBG::U_msg>& inner_unitigs, vector<int> &path, unordered_map<int, bool>& visited_nodes, const vector<int>& cur_colids, vector<vector<int>>& validPaths, size_t max_paths, size_t &dfs_steps, size_t max_steps, bool &truncated) //Reference-based Vertex-disjoint Paths with online color-consistency pruning (thread-safe)
{
    if (truncated || cur_colids.empty()) return;
    if (max_paths > 0) {
        if (++dfs_steps > max_steps || validPaths.size() >= max_paths) {
            truncated = true;
            return;
        }
    }
    path.push_back(node);
    visited_nodes[node] = true;

    // 如果路径长度 >= 3 且当前节点 is_ref == true，记录路径并终止递归
    if (path.size() >= 3 && inner_unitigs[node].is_ref) {
        validPaths.push_back(path);
        if (max_paths > 0 && validPaths.size() >= max_paths) {
            truncated = true;
        }
        visited_nodes[node] = false;  // 允许其他路径访问该节点
        path.pop_back();
        return;
    }

    // 遍历邻接节点
    for (int neighbor : graph.at(node)) {
        if (truncated) break;
        if (visited_nodes[neighbor]) continue; // 避免重复访问

        // 如果路径长度 == 1 且下一个节点 is_ref == true，直接停止该分支
        if (path.size() == 1 && inner_unitigs[neighbor].is_ref) continue;

        // 继续深度搜索（在线颜色交集剪枝：无共同样本支持的嵌合分支立即剪枝）
        if (!inner_unitigs[neighbor].is_ref || (path.size() >= 2 && inner_unitigs[neighbor].is_ref)) {
            vector<int> next_colids = intersectSortedIntVectors(cur_colids, inner_unitigs[neighbor].u_colids);
            if (next_colids.empty()) continue;
            dfsrbvdp(graph, neighbor, inner_unitigs, path, visited_nodes, next_colids, validPaths, max_paths, dfs_steps, max_steps, truncated);
        }
    }

    // 回溯
    visited_nodes[node] = false;
    path.pop_back();
}

// 查找所有从 s 出发且终点 is_ref 为 true 的颜色一致路径（线程安全，在线颜色剪枝 + 可选 max_paths 上限）
vector<vector<int>> findrbvdPaths(int s, const Graph &graph, unordered_map<int, CCDBG::U_msg>& inner_unitigs, size_t max_paths = 1000, bool *out_truncated = nullptr) {
    vector<vector<int>> validPaths;
    if (inner_unitigs[s].u_colids.empty()) {
        if (out_truncated != nullptr) *out_truncated = false;
        return validPaths;
    }
    vector<int> path;
    unordered_map<int, bool> visited_nodes;
    size_t dfs_steps = 0;
    size_t max_steps = (max_paths > 0) ? (max_paths * 200ULL) : 0ULL;
    bool truncated = false;
    dfsrbvdp(graph, s, inner_unitigs, path, visited_nodes, inner_unitigs[s].u_colids, validPaths, max_paths, dfs_steps, max_steps, truncated);
    if (out_truncated != nullptr) *out_truncated = truncated;
    return validPaths;
}



vector<int> inner_ref_path(int& begin,int& end,vector<int>& ref_unitig_path,unordered_map<int,int>& ref_unitig_pos){
    vector<int> ref_path(ref_unitig_path.begin()+ref_unitig_pos[begin]+1,ref_unitig_path.begin()+ref_unitig_pos[end]-1);
    return ref_path;
}              

Paths find_all_paths(const Graph& graph, int start, int end,unordered_map<int, CCDBG::U_msg>& inner_unitigs,vector<int>& inner_ref_nodes, unordered_map<int,unordered_set<int>>& nodes_pair) {
    Paths paths;
    std::stack<std::pair<int, std::vector<int>>> stack;
    stack.push({start, {start}});
    bool nominmal =false;
    while (!stack.empty()) {
        auto p = stack.top();
        stack.pop();
        int vertex = p.first;
        std::vector<int> path = p.second;
        for (int next : graph.at(vertex)) {
            if (next!=end && (inner_unitigs[next].is_ref || (inner_unitigs[next].pref > inner_unitigs[end].pref && inner_unitigs[start].pref < inner_unitigs[end].pref) ) ) {//|| inner_unitigs[next].pref>inner_unitigs[start].pref
                //if(next==5104) cout<< end << "\t" << inner_unitigs[next].pref << "\t" << inner_unitigs[end].pref << endl;
                continue;
            }
            if(graph.at(next).size()>1 && false){
                for(int refnode : inner_ref_nodes){
                    if (nodes_pair[next].find(refnode) != nodes_pair[next].end()){
                        nominmal=true;
                        break;
                    }
                }
            }
            if(nominmal){
                nominmal=false;
                continue;
            }
            if (next == end) {
                paths.push_back(path);
                paths.back().push_back(next);
            } else{ 
                std::vector<int> new_path = path;
                new_path.push_back(next);
                stack.push({next, new_path});
            }
        }    
    }
    return paths;
}


pair<bool,vector<int>> is_minimal_closure_path(const Graph& graph, vector<int>& path,vector<int>& inner_ref_nodes,vector<int>& inner_source_id,vector<int>& inner_sink_id,vector<int>& ref_unitig_path,unordered_map<int,int>& ref_unitig_pos, unordered_map<int, CCDBG::U_msg>& inner_unitigs,unordered_map<int,unordered_set<int>>& nodes_pair,vector<int>& occurred_unitigs){
    std::unordered_set<int> all_nodes;
    all_nodes.insert(path.begin() + 1, path.end() - 1);
    std::unordered_set<int> out_nodes, in_nodes;
    std::unordered_set<int> ref_out, ref_in;
    for (int node : all_nodes) {
        nodes_pair[node].insert(path.back());
        nodes_pair[path[0]].insert(node);
        if (std::find(inner_source_id.begin(), inner_source_id.end(), node) != inner_source_id.end()) out_nodes.insert(node);
        if (std::find(inner_sink_id.begin(), inner_sink_id.end(), node) != inner_sink_id.end()) in_nodes.insert(node);
    }
    for (int node : inner_ref_nodes) {
        if (std::find(inner_source_id.begin(), inner_source_id.end(), node) != inner_source_id.end()) ref_out.insert(node);
        if (std::find(inner_sink_id.begin(), inner_sink_id.end(), node) != inner_sink_id.end()) ref_in.insert(node);
    }
    for(int node: out_nodes){
        for(int refnode: ref_in){
            if (inner_unitigs[node].pref < inner_unitigs[refnode].pref){
                if(nodes_pair[node].find(refnode) != nodes_pair[node].end()) return {false,{}};
                if (!find_all_paths(graph,node,refnode,inner_unitigs,inner_ref_nodes,nodes_pair).empty()){
                    nodes_pair[node].insert(refnode);
                    return {false,{}};
                } 
            }
            else return {false,{}};
        } 
    }
    for(int refnode: ref_out){
        for(int node: in_nodes){
            if (inner_unitigs[refnode].pref<inner_unitigs[node].pref){
                if(nodes_pair[refnode].find(node) != nodes_pair[refnode].end()) return {false,{}};
                if (!find_all_paths(graph,refnode,node,inner_unitigs,inner_ref_nodes,nodes_pair).empty()){
                    nodes_pair[refnode].insert(node);
                    return {false,{}};
                } 
            }
            else return {false,{}};
        } 
    }
    vector<int> unseen_unitigs;
    for (int num : all_nodes) {
        // 如果 num 不在 v2 中，则将其加入 diff
        if (std::find(occurred_unitigs.begin(), occurred_unitigs.end(), num) == occurred_unitigs.end()) {
            unseen_unitigs.push_back(num);
            occurred_unitigs.push_back(num);
        }
    }
    return {true,unseen_unitigs};
}


std::vector<Closure> find_minimal_closures(const Graph& graph ,vector<int>& inner_source_id,vector<int>& inner_sink_id,vector<int>& ref_unitig_path,unordered_map<int,int>& ref_unitig_pos,unordered_map<int, CCDBG::U_msg>& inner_unitigs) {
    std::vector<Closure> minimal_closures;
    std::vector<int> inner_source_id_isref;
    std::vector<int> inner_sink_id_isref;
    unordered_map<int,vector<int>> sources_minimal_closures_sink;
    unordered_map<int,unordered_set<int>> nodes_pair;//对ref记录以ref为起点所到达点，对非ref记录
    vector<int> occurred_unitigs;
    for (int& node :ref_unitig_path){
        if(std::find(inner_sink_id.begin(), inner_sink_id.end(), node) != inner_sink_id.end()) inner_sink_id_isref.push_back(node);
    }  
    for (auto it = ref_unitig_path.rbegin(); it != ref_unitig_path.rend(); ++it) {
        if(std::find(inner_source_id.begin(), inner_source_id.end(), *it) != inner_source_id.end()) inner_source_id_isref.push_back(*it);
    }
    for (int& source_closures : inner_source_id_isref) {
        for (int& sink_closures : inner_sink_id_isref) {
            if (source_closures == sink_closures || (ref_unitig_pos[source_closures]+1)>=ref_unitig_pos[sink_closures]) continue;
            vector<int> inner_ref_nodes = inner_ref_path(source_closures,sink_closures,ref_unitig_path,ref_unitig_pos);
            Paths paths = find_all_paths(graph,source_closures,sink_closures,inner_unitigs,inner_ref_nodes,nodes_pair);
            //0915test  cout << "closures_source\t" << source_closures<< "\tclosures_sink\t"<< sink_closures<<"\t" << paths.size() << endl;//0915test
            if (paths.empty()) continue;
            vector<pair<vector<int>,vector<int>>> paths_rlt;
            vector<int> closure_ref_path(ref_unitig_path.begin()+ref_unitig_pos[source_closures],ref_unitig_path.begin()+ref_unitig_pos[sink_closures]+1);
            Paths closures_paths;
            for(vector<int>& path : paths){
                pair<bool,vector<int>> minimal_rlt = is_minimal_closure_path(graph, path,inner_ref_nodes,inner_source_id,inner_sink_id,ref_unitig_path,ref_unitig_pos,inner_unitigs,nodes_pair,occurred_unitigs);
                if(minimal_rlt.first){
                    closures_paths.push_back(path);
                } 
            }
            if(!closures_paths.empty()){
                closures_paths.push_back(closure_ref_path);
                minimal_closures.emplace_back(source_closures, sink_closures, closures_paths);
            } 
        }
    }
    return minimal_closures;
}

//###考虑ref情况下查找最小闭合路径###


//查找current到target的全部路径
void Paths_DFS(const std::unordered_map<int, std::vector<int>>& graph, 
         int current, int target, 
         std::vector<int>& path, 
         std::vector<std::vector<int>>& allPaths) {
    // 如果当前节点是目标节点，记录路径
    if (current == target) {
        allPaths.push_back(path);
        return;
    }

    // 遍历当前节点的邻居
    if (graph.find(current) != graph.end()) {
        for (int neighbor : graph.at(current)) {
            // 防止走回头路，避免重复访问
            path.push_back(neighbor);
            Paths_DFS(graph, neighbor, target, path, allPaths);
            path.pop_back();  // 回溯
        }
    }
}

std::vector<std::vector<int>> findAllPaths(const std::unordered_map<int, std::vector<int>>& graph, int start, int end) {
    std::vector<int> path = {start};
    std::vector<std::vector<int>> allPaths;
    Paths_DFS(graph, start, end, path, allPaths);
    return allPaths;
}

string reverse_complementn(string seq,string strand)
 {
     if(strand=="+") return seq;
     string rlt="";
     for(int i=0; i<=seq.size(); i++)
     {
         switch (seq[i])
         {
             case 'A':
                rlt+='T'; break;
            case 'T':
                rlt+= 'A'; break;
            case 'G':
                rlt+= 'C'; break;
            case 'C':
                rlt+= 'G'; break;
            default:
                break;
        }
    }
    reverse(rlt.begin(),rlt.end());
    return rlt;
}

string vector2str(vector<string> v){
    string rlt="";
    for (string& u :v){
        rlt+=u+" ";
    }
    return rlt;
}

string double_vector2str(vector<double> v){
    string rlt="";
    for (double& u :v){
        rlt+=to_string(u)+"\t";
    }
    return rlt;
}

string int_vector2str(vector<int> v){
    string rlt="";
    for (int& u :v){
        rlt+=to_string(u)+"\t";
    }
    return rlt;
}

string getrefseqs(string referencegenome){
    if(referencegenome=="") return referencegenome;
	ifstream ref;
	ref.open(referencegenome, ios::in);
	if (!ref.is_open())
	{
		cout << "Can not open the file " << referencegenome << endl;
		return "";
	}
	string s;
	string seqs = "";
	while (getline(ref, s))
	{
		if(s.substr(0,1)==">") continue;
		s.erase(std::remove(s.begin(), s.end(), '\n'), s.end());
		seqs+=s;
	}
	ref.close();
	return seqs;
}


std::vector<int> findRefPath(const std::unordered_map<int, std::vector<int>>& bubble_graph, const std::unordered_map<int, bool>& isref_map, int sourceid) {
    std::vector<int> path;
    int current_node = sourceid;
    while (isref_map.at(current_node)) {
        path.push_back(current_node);
        // 找到下一个符合条件的邻居
        bool found_next = false;
        for (int neighbor : bubble_graph.at(current_node)) {
            if (isref_map.at(neighbor)) {
                current_node = neighbor;
                found_next = true;
                break;
            }
        }
        // 如果没有找到符合条件的邻居，结束遍历
        if (!found_next) break;
    }
    return path;
}

CCDBG::CCDBG(ColoredCDBG<MyBool> &graph) : ccdbg(graph)
{
    cout << "CCDBG initialized!" << endl;
}

void CCDBG::setUnitigId(const string &outpre,const string &referencegenome)
{
    cout << "CCDBG::setUnitigId(): Setting Unitig Id" << endl;
    const string outpath = outpre + "_Unitig_Id.tsv";
    ofstream output(outpath, ofstream::out);
    if (!output.is_open()) {
        throw std::runtime_error("Cannot open output file: " + outpath);
    }
    output << "unitig_id\tstrand\tseq\n";
    vector<pair<string, UnitigColorMap<MyBool>>> sorted_unitigs;
    sorted_unitigs.reserve(ccdbg.size());
    for (const auto &unitig : ccdbg)
    {
        sorted_unitigs.emplace_back(unitig.referenceUnitigToString(), unitig);
    }
    sort(sorted_unitigs.begin(), sorted_unitigs.end(),
         [](const pair<string, UnitigColorMap<MyBool>> &a, const pair<string, UnitigColorMap<MyBool>> &b) {
             if (a.first != b.first) return a.first < b.first;
             return a.second.strand < b.second.strand;
         });
    size_t id = 0;
    for (auto &entry : sorted_unitigs)
    {
        const auto &unitig = entry.second;
        (unitig.getData()->getData(unitig))->set_id(++id);
        output << id << "\t" << (unitig.strand ? "+" : "-") << "\t" << entry.first << "\n";
    }
    output.close();
    if (!output) {
        throw std::runtime_error("Failed writing output file: " + outpath);
    }
}

map<string, int> CCDBG::setColorId(ofstream &colorfiles)
{
    size_t id = 0;
    map<string, int, less<string>> ColorIds;
    vector<string> colnames = ccdbg.getColorNames();
    sort(colnames.begin(),colnames.end());

    auto it = std::adjacent_find(colnames.begin(), colnames.end());
    if (it == colnames.end()) {
        std::cout << "No duplicates found." << std::endl;
    } else {
        std::cout << "Duplicates found:" << std::endl;
        // 循环查找所有重复项
        while (it != colnames.end()) {
            std::cout << " - " << *it << std::endl;
            // 继续找下一个
            it = std::adjacent_find(it + 1, colnames.end());
        }
    }

    for (const string &color : colnames){
        ColorIds[color] = id++;
        } 
    /*for(auto it=ColorIds.begin(); it!=ColorIds.end(); it++){
        cout << "key: " << it->first << " , value: " << it->second << ".\n";
    }*/
    colorfiles <<"ColorName\tColorId\n";
    for(auto it=ColorIds.begin(); it!=ColorIds.end(); it++) colorfiles << it->first << "\t" << it->second << "\n";
    cout<< "colnames\t"<<colnames.size()<<endl<<"ColorIds\t"<<ColorIds.size()<<endl;
    return ColorIds;
}

int CCDBG::getColorId(const map<string, int> &ColorIds,const string &colorname)
{
    auto it = ColorIds.find(colorname);
    if (it != ColorIds.end()) return it->second;
    return -1;
}

void CCDBG::printInfo(const bool &verbose, const string &outpre)
{
    if (verbose)
    {
        cout << ">>>>>>>>>Bifrost Graph Information>>>>>>>>>" << endl;
        cout << "k:" << ccdbg.getK() << "\t"; //Length of k-mers of the graph.
        cout << "g:" << ccdbg.getG() << "\t";
        cout << "NbColors:" << ccdbg.getNbColors() << "\t";//the number of colors in the graph.
        cout << "nbKmer:" << ccdbg.nbKmers() << "\t";
        cout << "nbUnitig:" << ccdbg.size() << "\t";
        cout << "length:" << ccdbg.length() << "\n";
        cout << "Samples:\n";
        vector<string> colors = ccdbg.getColorNames();//a vector of strings for which each string is either a color name or an empty string if the color ID is invalid or if the colors have not yet been mapped to the unitigs.
        for (string &col : colors)
        {
            cout << col << endl;
        }
        cout << ">>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>" << endl;
    }
    const string outpath = outpre + "_graph_info.txt";
    ofstream output(outpath, ofstream::out);
    if (!output.is_open()) {
        throw std::runtime_error("Cannot open output file: " + outpath);
    }
    output << "k:" << ccdbg.getK() << "\t";
    output << "g:" << ccdbg.getG() << "\t";
    output << "NbColors:" << ccdbg.getNbColors() << "\t";
    output << "nbKmer:" << ccdbg.nbKmers() << "\t";
    output << "nbUnitig:" << ccdbg.size() << "\t";
    output << "length:" << ccdbg.length() << "\t";
    vector<string> colors = ccdbg.getColorNames();
    for (string &col : colors)
    {
        output << col << endl;
    }
    output.close();
    if (!output) {
        throw std::runtime_error("Failed writing output file: " + outpath);
    }
}


void CCDBG::clearMarking(const unordered_set<UnitigColorMap<MyBool>, UnitigMapHash<DataAccessor<MyBool>, DataStorage<MyBool>>> &set_km_seen)
{
    for (const auto &ucm : set_km_seen)
    {

        MyBool *da_ucm = ucm.getData()->getData(ucm);

        da_ucm->clear(ucm);
    }
}

static string get_basename(const string& path) {
    size_t pos = path.find_last_of('/');
    return (pos == string::npos) ? path : path.substr(pos + 1);
}

static string resolveReferenceColorName(const map<string, int>& ColorIds, const string& referencegenome) {
    if (referencegenome.empty()) return "";
    if (ColorIds.find(referencegenome) != ColorIds.end()) return referencegenome;
    string target_base = get_basename(referencegenome);
    for (const auto& kv : ColorIds) {
        if (get_basename(kv.first) == target_base) {
            cout << "[INFO] Matched -r reference '" << referencegenome << "' to graph color '" << kv.first << "' (by basename)" << endl;
            return kv.first;
        }
    }
    string target_id = get_seq_id(referencegenome);
    for (const auto& kv : ColorIds) {
        if (get_seq_id(kv.first) == target_id) {
            cout << "[INFO] Matched -r reference '" << referencegenome << "' to graph color '" << kv.first << "' (by sample ID)" << endl;
            return kv.first;
        }
    }
    cout << "[WARN] Reference '" << referencegenome << "' not found in graph colors; NonRef/reference-free bubbles will use major-allele backbone" << endl;
    return "";
}

static vector<int> findMajorAlleleBackbone(const Graph& bubble_graph, const unordered_map<int, CCDBG::U_msg>& inner_unitigs, int sourceid, int sinkid) {
    // BFS from sourceid to collect reachable nodes inside the bubble DAG
    unordered_set<int> reachable;
    queue<int> q;
    q.push(sourceid);
    reachable.insert(sourceid);
    while (!q.empty()) {
        int u = q.front(); q.pop();
        auto it = bubble_graph.find(u);
        if (it == bubble_graph.end()) continue;
        for (int v : it->second) {
            if (inner_unitigs.find(v) == inner_unitigs.end()) continue;
            if (reachable.insert(v).second) q.push(v);
        }
    }
    if (!reachable.count(sinkid)) return {};

    // Phase 1: Best-first search maximizing exact whole-path color intersection size
    // Because |C(p) ∩ C(v)| is monotonically non-increasing, the first pop of sinkid
    // is guaranteed to maximize the number of real samples traversing the full backbone.
    auto src_it = inner_unitigs.find(sourceid);
    if (src_it != inner_unitigs.end() && !src_it->second.u_colids.empty()) {
        struct BackboneState {
            size_t intersect_sz;
            size_t sum_cols;
            int node;
            vector<int> path;
            vector<int> colids;
            bool operator<(const BackboneState& o) const {
                if (intersect_sz != o.intersect_sz) return intersect_sz < o.intersect_sz;
                return sum_cols < o.sum_cols;
            }
        };
        priority_queue<BackboneState> pq;
        BackboneState init;
        init.intersect_sz = src_it->second.u_colids.size();
        init.sum_cols = src_it->second.u_cols;
        init.node = sourceid;
        init.path = {sourceid};
        init.colids = src_it->second.u_colids;
        pq.push(std::move(init));

        unordered_map<int, size_t> node_pops;
        size_t total_pops = 0;
        const size_t MAX_NODE_POPS = 64;
        const size_t MAX_TOTAL_POPS = 20000;

        while (!pq.empty() && total_pops < MAX_TOTAL_POPS) {
            BackboneState cur = pq.top();
            pq.pop();
            ++total_pops;
            if (cur.node == sinkid) {
                return cur.path;
            }
            if (++node_pops[cur.node] > MAX_NODE_POPS) continue;
            auto git = bubble_graph.find(cur.node);
            if (git == bubble_graph.end()) continue;
            for (int v : git->second) {
                if (!reachable.count(v)) continue;
                if (find(cur.path.begin(), cur.path.end(), v) != cur.path.end()) continue;
                vector<int> next_colids = intersectSortedIntVectors(cur.colids, inner_unitigs.at(v).u_colids);
                if (next_colids.empty()) continue;
                BackboneState nxt;
                nxt.intersect_sz = next_colids.size();
                nxt.sum_cols = cur.sum_cols + inner_unitigs.at(v).u_cols;
                nxt.node = v;
                nxt.path = cur.path;
                nxt.path.push_back(v);
                nxt.colids = std::move(next_colids);
                pq.push(std::move(nxt));
            }
        }
    }

    // Phase 2 fallback: if no single sample traverses sourceid->sinkid (e.g., fragmented cohort),
    // fall back to Kahn topological DAG DP maximizing (bottleneck u_cols, total u_cols).
    unordered_map<int, int> indeg;
    for (int u : reachable) indeg[u] = 0;
    for (int u : reachable) {
        auto it = bubble_graph.find(u);
        if (it == bubble_graph.end()) continue;
        for (int v : it->second) {
            if (reachable.count(v)) indeg[v]++;
        }
    }

    queue<int> topo_q;
    for (const auto& kv : indeg) {
        if (kv.second == 0) topo_q.push(kv.first);
    }
    unordered_map<int, pair<size_t, size_t>> best;
    unordered_map<int, int> parent;
    size_t src_cols = inner_unitigs.at(sourceid).u_cols;
    best[sourceid] = {src_cols, src_cols};

    while (!topo_q.empty()) {
        int u = topo_q.front(); topo_q.pop();
        auto bit = best.find(u);
        auto git = bubble_graph.find(u);
        if (git != bubble_graph.end()) {
            for (int v : git->second) {
                if (!reachable.count(v)) continue;
                if (bit != best.end()) {
                    size_t v_cols = inner_unitigs.at(v).u_cols;
                    pair<size_t, size_t> cand = {min(bit->second.first, v_cols), bit->second.second + v_cols};
                    auto vit = best.find(v);
                    if (vit == best.end() || cand > vit->second) {
                        best[v] = cand;
                        parent[v] = u;
                    }
                }
                if (--indeg[v] == 0) topo_q.push(v);
            }
        }
    }
    if (best.find(sinkid) == best.end()) return {};
    vector<int> path;
    int cur = sinkid;
    while (true) {
        path.push_back(cur);
        if (cur == sourceid) break;
        auto pit = parent.find(cur);
        if (pit == parent.end()) return {};
        cur = pit->second;
    }
    reverse(path.begin(), path.end());
    return path;
}

string ref_2str(string referencegenome){
	if (referencegenome.empty()) return "";
	ifstream ref;
	ref.open(referencegenome, ios::in);
	if (!ref.is_open())
	{
		throw std::runtime_error("Cannot open reference genome file: " + referencegenome);
	}
	string s;
	string seqs = "";
	while (getline(ref, s))
	{
		if (!s.empty() && s[0] == '>') continue;
		for (unsigned char ch : s) {
			if (std::isspace(ch)) continue;
			seqs.push_back(static_cast<char>(std::toupper(ch)));
		}
	}
	ref.close();
	if (seqs.empty()) {
		throw std::runtime_error("Reference genome file contains no sequence: " + referencegenome);
	}
	return seqs;
}

void output_single_superbubble(std::ofstream &bubbles_file, const Graph &bubble_graph, int superbubble_id) {
    for (const auto& pair : bubble_graph) {
        int parent = pair.first;
        const std::vector<int>& children = pair.second;
        
        for (int child : children) {
            bubbles_file << superbubble_id << "\t" << parent << "\t" << child << "\n";
        }
    }
}

struct BubbleDecomposeResult {
    string variations_sample_out;
    string path2empty_out;
    string error_records_out;
    string log_out;
    bool has_error = false;
    string error_msg;
};

static BubbleDecomposeResult decomposeBubbleTask(
    CCDBG::BubbleDecomposeTask &task,
    const map<string, int> &ColorIds,
    const vector<string> &id_to_seqid,
    const string &reference_str,
    size_t max_paths)
{
    BubbleDecomposeResult res;
    ostringstream vs_ss, p2e_ss, err_ss, log_ss;
    const int sourceid = task.sourceid;
    const int sinkid = task.sinkid;
    const int k = task.k;
    const size_t bubble_id = task.bubble_id;
    Graph &bubble_graph = task.bubble_graph;
    unordered_map<int, CCDBG::U_msg> &inner_unitigs = task.inner_unitigs;
    vector<int> &ref_unitig_path = task.ref_unitig_path;

    try {
        for (auto &kv : inner_unitigs) {
            kv.second.u_colids = buildSortedColorIds(kv.second.u_colnames, ColorIds);
        }
        vs_ss << "<" << sourceid << "_" << sinkid << ">\n";
        map<string, set<string>> var_samples;
        int var_start = 0, source_pos = 0, sink_pos = 0, var_len = 0;
        string curve_var = "", path_direction, temp_seq;
        bool need_reverse = false, real_seq = true;

        if (!inner_unitigs[sourceid].is_ref || !inner_unitigs[sinkid].is_ref) {
            vector<int> backbone_path = findMajorAlleleBackbone(bubble_graph, inner_unitigs, sourceid, sinkid);
            if (backbone_path.size() >= 2 && backbone_path.back() == sinkid) {
                for (auto &kv : inner_unitigs) kv.second.is_ref = false;
                for (int bid : backbone_path) inner_unitigs[bid].is_ref = true;

                string backbone_full_seq = (inner_unitigs[backbone_path[0]].u_strand == "+") ? inner_unitigs[backbone_path[0]].u_seq : inner_unitigs[backbone_path[0]].u_seq_;
                for (size_t bi = 1; bi < backbone_path.size(); ++bi) {
                    string tseq = (inner_unitigs[backbone_path[bi]].u_strand == "+") ? inner_unitigs[backbone_path[bi]].u_seq : inner_unitigs[backbone_path[bi]].u_seq_;
                    if (tseq.size() >= (size_t)(k - 1)) backbone_full_seq += tseq.substr(k - 1);
                }

                for (int node : backbone_path) {
                    if (inner_unitigs[node].u_successors < 2) continue;
                    bool _paths_truncated = false;
                    vector<vector<int>> disjointpaths = findrbvdPaths(node, bubble_graph, inner_unitigs, max_paths, &_paths_truncated);
                    if (_paths_truncated) {
                        log_ss << "[WARN] SARSfrost --max-paths=" << max_paths << " cap hit at NonRef bubble=" << bubble_id << " node=" << node << "; skipping exponential expansion\n";
                        continue;
                    }
                    int ref_begin_index = refpathindex(backbone_path, node, 0);
                    if (ref_begin_index < 0) continue;
                    for (const auto &nonrefpath : disjointpaths) {
                        int ref_end_index = refpathindex(backbone_path, nonrefpath.back(), ref_begin_index);
                        if (ref_end_index <= ref_begin_index) continue;
                        string path1_seq = (inner_unitigs[node].u_strand == "+") ? inner_unitigs[node].u_seq : inner_unitigs[node].u_seq_;
                        for (int i = ref_begin_index + 1; i <= ref_end_index; ++i) {
                            string tseq = (inner_unitigs[backbone_path[i]].u_strand == "+") ? inner_unitigs[backbone_path[i]].u_seq : inner_unitigs[backbone_path[i]].u_seq_;
                            if (tseq.size() >= (size_t)(k - 1)) path1_seq += tseq.substr(k - 1);
                        }
                        long long _pos1 = (long long)inner_unitigs[node].u_len - (k - 1);
                        long long _len1 = (long long)min(path1_seq.length() - inner_unitigs[backbone_path[ref_end_index]].u_len - inner_unitigs[node].u_len + 2 * (k - 1), path1_seq.length() - inner_unitigs[node].u_len + (k - 1));
                        if (_pos1 < 0 || (size_t)_pos1 > path1_seq.length() || _len1 <= 0) continue;
                        path1_seq = path1_seq.substr((size_t)_pos1, (size_t)_len1);
                        size_t found_local = backbone_full_seq.find(path1_seq);
                        int local_var_start = (found_local == string::npos) ? 0 : static_cast<int>(found_local);

                        string path2_seq = "";
                        vector<PathUnitigInterval> unitig_interval;
                        int interval_begin = 1;
                        bool local_real_seq = true;
                        vector<int> path2_colids = inner_unitigs[nonrefpath[0]].u_colids;
                        for (int nonrefnode : nonrefpath) {
                            path2_colids = intersectSortedIntVectors(path2_colids, inner_unitigs[nonrefnode].u_colids);
                            if (inner_unitigs[nonrefnode].u_colnames.empty()) { local_real_seq = false; break; }
                            string tseq = (inner_unitigs[nonrefnode].u_strand == "+") ? inner_unitigs[nonrefnode].u_seq : inner_unitigs[nonrefnode].u_seq_;
                            if (!path2_seq.empty()) path2_seq += tseq.substr(k - 1);
                            else path2_seq = tseq;
                            if (nonrefnode != nonrefpath[0] && nonrefnode != nonrefpath.back()) {
                                unitig_interval.push_back({interval_begin, static_cast<int>(interval_begin + inner_unitigs[nonrefnode].u_seq.size() - 1), nonrefnode, tseq});
                                interval_begin += (inner_unitigs[nonrefnode].u_seq.size() - (k - 1));
                            }
                        }
                        if (!local_real_seq || path2_colids.empty()) continue;
                        long long _pos2 = (long long)inner_unitigs[nonrefpath[0]].u_len - (k - 1);
                        long long _len2 = (long long)min(path2_seq.length() - inner_unitigs[nonrefpath.back()].u_len - inner_unitigs[nonrefpath[0]].u_len + 2 * (k - 1), path2_seq.length() - inner_unitigs[nonrefpath[0]].u_len + (k - 1));
                        if (_pos2 < 0 || (size_t)_pos2 > path2_seq.length() || _len2 <= 0) continue;
                        path2_seq = path2_seq.substr((size_t)_pos2, (size_t)_len2);

                        map<int, tuple<string, int, string, int>> path_variations = sequenceAlignmentMuscle(path1_seq, path2_seq, local_var_start);
                        if (nonrefpath.size() == 3) {
                            for (const auto &entry : path_variations) {
                                string vkey = "local:" + std::get<0>(entry.second);
                                for (int cid : path2_colids) var_samples[vkey].insert(id_to_seqid[cid]);
                            }
                        } else {
                            const double OUTLIER_FRACTION = 0.05;
                            for (const auto &var : path_variations) {
                                string vardetail = std::get<0>(var.second);
                                int varpos2 = std::get<3>(var.second);
                                vector<int> _covering, _covering_n;
                                int _max_n = 0;
                                for (size_t _ii = 0; _ii < unitig_interval.size(); ++_ii) {
                                    if (varpos2 < unitig_interval[_ii].ustart || varpos2 > unitig_interval[_ii].uend) continue;
                                    int uid = unitig_interval[_ii].uid;
                                    int n = (int)inner_unitigs[uid].u_colnames.size();
                                    _covering.push_back(uid);
                                    _covering_n.push_back(n);
                                    _max_n = max(_max_n, n);
                                }
                                vector<const vector<int>*> unitig_colids;
                                for (size_t _ii = 0; _ii < _covering.size(); ++_ii) {
                                    if (_covering_n[_ii] >= _max_n * OUTLIER_FRACTION) {
                                        unitig_colids.push_back(&inner_unitigs[_covering[_ii]].u_colids);
                                    }
                                }
                                if (!unitig_colids.empty()) {
                                    vector<int> tempcolids = intersectMultipleSortedIntVectors(unitig_colids);
                                    string vkey = "local:" + vardetail;
                                    for (int cid : tempcolids) var_samples[vkey].insert(id_to_seqid[cid]);
                                } else {
                                    string closure_id = to_string(nonrefpath[0]) + "_" + to_string(nonrefpath.back());
                                    err_ss << closure_id << "\tlocal:" << vardetail << "\n";
                                }
                            }
                        }
                    }
                }
            }
        } else {
            temp_seq = inner_unitigs[sourceid].u_strand == "+" ? inner_unitigs[sourceid].u_seq : inner_unitigs[sourceid].u_seq_;
            size_t source_pos_sz = reference_str.find(temp_seq);
            size_t sink_pos_sz = string::npos;
            need_reverse = (source_pos_sz == string::npos);
            if (!need_reverse) {
                source_pos = static_cast<int>(source_pos_sz);
                string sink_s = (inner_unitigs[sinkid].u_strand == "+" ? inner_unitigs[sinkid].u_seq : inner_unitigs[sinkid].u_seq_);
                sink_pos_sz = reference_str.find(sink_s.substr(0, min((size_t)k, sink_s.size())));
            } else {
                source_pos_sz = reference_str.find(reverse_complement(temp_seq));
                string sink_s = (inner_unitigs[sinkid].u_strand == "+" ? inner_unitigs[sinkid].u_seq_ : inner_unitigs[sinkid].u_seq);
                size_t sk_off = (sink_s.size() >= (size_t)k) ? (sink_s.size() - (size_t)k) : 0;
                sink_pos_sz = reference_str.find(sink_s.substr(sk_off, min((size_t)k, sink_s.size())));
            }
            if (source_pos_sz == string::npos || sink_pos_sz == string::npos) {
                log_ss << "[WARN] Failed to locate bubble=" << bubble_id << " endpoints (" << sourceid << "_" << sinkid << ") in reference sequence; skipping reference-coordinate decomposition\n";
                res.variations_sample_out = vs_ss.str();
                res.log_out = log_ss.str();
                return res;
            }
            source_pos = static_cast<int>(source_pos_sz);
            sink_pos = static_cast<int>(sink_pos_sz);
            path_direction = sink_pos > source_pos ? "+" : "-";
            for (int node : ref_unitig_path) {
                if (inner_unitigs[node].u_successors >= 2) {
                    bool _paths_truncated = false;
                    vector<vector<int>> disjointpaths = findrbvdPaths(node, bubble_graph, inner_unitigs, max_paths, &_paths_truncated);
                    if (_paths_truncated) {
                        log_ss << "[WARN] SARSfrost --max-paths=" << max_paths << " cap hit at bubble=" << bubble_id << " node=" << node << "; skipping exponential expansion\n";
                        continue;
                    }
                    int ref_begin_index = refpathindex(ref_unitig_path, node, 0);
                    if (ref_begin_index < 0) continue;
                    for (const auto &nonrefpath : disjointpaths) {
                        int ref_end_index = refpathindex(ref_unitig_path, nonrefpath.back(), ref_begin_index);
                        if (ref_end_index <= ref_begin_index) continue;
                        string closure_id = to_string(nonrefpath[0]) + "_" + to_string(nonrefpath.back());
                        string path1_seq = ((inner_unitigs[node].u_strand == "-") == need_reverse ? inner_unitigs[node].u_seq : inner_unitigs[node].u_seq_);
                        for (int i = ref_begin_index + 1; i <= ref_end_index; ++i) {
                            temp_seq = ((inner_unitigs[ref_unitig_path[i]].u_strand == "-") == need_reverse ? inner_unitigs[ref_unitig_path[i]].u_seq : inner_unitigs[ref_unitig_path[i]].u_seq_);
                            if (path_direction == "+") path1_seq += temp_seq.substr(k - 1);
                            else path1_seq = temp_seq + path1_seq.substr(k - 1);
                        }
                        if (path_direction == "+") {
                            var_len = min(path1_seq.length() - inner_unitigs[ref_unitig_path[ref_end_index]].u_len - inner_unitigs[node].u_len + 2 * (k - 1), path1_seq.length() - inner_unitigs[node].u_len + (k - 1));
                            long long _pos = (long long)inner_unitigs[node].u_len - (k - 1);
                            if (_pos < 0 || (size_t)_pos > path1_seq.length() || var_len < 0) {
                                _pos = max(0LL, min(_pos, (long long)path1_seq.length()));
                                if (var_len < 0) var_len = 0;
                            }
                            path1_seq = path1_seq.substr((size_t)_pos, var_len);
                        } else {
                            var_len = min(path1_seq.length() - inner_unitigs[ref_unitig_path[ref_end_index]].u_len - inner_unitigs[node].u_len + 2 * (k - 1), path1_seq.length() - inner_unitigs[ref_unitig_path[ref_end_index]].u_len + (k - 1));
                            long long _pos = (long long)inner_unitigs[ref_unitig_path[ref_end_index]].u_len - (k - 1);
                            if (_pos < 0 || (size_t)_pos > path1_seq.length() || var_len < 0) {
                                _pos = max(0LL, min(_pos, (long long)path1_seq.length()));
                                if (var_len < 0) var_len = 0;
                            }
                            path1_seq = path1_seq.substr((size_t)_pos, var_len);
                        }
                        size_t var_start_sz = reference_str.find(path1_seq);
                        if (var_start_sz == string::npos) {
                            log_ss << "[WARN] Failed to locate reference segment for bubble=" << bubble_id << " closure=" << closure_id << "; skipping path\n";
                            continue;
                        }
                        var_start = static_cast<int>(var_start_sz);

                        string path2_seq = "";
                        vector<PathUnitigInterval> unitig_interval;
                        int interval_begin = 1;
                        real_seq = true;
                        vector<int> path2_colids = inner_unitigs[nonrefpath[0]].u_colids;
                        if (path_direction == "+") {
                            for (int nonrefnode : nonrefpath) {
                                path2_colids = intersectSortedIntVectors(path2_colids, inner_unitigs[nonrefnode].u_colids);
                                if (inner_unitigs[nonrefnode].u_colnames.empty()) real_seq = false;
                                if (real_seq) {
                                    temp_seq = ((inner_unitigs[nonrefnode].u_strand == "-") == need_reverse ? inner_unitigs[nonrefnode].u_seq : inner_unitigs[nonrefnode].u_seq_);
                                    if (!path2_seq.empty()) path2_seq += temp_seq.substr(k - 1);
                                    else path2_seq = temp_seq;
                                }
                                if (nonrefnode != nonrefpath[0] && nonrefnode != nonrefpath.back()) {
                                    unitig_interval.push_back({interval_begin, static_cast<int>(interval_begin + inner_unitigs[nonrefnode].u_seq.size() - 1), nonrefnode, temp_seq});
                                    interval_begin += (inner_unitigs[nonrefnode].u_seq.size() - (k - 1));
                                }
                            }
                            var_len = min(path2_seq.length() - inner_unitigs[nonrefpath.back()].u_len - inner_unitigs[nonrefpath[0]].u_len + 2 * (k - 1), path2_seq.length() - inner_unitigs[nonrefpath[0]].u_len + (k - 1));
                            long long _pos = (long long)inner_unitigs[nonrefpath[0]].u_len - (k - 1);
                            if (_pos < 0 || (size_t)_pos > path2_seq.length() || var_len < 0) {
                                _pos = max(0LL, min(_pos, (long long)path2_seq.length()));
                                if (var_len < 0) var_len = 0;
                            }
                            path2_seq = path2_seq.substr((size_t)_pos, var_len);
                        } else {
                            for (int i = (int)nonrefpath.size() - 1; i >= 0; --i) {
                                int nonrefnode = nonrefpath[i];
                                path2_colids = intersectSortedIntVectors(path2_colids, inner_unitigs[nonrefnode].u_colids);
                                if (inner_unitigs[nonrefnode].u_colnames.empty()) real_seq = false;
                                if (real_seq) {
                                    temp_seq = ((inner_unitigs[nonrefnode].u_strand == "-") == need_reverse ? inner_unitigs[nonrefnode].u_seq : inner_unitigs[nonrefnode].u_seq_);
                                    if (!path2_seq.empty()) path2_seq += temp_seq.substr(k - 1);
                                    else path2_seq = temp_seq;
                                }
                                if (nonrefnode != nonrefpath[0] && nonrefnode != nonrefpath.back()) {
                                    unitig_interval.push_back({interval_begin, static_cast<int>(interval_begin + inner_unitigs[nonrefnode].u_seq.size() - 1), nonrefnode, temp_seq});
                                    interval_begin += (inner_unitigs[nonrefnode].u_seq.size() - (k - 1));
                                }
                            }
                            var_len = min(path2_seq.length() - inner_unitigs[nonrefpath.back()].u_len - inner_unitigs[nonrefpath[0]].u_len + 2 * (k - 1), path2_seq.length() - inner_unitigs[nonrefpath.back()].u_len + (k - 1));
                            long long _pos = (long long)inner_unitigs[nonrefpath.back()].u_len - (k - 1);
                            if (_pos < 0 || (size_t)_pos > path2_seq.length() || var_len < 0) {
                                _pos = max(0LL, min(_pos, (long long)path2_seq.length()));
                                if (var_len < 0) var_len = 0;
                            }
                            path2_seq = path2_seq.substr((size_t)_pos, var_len);
                        }

                        if (real_seq) {
                            if (path2_colids.empty()) {
                                p2e_ss << closure_id << "\t" << path2_seq << "\n";
                                continue;
                            }
                            map<int, tuple<string, int, string, int>> path_variations = sequenceAlignmentMuscle(path1_seq, path2_seq, var_start);
                            if (nonrefpath.size() == 3) {
                                for (const auto &entry : path_variations) {
                                    for (int cid : path2_colids) var_samples[std::get<0>(entry.second)].insert(id_to_seqid[cid]);
                                }
                            } else {
                                const double OUTLIER_FRACTION = 0.05;
                                map<string, vector<int>> variation_unitigs;
                                for (const auto &var : path_variations) {
                                    string vardetail = std::get<0>(var.second);
                                    int varpos2 = std::get<3>(var.second);
                                    vector<int> _covering, _covering_n;
                                    int _max_n = 0;
                                    for (size_t _ii = 0; _ii < unitig_interval.size(); ++_ii) {
                                        if (varpos2 < unitig_interval[_ii].ustart || varpos2 > unitig_interval[_ii].uend) continue;
                                        int uid = unitig_interval[_ii].uid;
                                        int n = (int)inner_unitigs[uid].u_colnames.size();
                                        _covering.push_back(uid);
                                        _covering_n.push_back(n);
                                        _max_n = max(_max_n, n);
                                    }
                                    vector<int> _found;
                                    for (size_t _ii = 0; _ii < _covering.size(); ++_ii) {
                                        if (_covering_n[_ii] >= _max_n * OUTLIER_FRACTION) _found.push_back(_covering[_ii]);
                                    }
                                    variation_unitigs[vardetail] = _found;
                                }
                                for (const auto &entry : variation_unitigs) {
                                    const vector<int> &unitigids = entry.second;
                                    if (!unitigids.empty()) {
                                        vector<const vector<int>*> unitig_colids;
                                        unitig_colids.reserve(unitigids.size());
                                        for (const auto &vuid : unitigids) unitig_colids.push_back(&inner_unitigs[vuid].u_colids);
                                        vector<int> tempcolids = intersectMultipleSortedIntVectors(unitig_colids);
                                        for (int cid : tempcolids) var_samples[entry.first].insert(id_to_seqid[cid]);
                                    } else {
                                        err_ss << closure_id << "\t" << entry.first << "\n";
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }

        for (auto it = var_samples.begin(); it != var_samples.end(); ++it) {
            vs_ss << "Variation\t" << it->first << "\n";
            for (auto set_it = it->second.begin(); set_it != it->second.end(); ++set_it) {
                vs_ss << *set_it << "\n";
            }
        }
    } catch (const std::exception &e) {
        res.has_error = true;
        res.error_msg = "Decompose failed at bubble_id=" + to_string(bubble_id) + " source_unitig_id=" + to_string(sourceid) + ": " + e.what();
        log_ss << "[ERROR] " << res.error_msg << "\n";
    }

    res.variations_sample_out = vs_ss.str();
    res.path2empty_out = p2e_ss.str();
    res.error_records_out = err_ss.str();
    res.log_out = log_ss.str();
    return res;
}

static void flushDecomposeBatch(
    vector<CCDBG::BubbleDecomposeTask> &batch,
    size_t nb_threads,
    const map<string, int> &ColorIds,
    const vector<string> &id_to_seqid,
    const string &reference_str,
    size_t max_paths,
    const string &outpre,
    ofstream &variations_sample_file)
{
    if (batch.empty()) return;
    vector<BubbleDecomposeResult> results(batch.size());
    if (nb_threads <= 1 || batch.size() == 1) {
        for (size_t i = 0; i < batch.size(); ++i) {
            results[i] = decomposeBubbleTask(batch[i], ColorIds, id_to_seqid, reference_str, max_paths);
        }
    } else {
        size_t n_workers = min(nb_threads, batch.size());
        atomic<size_t> next_idx(0);
        vector<thread> workers;
        workers.reserve(n_workers);
        for (size_t w = 0; w < n_workers; ++w) {
            workers.emplace_back([&]() {
                while (true) {
                    size_t idx = next_idx.fetch_add(1);
                    if (idx >= batch.size()) break;
                    results[idx] = decomposeBubbleTask(batch[idx], ColorIds, id_to_seqid, reference_str, max_paths);
                }
            });
        }
        for (auto &t : workers) t.join();
    }

    string first_error;
    for (size_t i = 0; i < results.size(); ++i) {
        if (!results[i].variations_sample_out.empty()) {
            variations_sample_file << results[i].variations_sample_out;
        }
        if (!results[i].path2empty_out.empty()) {
            const string p2e_path = outpre + "_path2empty_records.txt";
            ofstream f(p2e_path, ios::app);
            if (!f.is_open()) throw std::runtime_error("Cannot open output file: " + p2e_path);
            f << results[i].path2empty_out;
            f.close();
            if (!f) throw std::runtime_error("Failed writing output file: " + p2e_path);
        }
        if (!results[i].error_records_out.empty()) {
            const string err_path = outpre + "_error_records.txt";
            ofstream f(err_path, ios::app);
            if (!f.is_open()) throw std::runtime_error("Cannot open output file: " + err_path);
            f << results[i].error_records_out;
            f.close();
            if (!f) throw std::runtime_error("Failed writing output file: " + err_path);
        }
        if (!results[i].log_out.empty()) {
            cout << results[i].log_out;
        }
        if (results[i].has_error && first_error.empty()) {
            first_error = results[i].error_msg;
        }
    }
    batch.clear();
    if (!first_error.empty()) {
        throw std::runtime_error(first_error);
    }
}

pair<UnitigColorMap<MyBool>, UnitigColorMap<MyBool>> CCDBG::extractSuperBubble(const bool &decompose,const map<string,int> &ColorIds,const vector<string> &id_to_seqid,ofstream &color_similarity_matrix,ofstream &feature_file,size_t &global_col_offset,size_t &nnz_count,const UnitigColorMap<MyBool>& s, double &alpha,ofstream &outfile,ofstream &outfile_bubble,const string &outpre,const bool &bubble_seqs_detail,const bool &bubble_by_len,const bool &matrix,const string &referencegenome,bubblenodes &noderecords,string &reference_str,ofstream &variations_file,ofstream &variations_seq_file,ofstream &variations_sample_file,size_t &bubble_id,ofstream &bubbles_file, ofstream &unitig_sample_mapping_file, size_t max_paths, vector<BubbleDecomposeTask> *decompose_batch){


    pair<UnitigColorMap<MyBool>, UnitigColorMap<MyBool>> p;
    unordered_set<UnitigColorMap<MyBool>, UnitigMapHash<DataAccessor<MyBool>, DataStorage<MyBool>>> set_km_seen;
    try {
    
    vector<UnitigColorMap<MyBool>> vertices_visit;

    int sourceid = s.getData()->getData(s)->get_id();
    UnitigColorMap<MyBool> v(s);
    vector<string> source_colornames = s.getData()->getSubUnitigColorNames(s);
    vertices_visit.push_back(v);
    int seqnums = ccdbg.getColorNames().size();
    
    int k = ccdbg.getK();

    int buid = 0;
    bool is_super_complexd_bubble=false;
    int super_complexd_unums=10;
    Dynamic M;
    
    vector<U_msg> bubble_stru;//记录bubble中包含的unitig
    vector<int> inner_source_id;//记录bubble中分解后bubble的source节点id
    vector<int> inner_sink_id;//记录bubble中分解后bubble的sink节点id
    U_msg source_u_msg;
    Graph bubble_graph;
    unordered_map<int, bool> isref_map;
    int ref_pos=0;
    bool curve_seq_alignment=false;

    source_u_msg.u_id=sourceid;
    source_u_msg.u_unitig = s;
    source_u_msg.u_strand = s.strand ? '+' : '-';
    source_u_msg.u_seq = s.referenceUnitigToString();
    source_u_msg.u_len = source_u_msg.u_seq.length();
    if (source_u_msg.u_len < k-1) cout << "[DEBUG-CRASH] site=source_u_msg id=" << sourceid << " u_len=" << source_u_msg.u_len << " k=" << k << endl;
    source_u_msg.u_head = source_u_msg.u_seq.substr(0,min((size_t)(k-1),source_u_msg.u_seq.size()));
    source_u_msg.u_end = source_u_msg.u_seq.substr(source_u_msg.u_len>=k-1?source_u_msg.u_len-k+1:0);
    source_u_msg.u_seq_=reverse_complement(source_u_msg.u_seq);
    source_u_msg.u_head_ = source_u_msg.u_seq_.substr(0,min((size_t)(k-1),source_u_msg.u_seq_.size()));
    source_u_msg.u_end_ = source_u_msg.u_seq_.substr(source_u_msg.u_len>=k-1?source_u_msg.u_len-k+1:0);
    source_u_msg.u_colnames = s.getData()->getSubUnitigColorNames(s);
    source_u_msg.u_cols = source_u_msg.u_colnames.size();
    source_u_msg.is_ref = M.is_element_in_vector(source_u_msg.u_colnames,referencegenome);//判断untig是否经过reference序列
    for(auto &unitig:s.getSuccessors()){
        source_u_msg.u_successorsid.push_back(unitig.getData()->getData(unitig)->get_id());
    } 
    for(auto &unitig:s.getPredecessors()) source_u_msg.u_predecessorsid.push_back(unitig.getData()->getData(unitig)->get_id());
    source_u_msg.u_predecessors = source_u_msg.u_predecessorsid.size();
    source_u_msg.u_successors = source_u_msg.u_successorsid.size();
    source_u_msg.pref = 0;
    inner_source_id.push_back(source_u_msg.u_id);

    bubble_graph[sourceid] = source_u_msg.u_successorsid;
    isref_map[sourceid] = source_u_msg.is_ref;
    unordered_map<int, U_msg> inner_unitigs;
    inner_unitigs[sourceid] = source_u_msg;
    unordered_set<int> unitigids,usedids,differenceids;
    vector<UnitigColorMap<MyBool>> bubble_tips;
    set<int> visited_nodes_ids;//记录visited nodes ids

    while (!vertices_visit.empty()){ // While there are vertices to visit

        // 优先弹出仍有后继的节点，避免将尚未收拢的终端汇点（无后继且入度 >= 2 的无参考候选出口）提前当作 tip 丢弃
        size_t pick_idx = vertices_visit.size() - 1;
        for (size_t idx = vertices_visit.size(); idx-- > 0; ) {
            if (vertices_visit[idx].getSuccessors().hasSuccessors()) {
                pick_idx = idx;
                break;
            }
        }
        v = vertices_visit[pick_idx];
        vertices_visit.erase(vertices_visit.begin() + pick_idx);

        DataAccessor<MyBool>* da = v.getData(); // Get DataAccessor from unitig
        MyBool* data = da->getData(v); // Get boolean from DataAccessor

        data->set_visited(); // Set boolean to indicate unitig was visited
        set_km_seen.insert(v);

        if (!v.getSuccessors().hasSuccessors())
        { 
            // Unitig has no successor
            bool u_is_ref = M.is_element_in_vector(v.getData()->getSubUnitigColorNames(v),referencegenome);
            if(u_is_ref || v == s){
                clearMarking(set_km_seen);
                return p;
            }
            bubble_tips.push_back(v);
            continue;
        }
        int v_id=v.getData()->getData(v)->get_id();
        visited_nodes_ids.insert(v_id);
        if (inner_unitigs[v_id].is_ref){
            inner_unitigs[v_id].pref = ref_pos;
            ref_pos++;
        }

        for (auto& u : v.getSuccessors())// Cycle including s
        {
            if (u == s)
            {
                clearMarking(set_km_seen);
                return p;
            }
            DataAccessor<MyBool>* da_u = u.getData(); // Get DataAccessor from successor
            MyBool* bool_u = da_u->getData(u); // Get boolean from DataAccessor
            if (bool_u->is_not_visited())
            {
                int tempid = u.getData()->getData(u)->get_id();
                if(bool_u->is_not_seen())
                {
                    U_msg un;
                    un.u_unitig = u;
                    un.u_id = u.getData()->getData(u)->get_id();
                    if (visited_nodes_ids.find(un.u_id) != visited_nodes_ids.end()){//Cycle including un.u_id
                        cout<<"Cycle\t"<< v_id <<"\tto\t" << un.u_id << endl;
                        clearMarking(set_km_seen);
                        return p;
                    }
                    un.u_strand = u.strand ? '+' : '-';
                    un.u_seq = u.referenceUnitigToString();
                    un.u_len = un.u_seq.length();
                    if (un.u_len < k-1) cout << "[DEBUG-CRASH] site=un id=" << un.u_id << " u_len=" << un.u_len << " k=" << k << endl;
                    un.u_head = un.u_seq.substr(0,min((size_t)(k-1),un.u_seq.size()));
                    un.u_end = un.u_seq.substr(un.u_len>=k-1?un.u_len-k+1:0);
                    un.u_seq_=reverse_complement(un.u_seq);
                    un.u_head_ = un.u_seq_.substr(0,min((size_t)(k-1),un.u_seq_.size()));
                    un.u_end_ = un.u_seq_.substr(un.u_len>=k-1?un.u_len-k+1:0);
                    un.u_colnames = u.getData()->getSubUnitigColorNames(u);
                    un.u_cols = un.u_colnames.size();
                    un.is_ref = M.is_element_in_vector(un.u_colnames,referencegenome);//判断untig是否经过reference序列
                    for(auto &unitig:u.getSuccessors()){
                        un.u_successorsid.push_back(unitig.getData()->getData(unitig)->get_id());
                    } 
                    for(auto &unitig:u.getPredecessors()) un.u_predecessorsid.push_back(unitig.getData()->getData(unitig)->get_id());
                    un.u_predecessors = un.u_predecessorsid.size();
                    un.u_successors = un.u_successorsid.size();
                    isref_map[un.u_id] = un.is_ref;
                    un.pref = max(inner_unitigs[v_id].pref,inner_unitigs[un.u_id].pref);
                    bubble_graph[un.u_id] = un.u_successorsid;

                    bubble_stru.push_back(un);
                    if (un.u_successors >= 2 && un.is_ref) inner_source_id.push_back(un.u_id);
                    if (un.u_predecessors >= 2 && un.is_ref) inner_sink_id.push_back(un.u_id);
                    inner_unitigs[un.u_id] = un;
                    unitigids.insert(un.u_id);
                }
                else{
                    inner_unitigs[tempid].pref = max(inner_unitigs[v_id].pref,inner_unitigs[tempid].pref);
                }
                bool_u->set_seen(); // Set boolean to indicate unitig was seen
                set_km_seen.insert(u);
                bool all_predecessor_visited = true;
                for (const auto& predecessor : u.getPredecessors())
                {
                    const DataAccessor<MyBool>* da_pred = predecessor.getData();
                    const MyBool* data_pred = da_pred->getData(predecessor);
                    if (data_pred->is_not_visited())
                    {
                        all_predecessor_visited = false;
                        break;
	                }
	            }
                if (all_predecessor_visited){
                    int u_id = u.getData()->getData(u)->get_id();
                    // 仅将无后继且入度 <= 1 的非参考悬空分支视作 tip；多分支汇合的终端节点（u_predecessors >= 2）可能是无参考气泡出口，必须保留入队
                    if(!inner_unitigs[u_id].is_ref && inner_unitigs[u_id].u_successors==0 && inner_unitigs[u_id].u_predecessors<=1){
                        bool_u->set_visited(); // Set boolean to indicate tip unitig was visited
                        // set_km_seen.insert(u);
                        bubble_tips.push_back(u);
                        continue;
                    } 
                    vertices_visit.push_back(u);
                }
        	}
            else 
            {
                clearMarking(set_km_seen);
                return p;
        	}
        }

        if (vertices_visit.size() == 1){
            bool not_seen = true;

            for (const auto& cucm : set_km_seen){

                if (cucm != vertices_visit[0]){

                    const DataAccessor<MyBool>* da_cucm = cucm.getData();
                    const MyBool* data_cucm = da_cucm->getData(cucm);

                    if (data_cucm->is_seen()){
                        not_seen = false;
                        break;
                    }
                }
            }
            if (not_seen){

                for (const auto& successor : vertices_visit[0].getSuccessors())
                {

                    if (successor == s){ // cycle
                        clearMarking(set_km_seen);
                        return p;
                    }
                }
                if (noderecords.inner_nodes.count(vertices_visit[0].getData()->getData(vertices_visit[0])->get_id()))
                {
                    cout << "sink in innernodes:"<<vertices_visit[0].getData()->getData(vertices_visit[0])->get_id()<<endl;
                    clearMarking(set_km_seen);
                    return p;
                }
                int sinkid = vertices_visit[0].getData()->getData(vertices_visit[0])->get_id();
                if(bubble_stru.size()<=2){
                    clearMarking(set_km_seen);
                    return p;
                }
                ++bubble_id;
                if (bubble_seqs_detail) outfile_bubble << "bubble " << bubble_id << " contents:";
                p.first = s;
                p.second = vertices_visit[0];

                noderecords.sources.insert({sourceid, (p.first.strand?"+":"-")}); 
                noderecords.sinks.insert({sinkid, (p.second.strand?"+":"-")}); 

                inner_unitigs[sinkid].pref = ref_pos;
                bubble_graph[sinkid] = {};
                output_single_superbubble(bubbles_file, bubble_graph, bubble_id);//将bubble的邻接表以边的形式存储
                vector<int> ref_unitig_path = findRefPath(bubble_graph,isref_map,sourceid);
                unordered_map<int,int> ref_unitig_pos;
                for(int i=0; i<ref_unitig_path.size(); i++){
                    ref_unitig_pos[ref_unitig_path[i]]=i;
                    //cout << ref_unitig_path[i] << "\t";//按顺序打印参考序列经过的untig
                } 
                bool source_isref = M.is_element_in_vector(source_colornames,referencegenome);//对应序列是否为ref序列
                struct bubble_rlt{//记录bubble中的seqs及unitig信息
                    string seq;
                    bool isref= true;//source_isref;
                    int handled=0;
                    int inner_id;//bubble内序列的id
                    bool enabled=true;//根据阈值alpha确定该序列是否考虑进进bubble
                    vector<int> uids;
                };//记录序列对应的untig的id
                vector<bubble_rlt> bubble_seqs;
                vector<bubble_rlt> bubble_seqs_temp;
                bubble_rlt u_temp;
                
                int allcols = ccdbg.getNbColors();
                bool have_allcols = false;
                bool singleton = false;
                if(p.first.getData()->getSubUnitigColorNames(p.first).size()==allcols && p.second.getData()->getSubUnitigColorNames(p.second).size()==allcols) have_allcols=true;
                if(bubble_stru.size()>=super_complexd_unums) is_super_complexd_bubble=true;
                if(matrix){//Matrix Representation for Superbubble
                    if(true){//(have_allcols){//if(have_allcols){
                    //###定义距离向量###
                    int inner_unums = bubble_stru.size()-1;
                    vector<double> data;
                    vector<int> indptr;
                    vector<int> indices;
                    for(U_msg &un : bubble_stru){
                        if(un.u_id==sourceid || un.u_id==sinkid) continue;
                        feature_file << un.u_id << endl;
                        for(string & col:un.u_colnames){
                            color_similarity_matrix << getColorId(ColorIds,col)+1 << " " 
                                         << (global_col_offset + 1) << " " 
                                         << 1 << endl;
                            nnz_count++; // 计数 +1
                        }
                        global_col_offset++;
                        /*if(un.u_id==p.second.getData()->getData(p.second)->get_id()) continue;
                        un.b_uid=buid++;
                        bool islast=false;
                        bool isfirst = false;
                        bool firstcol=true;
                        for(string & col:un.u_colnames){
                            float val=1.0;//val =1.0*un.u_cols/allcols*(un.u_len-2*(k-1));//样本的向量表示
                            //ColunitigArray[getColorId(ColorIds,col)][un.b_uid]=val;
                            data.push_back(val);
                            indices.push_back(getColorId(ColorIds,col));
                            if(firstcol){
                                indptr.push_back(data.size()-1);
                                firstcol=false;
                            }
                        }*/
                    }
                    /*indptr.push_back(data.size());
                    color_similarity_matrix << int_vector2str(indptr)<<endl;
                    color_similarity_matrix << int_vector2str(indices)<<endl;
                    color_similarity_matrix << double_vector2str(data)<<endl;
                    color_similarity_matrix << inner_unums << "\t" << allcols << endl;*/
                    }
		            //else color_similarity_matrix << endl;
                }

                if(!is_super_complexd_bubble && bubble_seqs_detail && false){
                    //###计算bubble内unitig连接关系###
                    u_temp.uids.push_back(s.getData()->getData(s)->get_id());
                    if((s.strand?"+":"-")=="+") u_temp.seq=s.referenceUnitigToString();
                    else u_temp.seq=reverse_complement(s.referenceUnitigToString());
                    bubble_seqs.push_back(u_temp);
                    for (int i=0;i<bubble_stru.size();i++){
                        for(U_msg &un : bubble_stru){
                            for(bubble_rlt &rlt_u :bubble_seqs){
                                if(un.u_strand=="+"){
                                    if(un.u_head==rlt_u.seq.substr(rlt_u.seq.size()-k+1,rlt_u.seq.size())){
                                        bubble_rlt temp_u;
                                        temp_u.isref = rlt_u.isref&&un.is_ref;
                                        temp_u.seq = rlt_u.seq+un.u_seq.substr(k-1,un.u_seq.length());
                                        temp_u.handled=1;
                                        rlt_u.handled = 1;
                                        if(!un.enabled) temp_u.enabled=false;
                                        temp_u.uids = rlt_u.uids;
                                        temp_u.uids.push_back(un.u_id);
                                        bubble_seqs_temp.push_back(temp_u);
                                    }
                                }
                                else{
                                    if(reverse_complement(un.u_end)==rlt_u.seq.substr(rlt_u.seq.size()-k+1,rlt_u.seq.size())){
                                        bubble_rlt temp_u;
                                        temp_u.isref = rlt_u.isref&&un.is_ref;
                                        temp_u.seq = rlt_u.seq+reverse_complement(un.u_seq).substr(k-1,un.u_seq.length());
                                        temp_u.handled=1;
                                        rlt_u.handled = 1;
                                        if(!un.enabled) temp_u.enabled=false;
                                        temp_u.uids = rlt_u.uids;
                                        temp_u.uids.push_back(un.u_id);
                                        bubble_seqs_temp.push_back(temp_u);}
                                }
                            }
                        }
                        int updated=0;
                        for(bubble_rlt &rlt_u : bubble_seqs){
                            if(rlt_u.handled==0) {
                                bubble_seqs_temp.push_back(rlt_u);
                                updated++;
                            }
                        }
                        bubble_seqs.clear();
                        int inner_id=1;
                        for(bubble_rlt &temp_u : bubble_seqs_temp){
                            temp_u.handled=0;
                            temp_u.inner_id=inner_id;
                            inner_id++;
                            bubble_seqs.push_back(temp_u);
                        }
                        bubble_seqs_temp.clear();
                        if(updated==bubble_seqs.size()) break;
                    }
                    bubble_seqs_temp = bubble_seqs;
                    bubble_seqs.clear();
                    for(bubble_rlt &rlt_u : bubble_seqs_temp){
                        if(rlt_u.enabled) bubble_seqs.push_back(rlt_u);
                    }
                    
                    outfile_bubble<<bubble_seqs.size()<<"seqs"<<endl;
                    if(bubble_seqs.size()<2){
                        outfile_bubble<<"first:"<<p.first.getData()->getData(p.first)->get_id()<<p.first.referenceUnitigToString()<<endl;
                        outfile_bubble<<"second:"<<p.second.getData()->getData(p.second)->get_id()<<p.second.referenceUnitigToString()<<endl;
                    }
                    else{
                        for(bubble_rlt &rlt_u : bubble_seqs){
                            for(int &uid : rlt_u.uids) outfile_bubble<< uid << '|';
                            outfile_bubble<<endl;
                            outfile_bubble<< rlt_u.seq<< endl;
                            //if(rlt_u.isref) cout<<rlt_u.uids[0]<<";"<<rlt_u.seq<<endl;
                        }
                    }

                }

                //####序列比对判断变异类型####
                string Variation="";
                string refseq="";
                const string &refseqs = reference_str;
		        int sourcepos = -1;
		        int sinkpos = -1;
		        sourcepos = refseqs.find(p.first.referenceUnitigToString());
		        if(sourcepos==-1) sourcepos = refseqs.find(reverse_complement(p.first.referenceUnitigToString()));
		        sinkpos = refseqs.find(p.second.referenceUnitigToString());
		        if(sinkpos==-1) sinkpos = refseqs.find(reverse_complement(p.second.referenceUnitigToString()));

                if(bubble_by_len){
                    vector<const U_msg*> inner_arms;
                    for (const U_msg &un : bubble_stru) {
                        if (un.u_id == sourceid || un.u_id == sinkid) continue;
                        inner_arms.push_back(&un);
                    }
                    if (inner_arms.size() == 2) {
                        if (inner_arms[0]->u_cols == 1 || inner_arms[1]->u_cols == 1) singleton = true;
                        if (inner_arms[0]->u_seq.size() == inner_arms[1]->u_seq.size()) {
                            if (inner_arms[0]->u_seq.size() >= (size_t)(2 * k - 1)) {
                                if (inner_arms[0]->u_seq.size() == (size_t)(2 * k - 1)) {
                                    Variation = "SNP";
                                    if (inner_arms[0]->is_ref) {
                                        refseq = inner_arms[0]->u_seq + inner_arms[0]->u_strand;
                                    } else if (inner_arms[1]->is_ref) {
                                        refseq = inner_arms[1]->u_seq + inner_arms[1]->u_strand;
                                    }
                                } else {
                                    Variation = "SNPs";
                                }
                            } else {
                                Variation = "SNP?";
                            }
                        } else {
                            Variation = "Indel";
                            if (inner_arms[0]->is_ref) {
                                refseq = inner_arms[0]->u_seq + inner_arms[0]->u_strand + "(" + inner_arms[1]->u_seq + inner_arms[1]->u_strand + ")";
                            } else if (inner_arms[1]->is_ref) {
                                refseq = inner_arms[1]->u_seq + inner_arms[1]->u_strand + "(" + inner_arms[0]->u_seq + inner_arms[0]->u_strand + ")";
                            }
                        }
                    } else if (inner_arms.size() > 2 || is_super_complexd_bubble) {
                        Variation = is_super_complexd_bubble ? "super_complex" : "complex";
                    } else {
                        Variation = "NonRef";
                    }
                }
                else{
                    if(inner_unitigs[sourceid].is_ref && inner_unitigs[sinkid].is_ref){
                        if(inner_unitigs.size()==4) Variation="simple";
                        else if(inner_unitigs.size()<10){
                            Variation="complex";
                        }
                        else Variation="super_complex";
                    }
                    else Variation="NonRef";
                }
                vector<string> innerUnitigs;
                for(U_msg &un : bubble_stru){
                    if(un.u_id==p.second.getData()->getData(p.second)->get_id() || un.u_id==sourceid) continue;
                    noderecords.inner_nodes.insert(un.u_id);
                    innerUnitigs.push_back(to_string(un.u_id)+"("+to_string(un.u_cols)+")"+un.u_strand+(un.is_ref?"ref":""));
                }
                int variatin_begin = -1, variatin_end = -1;
                if(sourcepos>=0 && sinkpos>=0){
                    if(sourcepos<=sinkpos){
                        variatin_begin = sourcepos+p.first.referenceUnitigToString().size();
                        variatin_end = sinkpos-1;
                    }
                    else{
                        variatin_begin = sinkpos+p.second.referenceUnitigToString().size();
                        variatin_end = sourcepos-1;
                    }
                    if ( strstr (Variation.c_str(), "Indel") == NULL);
                    else{
                        variatin_begin=variatin_begin-k+1;
                        variatin_end=variatin_end+k-1;
                    }
                }

                for (const auto& pair : inner_unitigs) {
                    for(auto& samplename : pair.second.u_colnames) unitig_sample_mapping_file << bubble_id <<"\t" << pair.first << "\t" << samplename <<"\n"; 
                }
                
                vector<string> SourcePredecessors;
                vector<string> SinkSuccessors;
                for (auto& u : p.first.getPredecessors()) SourcePredecessors.push_back(to_string(u.getData()->getData(u)->get_id())+"("+to_string(u.getData()->getSubUnitigColorNames(u).size())+")");
                for (auto& u : p.second.getSuccessors()) SinkSuccessors.push_back(to_string(u.getData()->getData(u)->get_id())+"("+to_string(u.getData()->getSubUnitigColorNames(u).size())+")");
                outfile << bubble_id << "\t" << bubble_seqs.size()<<"\t"//BubbleID & BUbbleIncludeSeqnums
                <<Variation<< (bubble_tips.empty()?"":"_include_tip") <<"\t"//tVariationType
                <<p.first.getData()->getData(p.first)->get_id()<< "\t" //Entrance
                << (p.first.strand ? '+' : '-') << "\t" //Strand
                << p.first.getData()->getSubUnitigColorNames(p.first).size()<<"\t"//Colornums
		        << sourcepos << "\t" //SourcePos
                << p.first.referenceUnitigToString() << "\t" //SourceSeq
                << vector2str(SourcePredecessors) << "\t"//SourcePredecessors
                <<p.second.getData()->getData(p.second)->get_id()//Exit
                <<"\t"<< (p.second.strand ? '+' : '-')<<"\t" //Strand
                << p.second.getData()->getSubUnitigColorNames(p.second).size()<<"\t"//Colornums
		        << sinkpos << "\t" //SinkPos
                << p.second.referenceUnitigToString() << "\t" //SinkSeq
                << vector2str(SinkSuccessors) <<"\t" //SinkSuccessors
                << vector2str(innerUnitigs) << "\t" //InnerUnitigs
                << refseq << "\t" //refSeq
                << (have_allcols ? 1 : -2) 
                << "\t" << (singleton ? 1 : 0)<<"\t"<<variatin_begin<<"\t"<<variatin_end
                <<endl;//variationpos
                if (decompose && decompose_batch != nullptr) {
                    BubbleDecomposeTask task;
                    task.bubble_id = bubble_id;
                    task.sourceid = sourceid;
                    task.sinkid = sinkid;
                    task.k = k;
                    task.bubble_graph = std::move(bubble_graph);
                    task.inner_unitigs = std::move(inner_unitigs);
                    task.ref_unitig_path = std::move(ref_unitig_path);
                    decompose_batch->push_back(std::move(task));
                }
                clearMarking(set_km_seen);
                return p;
            }
        }
    }

    clearMarking(set_km_seen);
    return p;
    } catch (const std::exception& e) {
        clearMarking(set_km_seen);
        throw std::runtime_error(std::string("extractSuperBubble failed at source_unitig_id=") + to_string(s.getData()->getData(s)->get_id()) + ": " + e.what());
    }
}



void CCDBG::findSuperBubble(const bool &decompose,const bool &bubble_by_len,const bool &bubble_seqs_detail,const bool &matrix,const string &outpre,const string &referencegenome, size_t max_paths, size_t nb_threads)
{
    auto open_checked = [](ofstream &fs, const string &path) {
        fs.open(path, ios::out | ios::trunc);
        if (!fs.is_open()) {
            throw std::runtime_error("Cannot open output file: " + path);
        }
    };
    auto close_checked = [](ofstream &fs, const string &path) {
        if (fs.is_open()) {
            fs.close();
            if (!fs) {
                throw std::runtime_error("Failed writing output file: " + path);
            }
        }
    };
    size_t nb_super_bubble = 0;
    size_t nb_unitig_processed = 0;
    ofstream outfile;
    const string sb_path = outpre + "_super_bubble.txt";
    open_checked(outfile, sb_path);
    ofstream outfile_bubble;
    const string bseq_path = outpre + "_bubble_seqs.txt";
    if(bubble_seqs_detail){
        open_checked(outfile_bubble, bseq_path);
    }
    pair<int,int> bubble_unitigs_len_max_min;
    outfile<<"BubbleID\tBUbbleIncludeSeqnums\tVariationType\tEntrance\tStrand\tColornums\tSourcePos\tSourceSeq\tSourcePredecessors\tExit\tStrand\tColornums\tSinkPos\tSinkSeq\tSinkSuccessors\tInnerUnitigs\trefSeq\tallcols\tsingleton\tvariation_begin\tvariation_end"<<endl;
    size_t nbColor = ccdbg.getNbColors();
    size_t id=0;
    double alpha=0;
    string reference_str = ref_2str(referencegenome);
    ofstream color_similarity_matrix;
    ofstream feature_file;//记录特征矩阵中列于unitig的关系
    size_t global_col_offset = 0; // 总列数 (Features)
    size_t nnz_count = 0;         // 非零元素总数 (Entries)
    const string mat_body_path = outpre + "_color_similarity_matrix.body";
    const string feat_path = outpre + "_features.txt";
    if(matrix) {
        open_checked(color_similarity_matrix, mat_body_path);
        open_checked(feature_file, feat_path);
    }
    ofstream variations_file;
    ofstream variations_seq_file;
    ofstream variations_sample_file;
    const string vseq_path = outpre + "_variations_seq.txt";
    const string vsamp_path = outpre + "_variations_sample.txt";
    if(decompose){
        open_checked(variations_seq_file, vseq_path);
        open_checked(variations_sample_file, vsamp_path);
    } 
    ofstream colorfiles;
    const string col_path = outpre + "_colors.txt";
    open_checked(colorfiles, col_path);
    map<string,int> ColorIds = setColorId(colorfiles);
    close_checked(colorfiles, col_path);
    string ref_color_name = resolveReferenceColorName(ColorIds, referencegenome);
    int max_cid = -1;
    for (const auto &kv : ColorIds) {
        if (kv.second > max_cid) max_cid = kv.second;
    }
    vector<string> id_to_seqid(max_cid + 1);
    for (const auto &kv : ColorIds) {
        if (kv.second >= 0 && (size_t)kv.second < id_to_seqid.size()) {
            id_to_seqid[kv.second] = get_seq_id(kv.first);
        }
    }
    ofstream bubbles_file;
    const string bg_path = outpre + "_bubble_graph.tsv";
    open_checked(bubbles_file, bg_path);
    bubbles_file<<"superbubble_id\tsource\ttarget\n";
    ofstream unitig_sample_mapping_file;
    const string usm_path = outpre + "_unitig_sample_mapping.tsv";
    open_checked(unitig_sample_mapping_file, usm_path);
    unitig_sample_mapping_file << "superbubble_idx\tunitig_idx\tsample_idx\n";
    if (nb_threads == 0) nb_threads = 1;
    const size_t DECOMPOSE_BATCH_SIZE = (nb_threads > 1) ? 256 : 1;
    vector<BubbleDecomposeTask> decompose_batch;
    if (decompose) decompose_batch.reserve(DECOMPOSE_BATCH_SIZE);
    vector<UnitigColorMap<MyBool>> ordered_unitigs;
    ordered_unitigs.reserve(ccdbg.size());
    for (const auto &unitig : ccdbg) {
        ordered_unitigs.push_back(unitig);
    }
    sort(ordered_unitigs.begin(), ordered_unitigs.end(),
         [](const UnitigColorMap<MyBool> &a, const UnitigColorMap<MyBool> &b) {
             return a.getData()->getData(a)->get_id() < b.getData()->getData(b)->get_id();
         });
    bubblenodes noderecords;
    for (const auto &unitig : ordered_unitigs){
        bool in_sink=false;
        bool is_reverse = false;
        bool is_inner = false;
        UnitigColorMap<MyBool> sinknode;
        if (noderecords.inner_nodes.count(unitig.getData()->getData(unitig)->get_id()))
        {
            is_inner = true;
        }
        if(is_inner) continue;
        if (noderecords.sinks.find({unitig.getData()->getData(unitig)->get_id(),(unitig.strand?"-":"+")}) != noderecords.sinks.end()){
            continue;
        } 
        const pair<UnitigColorMap<MyBool>, UnitigColorMap<MyBool>> p = extractSuperBubble(decompose,ColorIds,id_to_seqid,color_similarity_matrix,feature_file,global_col_offset,nnz_count,unitig,alpha,outfile,outfile_bubble,outpre,bubble_seqs_detail,bubble_by_len,matrix,ref_color_name,noderecords,reference_str,variations_file,variations_seq_file,variations_sample_file,nb_super_bubble,bubbles_file,unitig_sample_mapping_file,max_paths,&decompose_batch);
        if (decompose && decompose_batch.size() >= DECOMPOSE_BATCH_SIZE) flushDecomposeBatch(decompose_batch, nb_threads, ColorIds, id_to_seqid, reference_str, max_paths, outpre, variations_sample_file);
        (void)p;

        string s_seq = reverse_complement(unitig.referenceUnitigToString());
        size_t pos = 0;
        size_t len = s_seq.size();
        UnitigColorMap<MyBool> node = findUnitig((char *)s_seq.c_str(),pos,len);
        if (node.isEmpty) continue;
        if (noderecords.sinks.find({node.getData()->getData(node)->get_id(),(node.strand?"-":"+")}) != noderecords.sinks.end()){
            continue;
        }
        const pair<UnitigColorMap<MyBool>, UnitigColorMap<MyBool>> p_ = extractSuperBubble(decompose,ColorIds,id_to_seqid,color_similarity_matrix,feature_file,global_col_offset,nnz_count,node,alpha,outfile,outfile_bubble,outpre,bubble_seqs_detail,bubble_by_len,matrix,ref_color_name,noderecords,reference_str,variations_file,variations_seq_file,variations_sample_file,nb_super_bubble,bubbles_file,unitig_sample_mapping_file,max_paths,&decompose_batch);
        if (decompose && decompose_batch.size() >= DECOMPOSE_BATCH_SIZE) flushDecomposeBatch(decompose_batch, nb_threads, ColorIds, id_to_seqid, reference_str, max_paths, outpre, variations_sample_file);
        (void)p_;
    }
    if (decompose && !decompose_batch.empty()) flushDecomposeBatch(decompose_batch, nb_threads, ColorIds, id_to_seqid, reference_str, max_paths, outpre, variations_sample_file);
    close_checked(bubbles_file, bg_path);
    close_checked(unitig_sample_mapping_file, usm_path);
    if (decompose) {
        close_checked(variations_seq_file, vseq_path);
        close_checked(variations_sample_file, vsamp_path);
    }
    if(matrix) {
        close_checked(color_similarity_matrix, mat_body_path);
        close_checked(feature_file, feat_path);
        const string mtx_path = outpre + "_color_similarity_matrix.mtx";
        std::ofstream final_matrix;
        open_checked(final_matrix, mtx_path);
        final_matrix << "%%MatrixMarket matrix coordinate integer general" << std::endl;
        final_matrix << ccdbg.getColorNames().size() << " " << global_col_offset << " " << nnz_count << endl;
        std::ifstream body_in(mat_body_path);
        if (!body_in.is_open()) {
            throw std::runtime_error("Cannot read temporary matrix body: " + mat_body_path);
        }
        final_matrix << body_in.rdbuf();
        body_in.close();
        close_checked(final_matrix, mtx_path);
        std::remove(mat_body_path.c_str());
    }
    outfile << nb_super_bubble << " super bubbles found" << endl;
    close_checked(outfile, sb_path);
    if (bubble_seqs_detail) close_checked(outfile_bubble, bseq_path);
    cout << nb_super_bubble << " super bubbles found" << endl;
}

UnitigColorMap<MyBool> CCDBG::findUnitigdetail(const int& uid,const string &referencegenome)
{
    vector<string> allcols = ccdbg.getColorNames();
    UnitigColorMap<MyBool> temp_u;
    Dynamic M;
    for (const auto& unitig : ccdbg)
    {
        if(unitig.getData()->getData(unitig)->get_id()==uid)
        {
            cout<< "Top 3 Colors for "<< uid << ":" << endl;
            int colnum=0;
            vector<string> unitig_colors = unitig.getData()->getSubUnitigColorNames(unitig);
 	        for(string& col:unitig_colors){
                cout<< col << endl;
                colnum++;
                if (colnum>2) break;
            } 
            cout<< unitig_colors.size() <<"\tsamples\n";
            bool unitig_inref = M.is_element_in_vector(unitig_colors,referencegenome);  
            cout << uid << (unitig.strand ? '+' : '-') << "\t" << (unitig_inref ? "inref" : "not in ref") << " : " << unitig.referenceUnitigToString() <<endl;
            cout<< "Predecessors for "<< uid << ":" << endl;
            for(auto &u:unitig.getPredecessors()) cout << u.getData()->getData(u)->get_id() << (u.strand ? '+' : '-') << " : " << u.referenceUnitigToString() <<endl;
            if (!unitig.getSuccessors().hasSuccessors())
            { 
                    cout <<"Unitig is no successor, it is a tip"  << endl;
                    return unitig;
            }
            else{
                cout<< "Successors for "<< uid << ":" << endl;
                for (auto& u : unitig.getSuccessors()) cout << u.getData()->getData(u)->get_id() << (u.strand ? '+' : '-') << " : " << u.referenceUnitigToString() <<endl;
                return unitig;
            }
        }
    }
    return temp_u;
}

UnitigColorMap<MyBool> CCDBG::findUnitig(const char* s,const size_t& pos,const size_t& len)
{
    UnitigColorMap<MyBool> unitig = ccdbg.findUnitig(s,pos,len);
    //cout << unitig.getData()->getData(unitig)->get_id() << endl;
    return unitig;
}
