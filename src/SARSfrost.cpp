#include <iostream>
#include <stack>
#include <queue>
#include <unordered_set>
#include <algorithm>
#include <string>
#include <fstream>
#include <map>
#include <vector>
#include <cstdlib>
#include <cctype>
#include <cerrno>
#include <limits>
#include <stdexcept>
#include "ColoredCDBG.hpp"
#include "MyBool.hpp"
#include "CCDBG.hpp"
#include "CDBG.hpp"
#include "Dynamic.hpp"

using namespace std;

void PrintUsage() {
    std::cout << "SARSfrost -g <BifrostGraph> -f <BifrostColors> -o <outfile_prefix> " << std::endl << std::endl;

    std::cout << "Mandatory parameters with required argument:" << std::endl << std::endl
              << "  -g, --graphfile            Input Bifrost graph file (GFA format)"
              << std::endl << std::endl
              << "Optional parameters with required argument:" << std::endl << std::endl
              << "  -f, --colorfile            Input Bifrost color file (BFG_COLORS format)"
              << std::endl
              << "  -o, --outprefix            Prefix for result files (default: 'output')"
              << std::endl
              << "  -t, --threads              Number of threads (default is 1)"
              << std::endl
              << "  -r, --referencegenome      Input reference genome file"
              << std::endl
              << "  -u, --uid                  Unitig Detail"
              << std::endl
              << "  -d, --u_seq_detail         Find unitig by seq detail"
              << std::endl
              << "  --max-paths <N>            Cap per-node DFS paths in --decompose (default: 1000, 0 = unlimited)"
              << std::endl << std::endl
              << "Optional parameters with no argument:" << std::endl << std::endl
              << "  -v, --verbose              Print information messages during construction"
              << std::endl
              << "  -i, --info                 Return file containing information of Bifrost graph"
              << std::endl
              << "  -b, --bubble               Find Bubbles"
              << std::endl
              << "  -p                         Find bubbles (uncolored graph mode shorthand)"
              << std::endl
              << "  -s, --bubble_seqs_detail   Find Bubbles Details (This parameter will output seqs detail in superbubble!)"
              << std::endl
              << "  -m, --matrix               Output color_similarity_matrix"
              << std::endl
              << "  -l, --bubble_by_len        Find Bubbles by Length"
              << std::endl
              << "  --decompose                Decompose Superbubble to simplebubble"
              << std::endl << std::endl;
}

struct Options {
    std::string graphfile;
    std::string colorfile;
    size_t nb_threads;
    bool verbose;
    std::string outprefix;
    std::string referencegenome;
    bool info;
    bool bubble;
    bool p;
    int uid;
    std::string u_seq_detail;
    bool bubble_by_len;
    bool bubble_seqs_detail;
    bool hadref;
    bool matrix;
	bool decompose;
    size_t max_paths;

    Options() : nb_threads(1), verbose(false), outprefix("output"), info(false), bubble(false), p(false), uid(0),
                bubble_by_len(false), bubble_seqs_detail(false), matrix(false), decompose(false), max_paths(1000), referencegenome(""), u_seq_detail("") {}
};

static size_t parseSizeTArg(const char* optname, const char* val, bool allow_zero) {
    if (val == nullptr || *val == '\0') {
        throw std::invalid_argument(std::string("Empty value for ") + optname);
    }
    const char* p = val;
    while (*p && std::isspace(static_cast<unsigned char>(*p))) ++p;
    if (*p == '\0' || *p == '-') {
        throw std::invalid_argument(std::string("Invalid non-negative integer for ") + optname + ": " + val);
    }
    char* end = nullptr;
    errno = 0;
    unsigned long long parsed = std::strtoull(p, &end, 10);
    if (errno == ERANGE || end == p) {
        throw std::invalid_argument(std::string("Invalid integer for ") + optname + ": " + val);
    }
    while (*end && std::isspace(static_cast<unsigned char>(*end))) ++end;
    if (*end != '\0') {
        throw std::invalid_argument(std::string("Invalid integer for ") + optname + ": " + val);
    }
    if (!allow_zero && parsed == 0) {
        throw std::invalid_argument(std::string("Value for ") + optname + " must be >= 1");
    }
    return static_cast<size_t>(parsed);
}

void parseOptions(int argc, char **argv, Options& opt) {
    int oc; // option character

    // Define the long options
    static struct option long_options[] = {
        {"graphfile", required_argument, 0, 'g'},
        {"colorfile", required_argument, 0, 'f'},
        {"outprefix", required_argument, 0, 'o'},
        {"threads", required_argument, 0, 't'},
        {"referencegenome", required_argument, 0, 'r'},
        {"uid", required_argument, 0, 'u'},
        {"u_seq_detail", required_argument, 0, 'd'},
        {"verbose", no_argument, 0, 'v'},
        {"info", no_argument, 0, 'i'},
        {"bubble", no_argument, 0, 'b'},
        {"bubble_by_len", no_argument, 0, 'l'},
        {"bubble_seqs_detail", no_argument, 0, 's'},
        {"matrix", no_argument, 0, 'm'},
        {"decompose", no_argument, 0, 0},
        {"max-paths", required_argument, 0, 0},
        {"p", no_argument, 0, 'p'},
        {0, 0, 0, 0}  // End of options
    };

    try {
        int option_index = 0;
        while ((oc = getopt_long(argc, argv, "o:t:g:f:r:u:d:ibvpslm", long_options, &option_index)) != -1) {
            switch (oc) {
                case 'g':
                    opt.graphfile = optarg;
                    break;
                case 'f':
                    opt.colorfile = optarg;
                    break;
                case 'o':
                    opt.outprefix = optarg;
                    break;
                case 'r':
                    opt.referencegenome = optarg;
                    break;
                case 't':
                    opt.nb_threads = parseSizeTArg("-t/--threads", optarg, false);
                    break;
                case 'u': {
                    size_t uid_val = parseSizeTArg("-u/--uid", optarg, false);
                    if (uid_val > static_cast<size_t>(std::numeric_limits<int>::max())) {
                        throw std::invalid_argument("Value for -u/--uid exceeds int range");
                    }
                    opt.uid = static_cast<int>(uid_val);
                    break;
                }
                case 'd':
                    opt.u_seq_detail = optarg;
                    break;
                case 'v':
                    opt.verbose = true;
                    break;
                case 'i':
                    opt.info = true;
                    break;
                case 'b':
                    opt.bubble = true;
                    break;
                case 'l':
                    opt.bubble_by_len = true;
                    break;
                case 's':
                    opt.bubble_seqs_detail = true;
                    break;
                case 'm':
                    opt.matrix = true;
                    break;
                case 'p':
                    opt.p = true;
                    break;
                case 0:  // 处理没有字符对应的长选项
                    if (strcmp(long_options[option_index].name, "decompose") == 0) {
                        opt.decompose = true;
                    } else if (strcmp(long_options[option_index].name, "max-paths") == 0) {
                        opt.max_paths = parseSizeTArg("--max-paths", optarg, true);
                    }
                    break;
                // Handle errors
                case ':':  // Missing option argument
                case '?':  // Unknown option
                default:
                    std::cerr << "Invalid option\n";
                    PrintUsage();
                    exit(EXIT_FAILURE);
            }
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << std::endl;
        PrintUsage();
        exit(EXIT_FAILURE);
    }

    if (opt.graphfile.empty()) {
        std::cerr << "No input file given to load Bifrost graph!" << std::endl;
        PrintUsage();
        exit(EXIT_FAILURE);
    }
}


void clearMarking(const unordered_set<UnitigColorMap<MyBool>, UnitigMapHash<DataAccessor<MyBool>, DataStorage<MyBool>>>& set_km_seen){

for (const auto& ucm : set_km_seen){

	DataAccessor<MyBool>* da_ucm = ucm.getData();
	MyBool* data_ucm = da_ucm->getData(ucm);

	data_ucm->clear(ucm);
}
}

void clearMarking(ColoredCDBG<MyBool>& ccdbg){

for (const auto& unitig : ccdbg){

	DataAccessor<MyBool>* da_ucm = unitig.getData();
	MyBool* data_ucm = da_ucm->getData(unitig);

	data_ucm->clear(unitig);
}
}

void BFS_Recursive(const UnitigColorMap<MyBool>& ucm){

DataAccessor<MyBool>* da = ucm.getData(); // Get DataAccessor from unitig
MyBool* data = da->getData(ucm); // Get boolean from DataAccessor

if (data->is_not_visited() && data->is_not_seen()){

	data->set_visited(); // Set boolean to indicate unitig was visited

	for (auto& successor : ucm.getSuccessors()){ // Iterate over successors of a unitig

		DataAccessor<MyBool>* da_succ = successor.getData(); // Get DataAccessor from unitig successor
		MyBool* data_succ = da_succ->getData(successor); // Get boolean from DataAccessor

		if (data_succ->is_not_visited()) data_succ->set_seen(); // Set boolean to indicate unitig was seen (visited but not traversed yet)
	}

	for (auto& predecessor : ucm.getPredecessors()){ // Iterate over predecessors of a unitig

		DataAccessor<MyBool>* da_pred = predecessor.getData(); // Get DataAccessor from unitig predecessor
		MyBool* data_pred = da_pred->getData(predecessor); // Get boolean from DataAccessor

		if (data_pred->is_not_visited()) data_pred->set_seen(); // Set boolean to indicate unitig was visited (visited but not traversed yet)
	}

	// Traverse successors
	for (auto& successor : ucm.getSuccessors()){

		DataAccessor<MyBool>* da_succ = successor.getData(); // Get DataAccessor from unitig successor
		MyBool* data_succ = da_succ->getData(successor); // Get boolean from DataAccessor

		if (data_succ->is_seen()){

			data_succ->set_not_seen_visited();

			BFS_Recursive(successor);
		}
	}

	// Traverse predecessors
	for (auto& predecessor : ucm.getSuccessors()){

		DataAccessor<MyBool>* da_pred = predecessor.getData(); // Get DataAccessor from unitig predecessor
		MyBool* data_pred = da_pred->getData(predecessor); // Get boolean from DataAccessor

		if (data_pred->is_seen()){

			data_pred->set_not_seen_visited();

			BFS_Recursive(predecessor);
		}
	}
}
}

void BFS_Iterative(const UnitigColorMap<MyBool>& ucm){

queue<UnitigColorMap<MyBool>> q; // Create queue of unitig to traverse
UnitigColorMap<MyBool> ucm_tmp(ucm); // Create a non-const local copy of unitig given in parameter

DataAccessor<MyBool>* da = ucm_tmp.getData(); // Get DataAccessor from unitig
MyBool* data = da->getData(ucm_tmp); // Get boolean from DataAccessor

data->set_visited(); // Set boolean to indicate unitig was visited

q.push(ucm_tmp); // Push unitig to traverse on the stack

while (!q.empty()){ // While they are unitigs to traverse in the stack

	ucm_tmp = q.front(); // Get unitig at the front of the queue

	q.pop(); // Delete unitig at the front of the queue

	for (auto& successor : ucm_tmp.getSuccessors()){ // Traverse successors

		DataAccessor<MyBool>* da_succ = successor.getData(); // Get DataAccessor from successor
		MyBool* data_succ = da_succ->getData(successor); // Get boolean from DataAccessor

		if (data_succ->is_not_visited()){ // If boolean indicates the successor was not visited

			data_succ->set_visited(); // Set boolean to indicate successor was visited

			q.push(successor); // Traverse neighbors of successor
		}
	}

	// Traverse predecessors
	for (auto& predecessor : ucm_tmp.getPredecessors()){

		DataAccessor<MyBool>* da_pred = predecessor.getData(); // Get DataAccessor from predecessor
		MyBool* data_pred = da_pred->getData(predecessor); // Get boolean from DataAccessor

		if (data_pred->is_not_visited()){ // If boolean indicates the predecessor was not visited

			data_pred->set_visited(); // Set boolean to indicate predecessor was visited

			q.push(predecessor); // Traverse neighbors of predecessor
		}
	}
}
}

void DFS_Recursive(const UnitigColorMap<MyBool>& ucm){

DataAccessor<MyBool>* da = ucm.getData(); // Get DataAccessor from unitig
MyBool* data = da->getData(ucm); // Get boolean from DataAccessor

if (data->is_not_visited()){

	data->set_visited(); // Set boolean to indicate unitig was visited

	for (auto& successor : ucm.getSuccessors()) DFS_Recursive(successor); // Traverse neighbors of successor
	for (auto& predecessor : ucm.getPredecessors()) DFS_Recursive(predecessor); // Traverse neighbors of predecessor
}
}

void DFS_Iterative(const UnitigColorMap<MyBool>& ucm){

stack<UnitigColorMap<MyBool>> stck; // Create stack of unitig to traverse
UnitigColorMap<MyBool> ucm_tmp(ucm); // Create a non-const local copy of unitig given in parameter

stck.push(ucm_tmp); // Push first unitig to traverse on the stack

while (!stck.empty()){ // While they are unitigs to traverse in the stack

	ucm_tmp = stck.top(); // Get the unitig on top of the stack

	stck.pop(); // Delete unitig on the top of the stack

	DataAccessor<MyBool>* da = ucm_tmp.getData(); // Get DataAccessor from unitig
	MyBool* data = da->getData(ucm_tmp); // Get boolean from DataAccessor

	if (data->is_not_visited()){ // If boolean indicates the unitig was not visited

		data->set_visited(); // Set boolean to indicate unitig was visited

		// Add successors to stack of unitigs to traverse
		for (auto& successor : ucm_tmp.getSuccessors()) stck.push(successor);
		// Add predecessors to stack of unitigs to traverse
		for (auto& predecessor : ucm_tmp.getPredecessors()) stck.push(predecessor);
	}
}
}

void traverse(ColoredCDBG<MyBool>& ccdbg, const bool DFS = true, const bool iterative = true){

for (auto& unitig : ccdbg){ // Iterate over unitigs of a colored de Bruijn graph

	if (iterative) DFS ? DFS_Iterative(unitig) : BFS_Iterative(unitig); // Traverse neighbors of unitig in an iterative manner
	else DFS ? DFS_Recursive(unitig) : BFS_Recursive(unitig); // Traverse neighbors of unitig in a recursive manner
}

clearMarking(ccdbg);
}

size_t getNbConnectedComponent(ColoredCDBG<MyBool>& ccdbg){

size_t nb_cc = 0; // Number of connected components

for (auto& unitig : ccdbg){ // Iterate over unitigs of a colored de Bruijn graph

	DataAccessor<MyBool>* da = unitig.getData(); // Get DataAccessor from unitig
	MyBool* data = da->getData(unitig); // Get boolean from DataAccessor

	if (data->is_not_visited()){ // If boolean indicates the unitig was not visited

		++nb_cc; // It's a new connected components

		DFS_Iterative(unitig); // Traverse neighbors of unitig in DFS
	}
}

clearMarking(ccdbg);

return nb_cc;
}


string ref_str(string referencegenome){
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

/*
int main(int argc, char *argv[])
{
	if (argc<2){
		PrintUsage();
	}
	else{
		Options opt;
		parseOptions(argc, argv, opt);
		//string refseqs = ref_str();
		if(!opt.colorfile.empty()){//如果传入颜色文件，数据结构加载为ccdbg
			ColoredCDBG<MyBool> ccdbg;
			if (ccdbg.read(opt.graphfile, opt.colorfile, opt.nb_threads, opt.verbose)){
				cout << "Graph loading successful" << endl;
			}
			else{
				cout << "Graph could not be loaded! Exit." << endl;
				exit (EXIT_FAILURE);
			}
			CCDBG g(ccdbg);
			g.setUnitigId(opt.outprefix);
			if (opt.info){
				g.printInfo(opt.verbose,opt.outprefix);
			} 
			if(opt.bubble){
				cout<<"Finding bubbles"<<endl;
				g.findSuperBubble(opt.bubble_by_len,opt.bubble_seqs_detail,opt.matrix,opt.outprefix,opt.referencegenome);
			}
			if(opt.uid>0){
			    cout<<"Finding Unitig "<<opt.uid<<endl;
			    UnitigColorMap<MyBool> unitig = g.findUnitigdetail(opt.uid, opt.referencegenome);
				string useq = unitig.referenceUnitigToString();
				string refseqs = ref_str(opt.referencegenome);
				int upos = refseqs.find(useq);
				cout << "unitig in ref pos is " << upos <<endl;
			}
			if(opt.u_seq_detail!="")
			{
                size_t pos = 0;
                size_t len = opt.u_seq_detail.size();
				UnitigColorMap<MyBool> unitig = g.findUnitig((char *)opt.u_seq_detail.c_str(),pos,len);
				cout << unitig.getData()->getData(unitig)->get_id() << endl;
			}
	}
	else{

		CompactedDBG<MyBool> cdbg;
			if (cdbg.read(opt.graphfile, opt.nb_threads, opt.verbose)){
				cout << "Graph loading successful" << endl;
			} else {
				cout << "Graph could not be loaded! Exit." << endl;
				exit (EXIT_FAILURE);
			}
			CDBG g(cdbg);
			if (opt.info){
				g.printInfo(opt.verbose,opt.outprefix);
			}
			if(opt.bubble){
				cout<<"finding bubbles super"<<endl;
				g.findSuperBubble(opt.outprefix);
			}
			if(opt.uid>0){
			    cout<<"Finding Unitig "<<opt.uid<<endl;
			    g.findUnitig(opt.uid);
			}
			if(opt.p){
				if(!opt.bubble){
					cout<<"finding bubbles"<<endl;
					g.findSuperBubble(opt.outprefix);
				}
			}
	}
}
}*/




void processGraph(const Options& opt, CCDBG& g) {
    g.setUnitigId(opt.outprefix,opt.referencegenome);

    if (opt.info) {
        g.printInfo(opt.verbose, opt.outprefix);
    }

    if (opt.bubble) {
        std::cout << "Finding bubbles" << std::endl;
        g.findSuperBubble(opt.decompose, opt.bubble_by_len, opt.bubble_seqs_detail, opt.matrix, opt.outprefix, opt.referencegenome, opt.max_paths, opt.nb_threads);
    }

    if (opt.uid > 0) {
        std::cout << "Finding Unitig " << opt.uid << std::endl;
        UnitigColorMap<MyBool> unitig = g.findUnitigdetail(opt.uid, opt.referencegenome);
        if (unitig.isEmpty) {
            std::cout << "Unitig " << opt.uid << " not found" << std::endl;
        } else {
            std::string useq = unitig.referenceUnitigToString();
            if (!opt.referencegenome.empty()) {
                std::string refseqs = ref_str(opt.referencegenome);
                size_t upos_sz = refseqs.find(useq);
                int upos = (upos_sz == std::string::npos) ? -1 : static_cast<int>(upos_sz);
                std::cout << "Unitig in ref pos is " << upos << std::endl;
            }
        }
    }

    if (!opt.u_seq_detail.empty()) {
        std::string query_seq = opt.u_seq_detail;
        std::transform(query_seq.begin(), query_seq.end(), query_seq.begin(),
                       [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
        size_t pos = 0;
        size_t len = query_seq.size();
        UnitigColorMap<MyBool> unitig = g.findUnitig(query_seq.c_str(), pos, len);
        if (unitig.isEmpty) {
            std::cout << "Unitig not found for sequence: " << opt.u_seq_detail << std::endl;
        } else {
            std::cout << unitig.getData()->getData(unitig)->get_id() << std::endl;
        }
    }
}

void processGraph(const Options& opt, CDBG& g) {
    g.setUnitigId();

    if (opt.info) {
        g.printInfo(opt.verbose, opt.outprefix);
    }

    if (opt.bubble) {
        std::cout << "Finding bubbles super" << std::endl;
        g.findSuperBubble(opt.outprefix);
    }

    if (opt.uid > 0) {
        std::cout << "Finding Unitig " << opt.uid << std::endl;
        g.findUnitigdetail(opt.uid);
    }

    if (opt.p && !opt.bubble) {
        std::cout << "Finding bubbles" << std::endl;
        g.findSuperBubble(opt.outprefix);
    }
}

int main(int argc, char *argv[]) {
    if (argc < 2) {
        PrintUsage();
        return EXIT_FAILURE;
    }

    Options opt;
    parseOptions(argc, argv, opt);

    try {
        if (!opt.colorfile.empty()) {
            ColoredCDBG<MyBool> ccdbg;
            // Read graph with opt.nb_threads; deterministic unitig/bubble ordering across -t values
            // is guaranteed by canonical sequence sorting in setUnitigId() and ID-ordered traversal in findSuperBubble().
            if (ccdbg.read(opt.graphfile, opt.colorfile, opt.nb_threads, opt.verbose)) {
                std::cout << "Graph loading successful" << std::endl;
                CCDBG g(ccdbg);
                processGraph(opt, g);
            } else {
                throw std::runtime_error("Graph could not be loaded!");
            }
        } else {
            CompactedDBG<MyBool> cdbg;
            if (cdbg.read(opt.graphfile, opt.nb_threads, opt.verbose)) {
                std::cout << "Graph loading successful" << std::endl;
                CDBG g(cdbg);
                processGraph(opt, g);
            } else {
                throw std::runtime_error("Graph could not be loaded!");
            }
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << std::endl;
        return EXIT_FAILURE;
    }

    return EXIT_SUCCESS;
}

