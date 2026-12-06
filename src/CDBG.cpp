#include "CDBG.hpp"
#include <string>
using namespace std;

string reverse_complementn(string s)
 {
     string rlt="";
     for(int i=0; i<=s.size(); i++) 
     {
         switch (s[i])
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

CDBG::CDBG(CompactedDBG<MyBool>& graph) : cdbg(graph){
	cout << "CDBG initialized!" << endl;
}

void CDBG::setUnitigId(){
    size_t id=0;
    for (const auto &unitig : cdbg)
        unitig.getData()->set_id(++id);
}

void CDBG::printInfo(const bool &verbose,const string& outpre)
{
    if(verbose){
        cout << ">>>>>>>>>Bifrost Graph Information>>>>>>>>>" << endl;
        cout<<"k:"<<cdbg.getK()<<"\t";
        cout<<"g:"<<cdbg.getG()<<"\t";
        cout<<"nbKmer:"<<cdbg.nbKmers()<<"\t";  
        cout<<"nbUnitig:"<<cdbg.size()<<"\t";
        cout<<"length:"<<cdbg.length()<<"\t"<<endl;
    }
    const string outpath = outpre + "_graph_info.txt";
    ofstream output(outpath, ofstream::out);
    if (!output.is_open()) {
        throw std::runtime_error("Cannot open output file: " + outpath);
    }
    output<<"k:"<<cdbg.getK()<<"\t";
    output<<"g:"<<cdbg.getG()<<"\t";
    output<<"nbKmer:"<<cdbg.nbKmers()<<"\t";  
    output<<"nbUnitig:"<<cdbg.size()<<"\t";
    output<<"length:"<<cdbg.length()<<"\t";
    output.close();
    if (!output) {
        throw std::runtime_error("Failed writing output file: " + outpath);
    }
}

void CDBG::clearMarking
(const unordered_set<UnitigMap<MyBool>, UnitigMapHash<MyBool> > &set_km_seen){
	for (const auto &ucm : set_km_seen)
    {

        MyBool *da_ucm = ucm.getData();

        da_ucm->clear(ucm);
    }
}

pair<UnitigMap<MyBool>, UnitigMap<MyBool>> CDBG::extractSuperBubble(const UnitigMap<MyBool> &s,ofstream &outfile){
    vector<UnitigMap<MyBool>> vertices_visit;
    vector<UnitigMap<MyBool>> bubble_contains;
    pair<UnitigMap<MyBool>, UnitigMap<MyBool>> p;
    unordered_set<UnitigMap<MyBool>, UnitigMapHash<MyBool> > set_km_seen;
    UnitigMap<MyBool> v(s);
    vertices_visit.push_back(v);
    while (!vertices_visit.empty()){ // While there are vertices to visit
        v = vertices_visit.back(); // Pick arbitrary vertex in the set
        vertices_visit.pop_back(); // Delete that vertex from the set
        MyBool *data =v.getData();  
        data->set_visited(); // Set boolean to indicate unitig was visited
        set_km_seen.insert(v);
        if (!v.getSuccessors().hasSuccessors()){ // Unitig is no successor, it is a tip
            clearMarking(set_km_seen);
            return p;
        }
        for (auto& u : v.getSuccessors()){
            if (u == s){ // Cycle including s
                cout<< u.getData()->get_id() << " is a cycle!" << endl;
                clearMarking(set_km_seen);
                return p;
            }
            MyBool* bool_u = u.getData();
            if (bool_u->is_not_visited()){
                if(bool_u->is_not_seen()){
                    bubble_contains.push_back(u);
                    }
	            bool_u->set_seen(); // Set boolean to indicate unitig was seen
	            set_km_seen.insert(u);
	            bool all_predecessor_visited = true;
	            for (const auto& predecessor : u.getPredecessors()){
                    const MyBool* data_pred= predecessor.getData();
	                if (data_pred->is_not_visited()){
	                    all_predecessor_visited = false;
	                    break;
	                }
	            }
	            if (all_predecessor_visited) vertices_visit.push_back(u);
        	}
        	else {
                clearMarking(set_km_seen);
                return p;
        	}
        }
        if (vertices_visit.size() == 1){
            bool not_seen = true;
            for (const auto& cucm : set_km_seen){
                if (cucm != vertices_visit[0]){
                    const MyBool* data_cucm  = cucm.getData();
                    if (data_cucm->is_seen()){
                        not_seen = false;
                        break;
                    }
                }
            }
            if (not_seen){

                for (const auto& successor : vertices_visit[0].getSuccessors()){
                    if (successor == s){ // cycle
                        cout<< successor.getData()->get_id() << " is a cycle!" << endl;
                        clearMarking(set_km_seen);
                        return p;
                    }
                }
                p.first = s;
                p.second = vertices_visit[0];
                size_t second_id = vertices_visit[0].getData()->get_id();
                size_t num =0;
                size_t len = bubble_contains[0].referenceUnitigToString().size();
                size_t f_len =0 ;
                for (const auto& unitig : bubble_contains){
                    if (unitig.getData()->get_id()!=second_id)
                    {
                        outfile << unitig.getData()->get_id() << ";" ;
                        num++;
                        f_len= unitig.referenceUnitigToString().size();
                    }
                }
                outfile << "\t" ;
                if(num==2){
                    outfile << "simple\t" ;
                    if (len == f_len) outfile << "SNP\t" ;
                    else outfile << "Indel\t" ;
                }
                else outfile << "complicate\t"<< "Unknown\t" ;
                bubble_contains.clear();
                clearMarking(set_km_seen);
                return p;
            }
        }
    }
    clearMarking(set_km_seen);
    return p;
}

void CDBG::findSuperBubble(const string& outpre){
    cout << "=== Computing super bubbles ===" << endl;
    size_t nb_super_bubble = 0;
    size_t nb_unitig_processed = 0;
    ofstream outfile;
    outfile.open(outpre+"_super_bubble.txt", ios::out | ios::trunc);
    if(outfile.fail()){
        cout<<"open super_bubble file error";
		exit (EXIT_FAILURE);
    }
    outfile<<"BUbbleInclude\tBUbbletype\tVariation\tBubbleId\tEntrance\tStrand\tExit\tStrand"<<endl;
    for (const auto& unitig : cdbg){
        const pair<UnitigMap<MyBool>, UnitigMap<MyBool>> p = extractSuperBubble(unitig,outfile);
        if (!p.first.isEmpty && !p.second.isEmpty){
            ++nb_super_bubble;
            UnitigMap<MyBool> v(unitig);
            //cout << p.first.getData()->get_id() << ":" << p.first.referenceUnitigToString() << "\t" << p.second.getData()->get_id() << ":" << p.second.referenceUnitigToString() <<endl;
            //cout << p.first.mappedSequenceToString()<< endl;
            string rc = reverse_complementn(p.first.mappedSequenceToString());
            cout << rc << endl;
            outfile << nb_super_bubble<<"\t"<<p.first.getData()->get_id()<< "\t" 
                    << (p.first.strand ? '+' : '-') << "\t" <<p.second.getData()->get_id()
                    <<"\t"<< (p.second.strand ? '+' : '-')  << endl;
        }
        ++nb_unitig_processed;
        if (nb_unitig_processed % 100000 == 0){
            cout << "Processed " << nb_unitig_processed << " unitigs: " << nb_super_bubble << " super bubbles so far" << endl;
            }
	    }
        cout << nb_super_bubble << " super bubbles found" << endl;
}


void CDBG::setNoBubble(const unordered_set<UnitigMap<MyBool>, UnitigMapHash<MyBool> > &set_km_seen,pair<UnitigMap<MyBool>, UnitigMap<MyBool>> p)
{
    for (const auto &ucm : set_km_seen)
    {
        if(ucm==p.second)
            continue;
        MyBool *da_ucm = ucm.getData();
        da_ucm->set_SupperBubble(-1);
    }
    p.first.getData()->set_SupperBubble(p.second.getData()->get_id());
}

UnitigMap<MyBool> CDBG::findUnitig(int &uid){
    UnitigMap<MyBool> temp_u;
    for (const auto& unitig : cdbg){
        if(unitig.getData()->get_id()==uid){
            cout << uid << ":" << unitig.referenceUnitigToString()<<endl;
            return unitig;
        }
    }
    cout << "Not Found unitig " << uid <<endl;
    return temp_u;
}

UnitigMap<MyBool> CDBG::findUnitigdetail(const int& uid){
    UnitigMap<MyBool> temp_u;
    for (const auto& unitig : cdbg)
    {
        cout << unitig.getData()->get_id() << endl;
        if(unitig.getData()->get_id()==uid)
        {
            cout << uid << (unitig.strand ? '+' : '-') <<  " : " << unitig.referenceUnitigToString() <<endl;
            cout<< "Predecessors for "<< uid << ":" << endl;
            for(auto &u:unitig.getPredecessors()) cout << u.getData()->get_id() << (u.strand ? '+' : '-') << " : " << u.referenceUnitigToString() <<endl;
            if (!unitig.getSuccessors().hasSuccessors())
            { 
                    cout <<"Unitig is no successor, it is a tip"  << endl;
                    return unitig;
            }
            else{
                cout<< "SUccessors for "<< uid << ":" << endl;
                for (auto& u : unitig.getSuccessors()) cout << u.getData()->get_id() << (u.strand ? '+' : '-') << " : " << u.referenceUnitigToString() <<endl;
                return unitig;
            }
        }
    }
    return temp_u;
}


UnitigMap<MyBool> CDBG::findUnitig(const char* s,const size_t& pos,const size_t& len){
    UnitigMap<MyBool> unitig = cdbg.findUnitig(s,pos,len);
    if(unitig.getData()){
        cout<< unitig.getData()->get_id()<<endl;
        cout << unitig.referenceUnitigToString()<<endl;
    }
    return unitig;
}