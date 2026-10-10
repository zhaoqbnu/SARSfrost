#ifndef CDBG_HPP_
#define CDBG_HPP_

#include "CompactedDBG.hpp"
#include "MyBool.hpp"

using namespace std;

class CDBG{


private:
	CompactedDBG<MyBool> & cdbg;
public:

    CDBG(CompactedDBG<MyBool> &cdbg);  


	void setUnitigId();

	
	void printInfo(const bool &verbose,const string& outpre);




	void findBubble(const string& outpre);
	
	pair<UnitigMap<MyBool>, UnitigMap<MyBool>> extractBubble(const UnitigMap<MyBool> &s);

        //char* reverse_complement(char *s);

	void findSuperBubble(const string& outpre);

	pair<UnitigMap<MyBool>, UnitigMap<MyBool>> extractSuperBubble(const UnitigMap<MyBool> &s,ofstream &outfile);

	UnitigMap<MyBool> findUnitig(int& uid);
        
	void clearMarking(const unordered_set<UnitigMap<MyBool>, UnitigMapHash<MyBool> > &set_km_seen);

	void setNoBubble(const unordered_set<UnitigMap<MyBool>, UnitigMapHash<MyBool> > &set_km_seen,pair<UnitigMap<MyBool>, UnitigMap<MyBool>>);

	UnitigMap<MyBool> findUnitigdetail(const int& uid);

	UnitigMap<MyBool> findUnitig(const char* s,const size_t& pos,const size_t& len);

};




#endif
