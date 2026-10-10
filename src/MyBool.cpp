#include "MyBool.hpp"
#include <queue>
#include <stack>
MyBool::MyBool() : b(NOT_VISITED_SEEN){} // Initiate the boolean to "not visited"


void MyBool::clear(const UnitigMap<MyBool>&  um_dest){

	set_not_seen_visited(); // Set the unitig to "not visited"

}   
void MyBool::concat(const UnitigMap<MyBool>& um_dest, const UnitigMap<MyBool>& um_src){

	set_not_seen_visited(); // Set the unitig to "not visited"

}

void MyBool::extract(const UnitigMap<MyBool> &um_src, bool last_extraction){

	set_not_seen_visited(); // Set the unitig to "not visited"

}

void MyBool::merge(const UnitigMap<MyBool> & um_dest,const const_UnitigMap<MyBool> & um_src ){

	set_not_seen_visited(); // Set the unitig to "not visited"

}



void MyBool::clear(const UnitigColorMap<MyBool>&  um_dest){
	set_not_seen_visited(); // Set the unitig to "not visited"

}

void MyBool::concat(const UnitigColorMap<MyBool>& um_dest, const UnitigColorMap<MyBool>& um_src){
	set_not_seen_visited(); // Set the unitig to "not visited"

}


void MyBool::extract(const UnitigColors* uc_dest, const UnitigColorMap<MyBool>& um_src, const bool last_extraction )
{

    set_not_seen_visited();

}

void MyBool::merge(const UnitigColors& uc_dest, const UnitigColorMap<MyBool>& um_dest, const const_UnitigColorMap<MyBool> & um_src)
{
	set_not_seen_visited();
}

void MyBool::toString() const {

            cout << "Unitig visited = " << (is_visited() ? "true" : "false") << endl;
            
            cout << "Unitig seen = " << (is_seen() ? "true" : "false") << endl;

}
