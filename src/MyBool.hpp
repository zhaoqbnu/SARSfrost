#ifndef MyBool_HPP_
#define MyBool_HPP_
#include <ColoredCDBG.hpp>

using namespace std;

typedef unsigned int uint32;

class MyBool : public CCDBG_Data_t<MyBool>, CDBG_Data_t<MyBool> {

    public:

		MyBool();

        void clear(const UnitigMap<MyBool> &um_dest);
        	
        void concat(const UnitigMap<MyBool>& um_dest, const UnitigMap<MyBool>& um_src);
        
        void extract(const UnitigMap<MyBool> &um_src, bool last_extraction);

        void merge	(const UnitigMap<MyBool> & um_dest,const const_UnitigMap<MyBool> & um_src );

		void clear(const UnitigColorMap<MyBool>&  um_dest);

		void concat(const UnitigColorMap<MyBool>& um_dest, const UnitigColorMap<MyBool>& um_src);

		void extract(const UnitigColors* uc_dest, const UnitigColorMap<MyBool>& um_src, const bool last_extraction );

		void merge(const UnitigColors& uc_dest, const UnitigColorMap<MyBool>& um_dest, const const_UnitigColorMap<MyBool> & um_src);

        void toString() const;

        inline void set_visited() { b = VISITED; } // Set the boolean to "visited"
        inline void set_seen() { b = SEEN; } // Set the boolean to "seen"
        inline void set_not_seen_visited() { b = NOT_VISITED_SEEN; } // Set the boolean to "not seen and not visited"

        inline bool is_visited() const { return (b == VISITED); } // return if the boolean is "visited"
        inline bool is_not_visited() const { return (b != VISITED); } // return if the boolean is "not visited"

        inline bool is_seen() const { return (b == SEEN); } // return if the boolean is "seen"
        inline bool is_not_seen() const { return (b != SEEN); } // return if the boolean is "not seen"


        inline void insert(uint32 i) { v.push_back(i);}
        inline bool visited_bubble(){return B;}// bubble strand
        inline void set_bubble(bool b){ B=b;}

        inline void set_id(size_t id ){ this->id=id;}
        inline size_t get_id(){return id;}

        inline void set_cid(size_t cid ){ this->cid=cid;}
        inline size_t get_cid(){return cid;}

        inline void set_SupperBubble(size_t b){S=b;} //small bubble
        inline size_t is_SupperBubble(){return S;}

        inline bool is_E(){return E;} //superbubble
        inline void set_E(bool b){E=b;}

    private:
        bool B=false;//bubble strand
    
        size_t S=0;//super bubble exit id

        bool E=false;
        

        size_t id = 0;
        size_t cid = 0;
        const static uint8_t NOT_VISITED_SEEN = 0x0;
        const static uint8_t VISITED = 0x1;
        const static uint8_t SEEN = 0x2;
        uint8_t b = NOT_VISITED_SEEN;
        vector<uint32> v;
};

#endif 