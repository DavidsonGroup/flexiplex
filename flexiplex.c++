// Copyright 2023 Nadia Davidson
// This program is distributed under the MIT License.
// We also ask that you cite this software in publications
// where you made use of it for any part of the data analysis.

#include <iostream>
#include <fstream>
#include <istream>
#include <string>
#include <sstream>
#include <unordered_set>
#include <unordered_map>
#include <map>
#include <stdlib.h>
#include <unistd.h>
#include <vector>
#include <algorithm>
#include <thread>
#include <numeric>
#include <cstring>

#include "edlib.h"

using namespace std;

// Append .1 to version for dev code, remove for release
// e.g. 1.00.1 (dev) goes to 1.01 (release)
const static string VERSION="1.02.7";

struct PredefinedStruct {
  string description;
  string params;
};


// predefined settings for known barcode/search schemes
// new setting added to this map will automatically be available
static const map< string, PredefinedStruct> predefinedMap = {
  {"10x3v3", {"10x version 3 3' chemistry", //option string and description for help information
	      "-x CTACACGACGCTCTTCCGATCT -b ???????????????? -u ???????????? -x TTTTTTTTT -f 8 -e 2"}}, //settings
  {"10x3v2",{"10x version 2 3' chemistry",
	     "-x CTACACGACGCTCTTCCGATCT -b ???????????????? -u ?????????? -x TTTTTTTTT -f 8 -e 2"}},
  {"10x5v2",{"10x version 2 5' chemistry",
	     "-x CTACACGACGCTCTTCCGATCT -b ???????????????? -u ?????????? -x TTTCTTATATGGG -f 8 -e 2"}},
  {"10x_atac",{"10x ATAC-Seq",
	       "-x ACCGAGATCTACAC -b ???????????????? -x CGCGTCTGTCGTCGGCAGCGTCAGATGTGTATAAGAGACAG -f 8 -e 2"}},
  {"grep",{"Simple grep-like search (edit distance up to 2)",
	   "-f 2 -k ? -b \'\' -u \'\' -l false -r false"}}
};

// the help information which is printed when a user puts in the wrong
// combination of command line options.
void print_usage(){
  cerr << "usage: flexiplex [options] [reads_input]\n\n";

  cerr << "  reads_input: a .fastq or .fasta file. Will read from stdin if empty.\n\n";

  cerr << "  options: \n";
  cerr << "     -k known_list   Either 1) a text file of expected barcodes in the first column,\n";
  cerr << "                     one row per barcode, or 2) a comma-separated string of barcodes.\n";
  cerr << "                     Without this option, flexiplex will search and report possible barcodes.\n";
  cerr << "                     The generated list can be used for known_list in subsequent runs.\n";
  cerr << "     -l true/false   Replace read ID with barcodes+UMI (default: true)\n"; 
  cerr << "     -r true/false   Remove search strings including flanking sequence and split read\n";
  cerr << "                     if multiple barcodes found (default: true).\n";
  cerr << "     -a true/false   Output all reads, including those without a barcode match\n";
  cerr << "                     (default: false). The read comment gains the uncorrected\n";
  cerr << "                     barcode and UMI as observed in the read:\n";
  cerr << "                       CB:Z:<barcode>\tCR:Z:<raw barcode>\tUB:Z:<umi>\tUR:Z:<raw umi>\n";
  cerr << "                     CB and UB are '-' when no known barcode matched, as is CR\n";
  cerr << "                     when no flanking sequence was found. Reads are not listed in\n";
  cerr << "                     the reads_barcodes.txt table unless a barcode was assigned.\n";
  cerr << "     -s true/false   Sort reads into separate files by barcode (default: false)\n";
  cerr << "     -c true/false   Add a _C suffix to the read identifier of any chimeric reads\n";
  cerr << "                     (default: false). For instance if,\n";
  cerr << "                       @BC_UMI#READID_+1of2\n";
  cerr << "                     is chimeric, it will become:\n";
  cerr << "                       @BC_UMI#READID_+1of2_C\n";
  cerr << "     -n prefix       Prefix for output filenames.\n";
  cerr << "     -e N            Maximum edit distance to barcode (default 2).\n";
  cerr << "     -f N            Maximum edit distance to primer+polyT (default 8).\n";
  cerr << "     -p N            Number of threads (default: 1).\n\n";

  cerr << "  Specifying adaptor / barcode structure: \n";
  cerr << "     -x sequence Append flanking sequence to search for\n";
  cerr << "     -b sequence Append the barcode pattern to search for\n";
  cerr << "     -u sequence Append the UMI pattern to search for\n";
  cerr << "     Notes:\n";
  cerr << "          The order of these options matters\n";
  cerr << "          ? - can be used as a wildcard\n";
  cerr << "     When no search pattern x,b,u option is provided, the following default pattern is used: \n";
  cerr << "          primer: CTACACGACGCTCTTCCGATCT\n";
  cerr << "          barcode: ????????????????\n";
  cerr << "          UMI: ????????????\n";
  cerr << "          polyT: TTTTTTTTT\n";
  cerr << "     which is the same as providing: \n";
  cerr << "         -x CTACACGACGCTCTTCCGATCT -b ???????????????? -u ???????????? -x TTTTTTTTT\n\n";

  cerr << "  Predefined search schemes:\n";
  auto pds_itr = predefinedMap.begin();
  for(; pds_itr!=predefinedMap.end(); pds_itr++){
    cerr << "    -d " << pds_itr->first << "\t\t" << pds_itr->second.description << ", equivalent to:\n";
    cerr << "\t\t\t\t"<< pds_itr->second.params << "\n";
  }
  cerr << "\n     -h     Print this usage information.\n\n";
  cerr << "Have a different barcode scheme you would like Flexiplex to work with? Post a request at:\n" ;
  cerr << "https://github.com/DavidsonGroup/flexiplex/issues\n\n" ;

  cerr << "If you use Flexiplex in your research, please cite our paper:\n" ;
  cerr << "O. Cheng et al., Flexiplex: a versatile demultiplexer and search tool for omics data, Bioinformatics, Volume 40, Issue 3, 2024 \n";

  cerr << endl;
}

// complement nucleotides - used to reverse complement string
char complement(char& c){
  switch(c){
  case 'A' : return 'T';
  case 'T' : return 'A';
  case 'G' : return 'C';
  case 'C' : return 'G';
  default: return 'N';
  }
}

//Inplace reverse complement
void reverse_complement(string & seq){
   reverse(seq.begin(),seq.end());
   transform(seq.begin(),seq.end(),seq.begin(),complement);
}

//Holds the found barcode and associated information
struct Barcode {
  string barcode;
  string umi;
  string raw_barcode; // barcode as observed in the read, before correction
  string raw_umi;     // UMI at the position implied by the search pattern
  int editd;
  int flank_editd;
  int flank_start;
  int flank_end;
  bool unambiguous;
} ;

// A Barcode with a negative edit distance is a placeholder for a read which
// could not be assigned to any barcode in the known list. These are only ever
// created when all reads are being reported (-a).
inline bool is_unassigned(const Barcode & bc){ return bc.editd < 0; }

// number of entries which were assigned a barcode from the known list
inline int count_assigned(const vector<Barcode> & vec_bc){
  int n = 0;
  for(int b = 0; b < vec_bc.size(); b++)
    if(!is_unassigned(vec_bc.at(b))) n++;
  return n;
}

struct SearchResult {
  string read_id;
  string qual_scores;
  string line;
  string rev_line;
  vector<Barcode> vec_bc_for;
  vector<Barcode> vec_bc_rev;
  int count;
  bool chimeric;
};

// Code for fast edit distance calculation for short sequences modified from
// https://en.wikibooks.org/wiki/Algorithm_Implementation/Strings/Levenshtein_distance#C++
// s2 is always assumned to be the shorter string (barcode)
unsigned int edit_distance(const std::string& s1, const std::string& s2, unsigned int &end, int max_editd){

  std::size_t len1 = s1.size()+1, len2 = s2.size()+1;
  const char * s1_c = s1.c_str(); const char * s2_c = s2.c_str();

  vector< unsigned int> dist_holder(len1*len2);
  //initialise the edit distance matrix.
  //penalise for gaps at the start and end of the shorter sequence (j)
  //but not for shifting the start/end of the longer sequence (i,0)
  dist_holder[0]=0; //[0][0]
  for(unsigned int j = 1; j < len2; ++j) dist_holder[j] = j; //[0][j];
  for(unsigned int i = 1; i < len1; ++i) dist_holder[i*len2] = 0; //[i][0];

  int best=len2;
  end=len1-1;

  //loop over the distance matrix elements and calculate running distance
  for (unsigned int j = 1; j < len2; ++j) {
    bool any_below_threshold = false; // flag used for early exit
    for (unsigned int i = 1; i < len1; ++i) {
      int sub = (s1_c[i - 1] == s2_c[j - 1]) ? 0 : 1; // are the bases the same?

      // if yes, no need to increment distance
      if (sub == 0) {
        dist_holder[i * len2 + j] = dist_holder[(i - 1) * len2 + (j - 1)];
      }

      // otherwise add insertion, deletion or substitution
      else {
        // clang-format off
        dist_holder[i*len2+j] = std::min({ //j+i*len2  //set[i][j]
          dist_holder[(i-1)*len2+j] + 1, //[i-1][j]
          dist_holder[i*len2+(j-1)] + 1, //[i][j-1]
          dist_holder[(i-1)*len2+(j-1)] + 1}); // ((s1_c[i - 1] == s2_c[j - 1]) ? 0 : 1) });
        // clang-format on
      }
      if (dist_holder[i * len2 + j] <= max_editd) {
        any_below_threshold = true;
      }

      // if this is the last row in j
      if (j == (len2 - 1) && dist_holder[i * len2 + j] < best) {
        // check if this is the best running score
        best = dist_holder[i * len2 + j];
        end = i; // update the end position of alignment
      }
    }

    // early exit to save time.
    if(!any_below_threshold) {
      return(100);
    }
  }

  return best; // return edit distance
}

// extract UMI from the read after barcode matching
std::string get_umi(const std::string &seq,
                    const std::vector<std::pair<std::string, std::string>> &search_pattern,
                    const std::vector<int> &read_to_subpatterns,
                    const int umi_index, const int bc_index,
                    const bool sliding_window_match, // if true, use left_bound and endDistance
                    const int left_bound,
                    const int endDistance
                    ) {

  int umi_start, umi_length;
  std::string umi_pad = "";

  if (umi_index == -1) {
    return ""; // protocol does not have UMI
  }

  umi_length = search_pattern[umi_index].second.length();
  
  if (umi_index == bc_index + 1) {
    // UMI right after BC
    if (sliding_window_match) {
      umi_start = left_bound + endDistance;
    } else {
      umi_start = read_to_subpatterns[bc_index] + search_pattern[bc_index].second.length();
    }
    if (seq.length() < umi_start + umi_length) {
      // read not long enough, pad N to the end
      umi_length = seq.length() - umi_start;
      umi_pad = std::string(search_pattern[umi_index].second.length() - umi_length, 'N');
    }
    return seq.substr(umi_start, umi_length) + umi_pad;
  } else if (umi_index == bc_index - 1) {
    // UMI right before BC
    int bc_start = sliding_window_match ? left_bound + endDistance - static_cast<int>(search_pattern[bc_index].second.length()) : read_to_subpatterns[bc_index];
    // umi should start umi_offset bases before BC
    int umi_offset = search_pattern[umi_index].second.length();
    if (bc_start < umi_offset) {
      // not enough bases before BC
      umi_pad = std::string(umi_offset - bc_start, 'N');
      umi_start = 0;
      umi_length -= umi_offset - bc_start;
    } else {
      umi_start = bc_start - umi_offset;
    }
    auto temp = seq.substr(umi_start, umi_length) + umi_pad;

    return umi_pad + seq.substr(umi_start, umi_length);

  } else {
    // UMI not next to BC, no idea which side was truncated
    if (read_to_subpatterns.size() > umi_index + 1) {
      // UMI is not the last subpattern
      // use the start of the next subpattern as the end of UMI
      umi_start = read_to_subpatterns[umi_index];
      umi_length = min(read_to_subpatterns[umi_index + 1] - umi_start, umi_length);
      umi_pad = std::string(search_pattern[umi_index].second.length() - umi_length, 'N');
      return seq.substr(umi_start, umi_length) + umi_pad;
    } else {
      // UMI is the last subpattern
      umi_start = read_to_subpatterns[umi_index];
      umi_length = min((int) seq.length() - umi_start, umi_length);
      umi_pad = std::string(search_pattern[umi_index].second.length() - umi_length, 'N');
      return seq.substr(umi_start, umi_length) + umi_pad;
    }
  }
}

// Given a string 'seq' search for substring with primer and polyT sequence followed by
// a targeted search in the region for barcode
// Sequence seearch is performed using edlib

Barcode get_barcode(string & seq,
		    unordered_set<string> *known_barcodes,
		    int flank_max_editd,
		    int barcode_max_editd,
        const std::vector<std::pair<std::string, std::string>> &search_pattern) {

  const int OFFSET=5; //wiggle room in bases of the expected barcode start site to search.

  //initialise struct variables for return:
  Barcode barcode;
  barcode.editd=100; barcode.flank_editd=100; barcode.unambiguous = false;
  barcode.flank_start=-1; barcode.flank_end=-1; //no flank located (yet)

  //initialise edlib configuration
  // Use IUPAC codes
  EdlibEqualityPair additionalEqualities[28] = {
    {'R', 'A'}, {'R', 'G'},
    {'K', 'G'}, {'K', 'T'},
    {'S', 'G'}, {'S', 'C'},
    {'Y', 'C'}, {'Y', 'T'},
    {'M', 'A'}, {'M', 'C'},
    {'W', 'A'}, {'W', 'T'},
    {'B', 'C'}, {'B', 'G'}, {'B', 'T'},
    {'H', 'A'}, {'H', 'C'}, {'H', 'T'},
    {'?', 'A'}, {'?', 'C'}, {'?', 'G'}, {'?', 'T'},
    {'D', 'A'}, {'D', 'G'}, {'D', 'T'},
    {'V', 'A'}, {'V', 'C'}, {'V', 'G'}
  };
  EdlibAlignConfig edlibConf = {flank_max_editd, EDLIB_MODE_HW, EDLIB_TASK_PATH, additionalEqualities, 28};

  // concatenate patterns in search_pattern in insertion order
  std::string search_string;
  for (const auto &pair : search_pattern) {
    search_string += pair.second;
  }

  // shorter than the pattern, skip search
  if (seq.length() < search_string.length()) {
    return barcode;
  }

  //search for the concatenated pattern
  EdlibAlignResult result = edlibAlign(search_string.c_str(), search_string.length(), seq.c_str(), seq.length(), edlibConf);
  if(result.status != EDLIB_STATUS_OK | result.numLocations==0 ){
    edlibFreeAlignResult(result);
    return(barcode); // no match found - return
  } //fill in info about found primer and polyT location
  barcode.flank_editd=result.editDistance;
  barcode.flank_start=result.startLocations[0];
  barcode.flank_end=result.endLocations[0];

  // Extract sub-patterns from aligment directly
  std::vector<long unsigned int> subpattern_lengths;
  for (const auto &pair : search_pattern) {
    subpattern_lengths.push_back(pair.second.length());
  }

  std::vector<long unsigned int> subpattern_ends;
  subpattern_ends.resize(subpattern_lengths.size());
  std::partial_sum(subpattern_lengths.begin(), subpattern_lengths.end(), subpattern_ends.begin());

  vector<int> read_to_subpatterns;
  read_to_subpatterns.reserve(subpattern_ends.size() + 1);
  read_to_subpatterns.emplace_back(barcode.flank_start);

  // initialise pointers
  int i_read = barcode.flank_start;
  int i_pattern = 0;
  int i_subpattern = 0;

  // walk through edlib aligment
  // 0 for match
  // 1 for insertion to target
  // 2 for insertion to query
  // 3 for mismatch
  std::vector<unsigned char> alignment_vector(result.alignment, result.alignment + result.alignmentLength);
  for (const auto& value : alignment_vector) {
    if (value != 1) {
      i_read++;
    }
    if (value != 2) {
      i_pattern++;
    }
    if (i_pattern >= subpattern_ends[i_subpattern]) {
      read_to_subpatterns.emplace_back(i_read);
      i_subpattern++;
    }
  }

  edlibFreeAlignResult(result);


  // Work out the index of BC and UMI in the pattern
  // TODO: Should this be done in main to be more efficient?
  // TODO: Handle edge cases where BC / UMI is not speficied in the pattern
  int bc_index = -1, umi_index = -1;
  auto it_pattern =
      std::find_if(search_pattern.begin(), search_pattern.end(),
                   [](const std::pair<std::string, std::string> &pair) {
                     return pair.first == "BC";
                   });
  if (it_pattern != search_pattern.end()) {
    bc_index = std::distance(search_pattern.begin(), it_pattern);
  } else {
    // error
  }
  it_pattern =
      std::find_if(search_pattern.begin(), search_pattern.end(),
                   [](const std::pair<std::string, std::string> &pair) {
                     return pair.first == "UMI";
                   });
  if (it_pattern != search_pattern.end()) {
    umi_index = std::distance(search_pattern.begin(), it_pattern);
  } else {
    // error
  }

  //if not checking against known list of barcodes, return sequence after the primer
  //also check for a perfect match straight up as this will save computer later.
  //
  // read_to_subpatterns[subpattern_index] gives start of subpattern in the read
  std::string exact_bc = seq.substr(
      read_to_subpatterns[bc_index],
      search_pattern[bc_index].second.length());

  //keep the barcode and UMI as observed, at the positions the search pattern
  //implies. These are recorded before the known list is consulted so that they
  //are available whether or not a known barcode is matched below.
  barcode.raw_barcode = exact_bc;
  barcode.raw_umi = get_umi(seq, search_pattern, read_to_subpatterns, umi_index, bc_index, false, 0, 0);

  if (known_barcodes->size()==0 || (known_barcodes->find(exact_bc) != known_barcodes->end())){
    barcode.barcode=exact_bc;
    barcode.editd=0;
    barcode.unambiguous=true;
    barcode.umi = barcode.raw_umi;
    return(barcode);
  }

  // otherwise widen our search space and the look for matches with errors

  int left_bound = max(
    read_to_subpatterns[bc_index] - OFFSET, // widen the search by using an OFFSET
    0                                       // set a maximum starting character index of 0
  );
  int max_length = search_pattern[bc_index].second.length() + 2 * OFFSET;

  std::string barcode_seq = seq.substr(left_bound, max_length);

  //iterate over all the known barcodes, checking each sequentially
  unordered_set<string>::iterator known_barcodes_itr=known_barcodes->begin();
  unsigned int editDistance, endDistance;

  for(; known_barcodes_itr != known_barcodes->end(); known_barcodes_itr++){
    search_string = *known_barcodes_itr; //known barcode to check against
    editDistance = edit_distance(barcode_seq, search_string, endDistance, barcode_max_editd);

    if (editDistance == barcode.editd) {
      barcode.unambiguous = false;
    } else if (editDistance < barcode.editd && editDistance <= barcode_max_editd) { // if best so far, update
      barcode.unambiguous = true;
      barcode.editd = editDistance;
      barcode.barcode = *known_barcodes_itr;
      barcode.umi = get_umi(seq, search_pattern, read_to_subpatterns, umi_index, bc_index, true, left_bound, endDistance);

      //if perfect match is found we're done.
      if (editDistance == 0) {
      	return(barcode);
      }
    }

  }
  return(barcode); //return the best matched barcode and associated information
}

//search a read for one or more barcodes (parent function that calls get_barcode)
//keep_unassigned reports a read whose flanking sequence was found but which
//matched no known barcode, rather than discarding it (see the -a option).
vector<Barcode> big_barcode_search(string & sequence, unordered_set<string> & known_barcodes, int max_flank_editd, int max_editd, const std::vector<std::pair<std::string, std::string>> &search_pattern, bool keep_unassigned=false) {

  vector<Barcode> return_vec; //vector of all the barcodes found

  //search for barcode
  Barcode result=get_barcode(sequence,&known_barcodes,max_flank_editd,max_editd, search_pattern); //,ss);
  if(result.editd<=max_editd && result.unambiguous) //add to return vector if edit distance small enough
    return_vec.push_back(result);

  //if a result was found, mask out the flanking sequence and search again in case there are more.
  if(return_vec.size()>0){
    string masked_sequence = sequence;
    for(int i=0; i<return_vec.size(); i++){
      int flank_length=return_vec.at(i).flank_end-return_vec.at(i).flank_start;
      masked_sequence.replace(return_vec.at(i).flank_start,flank_length,string(flank_length,'X'));
    } //recursively call this function until no more barcodes are found
    vector<Barcode> masked_res;
    masked_res=big_barcode_search(masked_sequence,known_barcodes,max_flank_editd,max_editd, search_pattern); //,ss);
    return_vec.insert(return_vec.end(),masked_res.begin(),masked_res.end()); //add to result
  } else if(keep_unassigned && result.flank_start>=0 && result.flank_editd<=max_flank_editd){
    //the flanking sequence was found but no known barcode matched it. Report the
    //read as unassigned, keeping the observed barcode and UMI along with the
    //flank coordinates, so that trimming behaves as it does for a match.
    //Note this branch does not recurse, so a read is never reported unassigned
    //more than once.
    result.barcode="-";
    result.umi=result.raw_umi;
    result.editd=-1;
    result.unambiguous=false;
    return_vec.push_back(result);
  }
  return(return_vec);

}

// utility function to check true/false input options
bool get_bool_opt_arg(string value){
  transform(value.begin(), value.end(), value.begin(), ::tolower);
  if (value.compare("true")==0 || value.compare("t")==0 || value.compare("1")==0){
    return true;
  } else if (value.compare("false")==0 || value.compare("f")==0 || value.compare("0")==0){
    return false;
  } else {
    cerr << "Unknown argument to boolean option\n";
    print_usage();
    exit(1);
  }
}

// print information about barcodes
void print_stats(string read_id, vector<Barcode> & vec_bc, ostream & out_stream){
  for(int b=0; b<vec_bc.size() ; b++){
    if(is_unassigned(vec_bc.at(b))) continue; //nothing to report for these
    out_stream << read_id << "\t"
	       << vec_bc.at(b).barcode << "\t"
	       << vec_bc.at(b).flank_editd << "\t"
	       << vec_bc.at(b).editd << "\t"
	       << vec_bc.at(b).umi << "\n";
  }
}

void print_line(string id, string read, string quals, bool is_fastq, ostream & out_stream){

  //output to the new read file
    if(is_fastq)
      out_stream << "@" << id << "\n";
    else
      out_stream << ">" << id << "\n";
    out_stream << read << "\n";
    if(is_fastq){
      out_stream << "+" << id << "\n";
      out_stream << quals << "\n";
    }
}

//print fastq or fasta lines..
//print_all_reads adds the uncorrected barcode/UMI to the read comment as CR/UR.
//emit_unassigned reports a read for which no flanking sequence was found at all;
//it must only be set for one of the two strands so the read isn't printed twice.
void print_read(string read_id, string read, string qual,
		vector<Barcode> & vec_bc, string prefix,
		bool split, unordered_set<string> & found_barcodes,
		bool change_id,
		bool trim_barcodes,
		bool chimeric, bool is_fastq, bool print_all_reads,
		bool emit_unassigned){

    auto vec_size = vec_bc.size();

    if(emit_unassigned && vec_size==0){
      //No flanking sequence was found, so there is nothing to trim and no
      //observed barcode to report. Flank coordinates of -1 leave the read whole.
      Barcode unassigned;
      unassigned.barcode="-"; unassigned.umi="-";
      unassigned.raw_barcode="-"; unassigned.raw_umi="-";
      unassigned.editd=-1; unassigned.flank_editd=-1;
      unassigned.flank_start=-1; unassigned.flank_end=-1;
      unassigned.unambiguous=false;
      vec_bc.push_back(unassigned);
      vec_size=1;
    }
    
    //loop over the barcodes found... usually will just be one
    for (int b = 0; b < vec_size; b++) {

      // format the new read id. Using FLAMES format.
      stringstream ss;
      ss << (b + 1) << "of" << vec_size;
      if (chimeric) {
        ss << "_" << "C";
      }

      string barcode = vec_bc.at(b).barcode;
      // also add the proper FASTQ way: \tCB:Z:barcode\tUB:Z:umi
      // when reporting all reads, the uncorrected barcode and UMI follow as CR/UR
      string tags = "\tCB:Z:" + barcode + "\tUB:Z:" + vec_bc[b].umi;
      if(print_all_reads)
        tags = "\tCB:Z:" + barcode + "\tCR:Z:" + vec_bc[b].raw_barcode +
               "\tUB:Z:" + vec_bc[b].umi + "\tUR:Z:" + vec_bc[b].raw_umi;
      string new_read_id =
          barcode + "_" + vec_bc.at(b).umi + "#" + read_id + ss.str() + tags;

      // work out the start and end base in case multiple barcodes
      // note: read_start+1, see issue #63
      int read_start = vec_bc.at(b).flank_end + 1;
      int read_length = read.length() - read_start;

      for (int f = 0; f < vec_size; f++) {
        int temp_read_length = vec_bc.at(f).flank_start - read_start;
        if (temp_read_length >= 0 && temp_read_length < read_length)
          read_length = temp_read_length;
      }
      string qual_new = ""; // don't trim the quality scores if it's a fasta file

      if (qual != "") {
        if((read_start+read_length)>(qual.length())) {
          cerr << "WARNING: sequence and quality lengths diff for read: " << read_id << ". Ignoring read." << endl;
          return;
        }
        qual_new = qual.substr(read_start, read_length);
      }
      string read_new = read.substr(read_start, read_length);

      if(b == 0 && !change_id){ // if the read IDs shouldn't be updated with barcode and UMI
        new_read_id = read_id;
      }
      if(b == 0 && !trim_barcodes){ // override if read shouldn't be cut
        read_new = read;
        qual_new = qual;
        b = vec_size; // force loop to exit after this iteration
      }

      // Skip reads that become empty after trimming
      if (read_new.length() == 0) {
        continue;
      }

      if (split) { // to a file if splitting by barcode
        string outname = prefix + "_" + barcode + ".";
        if (qual == "")
          outname += "fasta";
        else
          outname += "fastq";
        ofstream outstream;
        if (found_barcodes.insert(barcode).second)
          outstream.open(outname); // override file if this is the first read
                                   // for the barcode
        else
          outstream.open(outname, ofstream::app); // remove file if this is the
                                                  // first read for the barcode
        print_line(new_read_id, read_new, qual_new, is_fastq, outstream);
        outstream.close();
      } else {
        print_line(new_read_id, read_new, qual_new, is_fastq, std::cout);
      }
    }
}

// separated out from main so that this can be run with threads
void search_read(vector<SearchResult> & reads, unordered_set<string> & known_barcodes,
  int flank_edit_distance, int edit_distance,
  const std::vector<std::pair<std::string, std::string>> &search_pattern,
  bool keep_unassigned) {

  for (int r=0; r<reads.size(); r++){
    //forward search
    auto forward_reads = big_barcode_search(
      reads[r].line,
      known_barcodes,
      flank_edit_distance,
      edit_distance,
      search_pattern,
      keep_unassigned
    );

    // get reverse complement
    reads[r].rev_line = reads[r].line;
    reverse_complement(reads[r].rev_line);

    //Check the reverse complement of the read
    auto reverse_reads = big_barcode_search(
        reads[r].rev_line,
	known_barcodes,
	flank_edit_distance,
	edit_distance,
        search_pattern,
	keep_unassigned
    );

    reads[r].vec_bc_for = forward_reads;
    reads[r].vec_bc_rev = reverse_reads;

    int n_for = count_assigned(reads[r].vec_bc_for);
    int n_rev = count_assigned(reads[r].vec_bc_rev);

    // An unassigned read must only be reported once. Drop the placeholder when
    // the opposite strand carries a real barcode, or when the flanking sequence
    // was found on both strands, in which case the better match is kept.
    if(keep_unassigned){
      bool for_unassigned = reads[r].vec_bc_for.size()==1 && is_unassigned(reads[r].vec_bc_for.at(0));
      bool rev_unassigned = reads[r].vec_bc_rev.size()==1 && is_unassigned(reads[r].vec_bc_rev.at(0));
      if(for_unassigned && rev_unassigned){
	if(reads[r].vec_bc_for.at(0).flank_editd <= reads[r].vec_bc_rev.at(0).flank_editd)
	  reads[r].vec_bc_rev.clear();
	else
	  reads[r].vec_bc_for.clear();
      } else if(for_unassigned && n_rev>0){
	reads[r].vec_bc_for.clear();
      } else if(rev_unassigned && n_for>0){
	reads[r].vec_bc_rev.clear();
      }
    }

    reads[r].count = n_for + n_rev;

    // a chimeric read occurs when there are barcodes detected in both the forward
    // and reverse strands.
    reads[r].chimeric = n_for && n_rev;
  }
}

// check if file already exists
bool file_exists(const std::string &filename) {
  std::ifstream infile(filename);
  return infile.good();
}

// MAIN is here!!
int main(int argc, char **argv) {
  std::ios_base::sync_with_stdio(false);

  cerr << "FLEXIPLEX " << VERSION << "\n";

  // Variables to store user options
  // Set these to their defaults
  int expected_cells = 0;      //(d)
  int edit_distance = 2;       //(e)
  int flank_edit_distance = 8; //(f)

  // set the output filenames
  string out_stat_filename = "reads_barcodes.txt";
  string out_bc_filename = "barcodes_counts.txt";
  string out_filename_prefix = "flexiplex"; //(n)

  bool split_file_by_barcode = false; //(s)
  bool add_barcode_to_id = true;      //(l)
  bool remove_barcodes = true;        //(r)
  bool print_chimeric = false;        //(c)
  bool print_all_reads = false;       //(a)
  
  std::vector<std::pair<std::string, std::string>> search_pattern;

  // Set of known barcodes
  unordered_set<string> known_barcodes;
  unordered_set<string> found_barcodes;

  // threads
  int n_threads = 1;

  /*** Pass command line option *****/
  int c;
  int params = 1;
  ifstream file;
  string line;

  vector<char *> myArgs(argv, argv + argc);

  while ((c = getopt(myArgs.size(), myArgs.data(),
                     "d:k:l:r:b:u:x:e:f:n:s:hp:c:a:")) != EOF) {
    switch (c) {
    case 'd': { // d=predefined list of settings for various search/barcode
                // schemes
      if (predefinedMap.find(optarg) == predefinedMap.end()) {
        cerr << "Unknown argument, " << optarg
             << ", passed to option -d. See list below for options.\n";
        print_usage();
        exit(1);
      } // else
      cerr << "Using predefined settings for " << optarg << ".\n";
      istringstream settingsStream(predefinedMap.find(optarg)->second.params);
      string token;
      vector<char *> newArgv;
      while (settingsStream >> token) { // code created with the help of chatGPT
        token.erase(remove(token.begin(), token.end(), '\''), token.end());
        char *newArg =
            new char[token.size() +
                     1]; // +1 for null terminator //need to delete these later.
        strcpy(newArg, token.c_str());
        newArgv.push_back(newArg); // Append the token to the new argv
      }
      params += 2;
      myArgs.insert(myArgs.begin() += params, newArgv.begin(), newArgv.end());
      break;
    }
    case 'k': { // k=list of known barcodes
      string file_name(optarg);
      string bc;
      /**** READ BARCODE LIST FROM FILE ******/
      file.open(file_name);
      if (!(file.good())) { // if the string given isn't a file
        cerr << "Reading known barcodes from string: " << file_name << "\n";
        stringstream bc_list(file_name);
        while (getline(bc_list, bc, ',')) // tokenize
          known_barcodes.insert(bc);
      } else {
        // otherwise get the barcodes from the file..
        cerr << "Setting known barcodes from " << file_name << "\n";
        while (getline(file, line)) {
          istringstream line_stream(line);
          line_stream >> bc;
          known_barcodes.insert(bc);
        }
        file.close();
      }
      cerr << "Number of known barcodes: " << known_barcodes.size() << "\n";
      if (known_barcodes.size() == 0) {
        print_usage();
        exit(1); // case barcode file is empty
      }
      params += 2;
      break;
    }
    case 'l': {
      add_barcode_to_id = get_bool_opt_arg(optarg);
      cerr << "Setting read IDs to be updated with barcode: " << add_barcode_to_id << "\n";
      params += 2;
      break;
    }
    case 'a': {
      print_all_reads = get_bool_opt_arg(optarg);
      cerr << "Setting output all reads regardless of match to: " << print_all_reads << "\n";
      params += 2;
      break;
    }
    case 'r': {
      remove_barcodes = get_bool_opt_arg(optarg);
      cerr << "Setting barcode trimming and read splitting to: " << remove_barcodes << "\n";
      params += 2;
      break;
    }
    case 'e': {
      edit_distance = atoi(optarg);
      cerr << "Setting max barcode edit distance to: " << edit_distance << "\n";
      params += 2;
      break;
    }
    case 'f': {
      flank_edit_distance = atoi(optarg);
      cerr << "Setting max flanking sequence edit distance to: "
           << flank_edit_distance << "\n";
      params += 2;
      break;
    }
    // x, u, b arguments inserts subpatterns to search_pattern
    case 'x': {
      search_pattern.push_back(std::make_pair("Unnamed Seq", optarg));
      cerr << "Adding flank sequence to search for: " << optarg << "\n";
      params += 2;
      break;
    }
    case 'u': {
      search_pattern.push_back(std::make_pair("UMI", optarg));
      cerr << "Setting UMI to search for: " << optarg << "\n";
      params += 2;
      break;
    }
    case 'b': {
      search_pattern.push_back(std::make_pair("BC", optarg));
      cerr << "Setting barcode to search for: " << optarg << "\n";
      params += 2;
      break;
    }
    case 'h': {
      print_usage();
      exit(0);
    }
    case 'n': {
      out_filename_prefix = optarg;
      cerr << "Setting output filename prefix to: " << out_filename_prefix
           << "\n";
      params += 2;
      break;
    }
    case 's': {
      split_file_by_barcode = get_bool_opt_arg(optarg);
      cerr << "Split read output into separate files by barcode: "
           << split_file_by_barcode << "\n";
      int max_split_bc = 50;
      if (known_barcodes.size() > max_split_bc) {
        cerr << "Too many barcodes to split into separate files: "
             << known_barcodes.size() << "> " << max_split_bc << "\n";
        split_file_by_barcode = false;
      }
      params += 2;
      break;
    }
    case 'c': {
      print_chimeric = get_bool_opt_arg(optarg);

      params += 2;
      break;
    }
    case 'p': {
      n_threads = atoi(optarg);
      cerr << "Setting number of threads to " << n_threads << endl;
      params += 2;
      break;
    }
    case '?': // other unknown options
      cerr << "Unknown option.. stopping" << endl;
      print_usage();
      exit(1);
    }
  }

  // default case when no x, u, b is speficied
  if (search_pattern.empty()) {
    cerr << "Using default search pattern: " << endl;
    search_pattern = {{"primer", "CTACACGACGCTCTTCCGATCT"},
                      {"BC", std::string(16, '?')},
                      {"UMI", std::string(12, '?')},
                      {"polyA", std::string(9, 'T')}};
    for (auto i : search_pattern)
      std::cerr << i.first << ": " << i.second << "\n";
  }

  cerr << "For usage information type: flexiplex -h" << endl;

  istream *in;
  ifstream reads_ifs;

  // check that a read file is given
  if (params >= myArgs.size()) {
    cerr << "No filename given... getting reads from stdin..." << endl;
    in = &std::cin;
  } else {
    // check that the reads fileis okay
    string reads_file = myArgs[params];
    reads_ifs.open(reads_file);
    if (!(reads_ifs.good())) {
      cerr << "Unable to open file " << reads_file << endl;
      print_usage();
      exit(1);
    }
    in = &reads_ifs;
  }

  /********* FIND BARCODE IN READS ********/
  string sequence;
  int bc_count = 0;
  int r_count = 0;
  int multi_bc_count = 0;

  ofstream out_stat_file;
  out_stat_filename = out_filename_prefix + "_" + out_stat_filename;
  out_bc_filename = out_filename_prefix + "_" + out_bc_filename;

  if (known_barcodes.size() > 0) {
    if (file_exists(out_stat_filename)) {
      cerr << "File " << out_stat_filename
           << " already exists, overwriting." << endl;
    }
    out_stat_file.open(out_stat_filename, std::ios::trunc);
    out_stat_file << "Read\tCellBarcode\tFlankEditDist\tBarcodeEditDist\tUMI\n";
  }

  cerr << "Searching for barcodes...\n";

  bool is_fastq = true;
  unordered_map<string, int> barcode_counts;
  string read_id_line;

  if (getline(*in, read_id_line)) { // check the first line for file type
    if (read_id_line[0] == '>') {
      is_fastq = false;
    } else if (read_id_line[0] == '@') { // fasta - ignore!
    } else {
      cerr << "Unknown read format... exiting" << endl;
      exit(1);
    }
  }

  while (getline(*in, line)) {
    const int buffer_size = 2000; // number of reads to pass to one thread.

    vector<vector<SearchResult>> sr_v(n_threads);
    for (int i = 0; i < n_threads; i++) {
      sr_v[i] = vector<SearchResult>(buffer_size);
    }

    vector<thread> threads(n_threads);

    // get n_threads*buffer number of reads..
    for (int t = 0; t < n_threads; t++) {
      for (int b = 0; b < buffer_size; b++) {
        SearchResult &sr = sr_v[t][b];

        sr.line = line;
        string read_id;

        istringstream line_stream(read_id_line);
	line_stream >> sr.read_id;
        sr.read_id.erase(0, 1);

        if (!is_fastq) { // fasta (account for multi-lines per read)
          string buffer_string;
          while (getline(*in, buffer_string) && buffer_string[0] != '>')
            sr.line += buffer_string;
          read_id_line = buffer_string;
        } else { // fastq (get quality scores)
          for (int s = 0; s < 2; s++) {
            getline(*in, sr.qual_scores);
          }
          getline(*in, read_id_line);
        }

        r_count++; // progress counter
        if (// display for every 10,000 reads first
            (r_count < 100000 && r_count % 10000 == 0) ||
            // and then every 100,000 reads after
            (r_count % 100000 == 0)) {
          cerr << r_count / ((double)1000000) << " million reads processed.."
               << endl;
        }

        // this is quite ugly, must be a better way to do this..
        if (b == buffer_size - 1 && t == n_threads - 1) {
          break; // if it's the last in the chunk don't getline as this happens
                 // in the while statement
        } else if (!getline(*in, line)) { // case we are at the end of the
                                          // reads.
          sr_v[t].resize(b + 1);
          threads[t] = std::thread(search_read, ref(sr_v[t]),
                                   ref(known_barcodes), flank_edit_distance,
                                   edit_distance, ref(search_pattern),
                                   print_all_reads);
          for (int t2 = t + 1; t2 < n_threads; t2++) {
            sr_v[t2].resize(0);
          }

          goto print_result; // advance the line
        }
      }
      // send reads to the thread
      threads[t] =
          std::thread(search_read, ref(sr_v[t]), ref(known_barcodes),
                      flank_edit_distance, edit_distance, ref(search_pattern),
                      print_all_reads);
    }

  print_result:
    // START print_result LABEL...

    // loop over the threads and print out the results
    for (int t = 0; t < sr_v.size(); t++) {
      if (sr_v[t].size() > 0)
        threads[t].join(); // wait for the threads to finish before printing

      for (int r = 0; r < sr_v[t].size(); r++) { // loop over the reads

        for (int b = 0; b < sr_v[t][r].vec_bc_for.size(); b++)
          if (!is_unassigned(sr_v[t][r].vec_bc_for.at(b)))
            barcode_counts[sr_v[t][r].vec_bc_for.at(b).barcode]++;
        for (int b = 0; b < sr_v[t][r].vec_bc_rev.size(); b++)
          if (!is_unassigned(sr_v[t][r].vec_bc_rev.at(b)))
            barcode_counts[sr_v[t][r].vec_bc_rev.at(b).barcode]++;

        if (sr_v[t][r].count > 0)
          bc_count++;
        if (sr_v[t][r].chimeric) {
          multi_bc_count++;
        }

        if (known_barcodes.size() !=
            0) { // if we are just looking for all possible barcodes don't
                 // output reads etc.

          print_stats(sr_v[t][r].read_id, sr_v[t][r].vec_bc_for, out_stat_file);
          print_stats(sr_v[t][r].read_id, sr_v[t][r].vec_bc_rev, out_stat_file);

          // No flanking sequence was found on either strand, so nothing was
          // located to report. Let the forward call, and only the forward call,
          // emit the read as unassigned so it isn't printed twice.
          bool no_flank_found = sr_v[t][r].vec_bc_for.size() == 0 &&
                                sr_v[t][r].vec_bc_rev.size() == 0;

          print_read(
            sr_v[t][r].read_id + "_+",
            sr_v[t][r].line,
            sr_v[t][r].qual_scores,
            sr_v[t][r].vec_bc_for,
            out_filename_prefix,
            split_file_by_barcode,
            found_barcodes,
	    add_barcode_to_id,
            remove_barcodes,
            print_chimeric && sr_v[t][r].chimeric, // include chimeric information if requested
            is_fastq,
	    print_all_reads,
	    print_all_reads && no_flank_found
          );

          // case we just want to print read once if multiple bc found.
          if (remove_barcodes || sr_v[t][r].vec_bc_for.size() == 0) {
            // for a chimeric read, we first need to reverse the quality scores
            reverse(sr_v[t][r].qual_scores.begin(), sr_v[t][r].qual_scores.end());

            print_read(
              sr_v[t][r].read_id + "_-",
              sr_v[t][r].rev_line,
              sr_v[t][r].qual_scores,
              sr_v[t][r].vec_bc_rev,
              out_filename_prefix,
              split_file_by_barcode,
              found_barcodes,
	      add_barcode_to_id,
              remove_barcodes,
              print_chimeric && sr_v[t][r].chimeric, // include chimeric information if requested
              is_fastq,
	      print_all_reads,
	      false // already handled by the forward strand above
            );
          }
        }
      }
    }

    // END print_result LABEL
  }

  reads_ifs.close();

  // print summary statistics
  cerr << "Number of reads processed: " << r_count << "\n";
  cerr << "Number of reads where a barcode was found: " << bc_count << "\n";
  cerr << "Number of reads where more than one barcode was found: "
       << multi_bc_count << "\n";
  cerr << "All done!" << endl;
  cerr << "If you like Flexiplex, please cite us! https://doi.org/10.1093/bioinformatics/btae102" << endl;

  if (known_barcodes.size() > 0) {
    out_stat_file.close();
    return (0);
  }

  if (barcode_counts.size() == 0)
    return (0);

  typedef std::pair<std::string, int> pair;
  vector<pair> bc_vec;

  copy(barcode_counts.begin(), barcode_counts.end(),
       back_inserter<vector<pair>>(bc_vec));

  sort(bc_vec.begin(), bc_vec.end(), [](const pair &l, const pair &r) {
    if (l.second != r.second)
      return l.second > r.second;
    return l.first < r.first;
  });

  vector<int> hist(bc_vec[0].second);
  ofstream out_bc_file;

  out_bc_file.open(out_bc_filename);

  for (auto const &bc_pair : bc_vec) {
    out_bc_file << bc_pair.first << "\t" << bc_pair.second << "\n";
    hist[bc_pair.second - 1]++;
  }

  out_bc_file.close();

  cout << "Reads\tBarcodes"
       << "\n";
  for (int i = hist.size() - 1; i >= 0; i--)
    cout << i + 1 << "\t" << hist[i] << "\n";
}

