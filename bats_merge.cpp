//----------------------------------------------------------------
// Name        : bats_merge.cpp
// Author      : Remco Hoogenboezem
// Version     :
// Copyright   :
// Description :
//----------------------------------------------------------------
#include <filesystem>
#include <iostream>
#include <fstream>
#include <vector>
#include <map>
#include <getopt.h>
#include <htslib/kstring.h>
#include <htslib/bgzf.h>
#include "bats_merge.h"
//----------------------------------------------------------------
using namespace std;
//----------------------------------------------------------------
#define INPUT_BEDPE_FILE    'i'
#define PON_BEDPE_FILES     'p'
#define POT_BEDPE_FILES     'P'
#define SAMPLE_NAMES        's'
#define MAX_FRAG_LEN        'l'
#define HELP                'h'
#define SHORT_OPTIONS       "i:p:P:s:l:h"
//----------------------------------------------------------------
enum Orientation{END_END=0,END_BEGIN=1,BEGIN_END=2,BEGIN_BEGIN=3};
//----------------------------------------------------------------
class Stats
{
private:
public:

    string score;
    uint32_t splitCount;
    uint32_t spanningCount;

    inline void Set(const string & score,uint32_t splitCount,uint32_t spanningCount)
    {
        this->score=score;
        this->splitCount=splitCount;
        this->spanningCount=spanningCount;
    }
};
//----------------------------------------------------------------
class Junction
{
private:
public:

    string line;

    Stats * stats;

    Orientation orientation;
    int32_t minRemainingFragLen;

    Junction(const char * line,size_t nSamples) : line(line)
    {
        stats=(Stats*)calloc(nSamples,sizeof(Stats));
    }
};
//----------------------------------------------------------------
struct option longOptions[] =
    {
        {"input-bedpe-file",required_argument,nullptr,INPUT_BEDPE_FILE},
        {"pon-bedpe-files",required_argument,nullptr,PON_BEDPE_FILES},
        {"pot-bedpe-files",required_argument,nullptr,POT_BEDPE_FILES},
        {"sample-names",required_argument,nullptr,SAMPLE_NAMES},
        {"max-frag-len",required_argument,nullptr,MAX_FRAG_LEN},
        {"help",no_argument,nullptr,HELP}
};
//----------------------------------------------------------------
inline void tokenize(char * line,const char * delimiter,vector<string> & tokens)
{
    tokens.clear(); for(char * token=strsep(&line,delimiter);token!=nullptr;token=strsep(&line,delimiter)) tokens.emplace_back(token);
}
//----------------------------------------------------------------
string sampleName(const string & filename)
{
    auto sampleName=filesystem::path(filename).stem(); for(;sampleName.has_extension();sampleName=sampleName.stem());
    return sampleName.string();
}
//----------------------------------------------------------------
int BATSMerge::Run(int argc,char * argv[])
{

    try
    {
        //----------------------------------------------------------------
        //Get input arguments
        //----------------------------------------------------------------

        bool showHelp=(argc==1);
        int option,optionIndex;

        string inputBedpeFilename;
        vector<string> ponBedpeFilenames;
        vector<string> potBedpeFilenames;
        vector<string> sampleNames;

        int32_t maxFragLen=500;

        while((option=getopt_long(argc,argv,SHORT_OPTIONS,longOptions,&optionIndex))>=0)
        {
            switch(option)
            {
            case INPUT_BEDPE_FILE: inputBedpeFilename=string(optarg); continue;
            case PON_BEDPE_FILES: tokenize(optarg,",",ponBedpeFilenames); continue;
            case POT_BEDPE_FILES: tokenize(optarg,",",potBedpeFilenames); continue;
            case SAMPLE_NAMES: tokenize(optarg,",",sampleNames); continue;
            case MAX_FRAG_LEN: maxFragLen=atoi(optarg); continue;
            case HELP: showHelp=true; continue;
            }
        }

        //----------------------------------------------------------------
        //Show help
        //----------------------------------------------------------------

        if(showHelp)
        {
            cerr << "BATS_merge [options] > new_junctions_file.bedpe"                                                                       << endl;
            cerr                                                                                                                            << endl;
            cerr << "-i --input-bedpe-file <text>   Single input bedpe file resulting from anomalous_junction_count (required)"             << endl;
            cerr << "-p --pon-bedpe-files <text>    One or more comma separated control/normal bedpe files (either or both pon or pot)"     << endl;
            cerr << "-P --pot-bedpe-files <text>    One or more comma separated tumor sample files (either or both pon or pot)"             << endl;
            cerr << "-s --sample-names <text>       Two or more comma separated sample names [tumor1,control1,...] (optional)"              << endl;
            cerr << "-l --max-frag-len <int>        Maximum fragment length (optional default = 500)"                                       << endl;
            cerr << "-h --help <void>               This help"                                                                              << endl;
            cerr                                                                                                                            << endl;

            return 0;
        }

        //----------------------------------------------------------------
        //Check input arguments
        //----------------------------------------------------------------

        if(inputBedpeFilename.empty()) throw runtime_error("Error: Please specify an input bedpe file");
        if(ponBedpeFilenames.empty() && potBedpeFilenames.empty()) throw runtime_error("Error: Please specify a panel of normals bedpe file(s) and or a panel of tumor bedpe file(s)");

        if(sampleNames.empty())
        {
            sampleNames.reserve(ponBedpeFilenames.size()+potBedpeFilenames.size());
            for(const auto & ponBedpeFilename : ponBedpeFilenames) sampleNames.emplace_back(string("pon_")+sampleName(ponBedpeFilename));
            for(const auto & potBedpeFilename : potBedpeFilenames) sampleNames.emplace_back(string("pot_")+sampleName(potBedpeFilename));
        }

        //----------------------------------------------------------------
        //Merge pot and pon file names
        //----------------------------------------------------------------

        ponBedpeFilenames.reserve(ponBedpeFilenames.size()+potBedpeFilenames.size());
        ponBedpeFilenames.insert(ponBedpeFilenames.end(),potBedpeFilenames.begin(),potBedpeFilenames.end());
        if(ponBedpeFilenames.size()!=sampleNames.size()) throw runtime_error("Error: Number and order of sample names and bedpe files must agree");

        for(size_t i=0;i<ponBedpeFilenames.size();)
        {
            if(ponBedpeFilenames[i]==inputBedpeFilename)
            {
                cerr << "Remove input sample from controls: " <<  ponBedpeFilenames[i] << endl;

                ponBedpeFilenames.erase(ponBedpeFilenames.begin()+i);
                sampleNames.erase(sampleNames.begin()+i);
                continue;
            }

            i++;
        }

        size_t nSamples=ponBedpeFilenames.size();

        //----------------------------------------------------------------
        //Read input file and construct a junctions structure to keep counts
        //----------------------------------------------------------------

        map<string,map<string,map<int32_t,multimap<int32_t,Junction>>>> junctions;

        ifstream inputBedpeFile(inputBedpeFilename);
        if(inputBedpeFile.good()==false) throw runtime_error(string("Error: Could not open input bedpe file: ")+inputBedpeFilename);

        #define MAX_LINE_LEN 65536
        kstring_t line; line.s=(char*)malloc(MAX_LINE_LEN);

        if(inputBedpeFile.getline(line.s,MAX_LINE_LEN).good()==false){ free(line.s); throw runtime_error(string("Error: Could not read header input bedpe file: ")+inputBedpeFilename);}
        if(strcmp(line.s,"#chrname1\tbegin1\tend1\tchrname2\tbegin2\tend2\tname\tscore\tstrand1\tstrand2\torientation\tscores\tsplitcount\tspanningcount\tremainder")!=0){ free(line.s); throw runtime_error(string("Error: Invalid header input bedpe file: ")+inputBedpeFilename);}

        while(inputBedpeFile.getline(line.s,MAX_LINE_LEN).good())
        {
            if(line.s[0]=='\0') continue;

            Junction junction(line.s,nSamples);

            char * pLine=line.s;
            char * pChrom1=strsep(&pLine,"\t");
            char * pAnchor1=strsep(&pLine,"\t");
            strsep(&pLine,"\t");
            char * pChrom2=strsep(&pLine,"\t");
            char * pAnchor2=strsep(&pLine,"\t");
            strsep(&pLine,"\t");
            strsep(&pLine,"\t");
            strsep(&pLine,"\t");
            strsep(&pLine,"\t");
            strsep(&pLine,"\t");
            char * pOrientation=strsep(&pLine,"\t");
            strsep(&pLine,"\t");
            strsep(&pLine,"\t");
            strsep(&pLine,"\t");
            char * pMinRemainingFragLen=strsep(&pLine,"\t");

            if(pMinRemainingFragLen==nullptr || pLine!=nullptr){ free(line.s); throw runtime_error(string("Error: Invalid number of columns in the input bedpe file: ")+inputBedpeFilename); }

            if(strcmp(pOrientation,"END_END")==0) {junction.orientation=END_END; }
            else if(strcmp(pOrientation,"END_BEGIN")==0) {junction.orientation=END_BEGIN; }
            else if(strcmp(pOrientation,"BEGIN_END")==0) {junction.orientation=BEGIN_END; }
            else if(strcmp(pOrientation,"BEGIN_BEGIN")==0) {junction.orientation=BEGIN_BEGIN; }
            else { free(line.s); throw runtime_error(string("Error: Invalid orientation in the input bedpe file: ")+inputBedpeFilename); }

            junction.minRemainingFragLen=atoi(pMinRemainingFragLen);

            junctions.try_emplace(pChrom1).first->second.try_emplace(pChrom2).first->second.try_emplace(atoi(pAnchor1)).first->second.emplace(atoi(pAnchor2),junction);
        }

        if(inputBedpeFile.eof()==false){ free(line.s); throw runtime_error(string("Error: Could not read input bedpe file: ")+inputBedpeFilename); }

        //----------------------------------------------------------------
        //Read pon files
        //----------------------------------------------------------------

        for(size_t i=0;i<nSamples;i++)
        {
            auto & filename=ponBedpeFilenames[i];

            BGZF * bedpeFile=bgzf_open(filename.c_str(),"r");
            if(bedpeFile==nullptr) throw runtime_error(string("Error: Could not open bedpe file: ")+filename);

            if(bgzf_getline(bedpeFile,'\n',&line)<0){ free(line.s); throw runtime_error(string("Error: Could not read header bedpe file: ")+filename); }
            if(strcmp(line.s,"#chrname1\tbegin1\tend1\tchrname2\tbegin2\tend2\tname\tscore\tstrand1\tstrand2\torientation\tscores\tsplitcount\tspanningcount\tremainder")!=0){ free(line.s); throw runtime_error(string("Error: Invalid header bedpe file: ")+filename); }

            int nBytesRead; while((nBytesRead=bgzf_getline(bedpeFile,'\n',&line))>=0)
            {
                if(line.s[0]=='\0') continue;

                char * pLine=line.s;
                char * pChrom1=strsep(&pLine,"\t");
                char * pAnchor1=strsep(&pLine,"\t");
                strsep(&pLine,"\t");
                char * pChrom2=strsep(&pLine,"\t");
                char * pAnchor2=strsep(&pLine,"\t");
                strsep(&pLine,"\t");
                strsep(&pLine,"\t");
                char * pScore=strsep(&pLine,"\t");
                strsep(&pLine,"\t");
                strsep(&pLine,"\t");
                char * pOrientation=strsep(&pLine,"\t");
                strsep(&pLine,"\t");
                char * pSplitCount=strsep(&pLine,"\t");
                char * pSpanningCount=strsep(&pLine,"\t");
                char * pMinRemainingFragLen=strsep(&pLine,"\t");

                if(pMinRemainingFragLen==nullptr || pLine!=nullptr){ free(line.s); throw runtime_error(string("Error: Invalid number of columns in the bedpe file: ")+filename); }

                auto itChrom1=junctions.find(pChrom1); if(itChrom1==junctions.end()) continue;
                auto itChrom2=itChrom1->second.find(pChrom2); if(itChrom2==itChrom1->second.end()) continue;

                int32_t anchor1=atoi(pAnchor1),anchor2=atoi(pAnchor2),anchor1End=anchor1+maxFragLen,anchor2End=anchor2+maxFragLen;

                string score(pScore);

                Orientation orientation; if(strcmp(pOrientation,"END_END")==0) {orientation=END_END; }
                else if(strcmp(pOrientation,"END_BEGIN")==0) {orientation=END_BEGIN; }
                else if(strcmp(pOrientation,"BEGIN_END")==0) {orientation=BEGIN_END; }
                else if(strcmp(pOrientation,"BEGIN_BEGIN")==0) {orientation=BEGIN_BEGIN; }
                else { throw runtime_error(string("Error: Invalid orientation in the input bedpe file: ")+inputBedpeFilename); }

                uint32_t splitCount=uint32_t(atoi(pSplitCount)),spanningCount=uint32_t(atoi(pSpanningCount));
                int32_t minRemainingFragLen=atoi(pMinRemainingFragLen);

                for(auto itAnchor1=itChrom2->second.lower_bound(anchor1-maxFragLen),itAnchor1End=itChrom2->second.end();itAnchor1!=itAnchor1End && itAnchor1->first<=anchor1End;itAnchor1++)
                {
                    for(auto itAnchor2=itAnchor1->second.lower_bound(anchor2-maxFragLen),itAnchor2End=itAnchor1->second.end();itAnchor2!=itAnchor2End && itAnchor2->first<=anchor2End;itAnchor2++)
                    {
                        auto & junction=itAnchor2->second;
                        if(junction.orientation!=orientation) continue;
                        auto & stats=junction.stats[i];

                        if(stats.splitCount!=0)
                        {
                            if(splitCount!=0)               //Both are split junctions
                            {
                                if(itAnchor1->first==anchor1 && itAnchor2->first==anchor2){ stats.Set(score,splitCount,spanningCount); goto NEXT; }
                                continue;
                            }

                            switch(junction.orientation)    //Input bedpe is split
                            {
                            case END_END:

                                if(itAnchor1->first>=anchor1 && itAnchor2->first>=anchor2 && (itAnchor1->first-anchor1) + (itAnchor2->first-anchor2)<=minRemainingFragLen){ stats.Set(score,splitCount,spanningCount); goto NEXT; }
                                continue;

                            case END_BEGIN:

                                if(itAnchor1->first>=anchor1 && itAnchor2->first<=anchor2 && (itAnchor1->first-anchor1) + (anchor2-itAnchor2->first)<=minRemainingFragLen){ stats.Set(score,splitCount,spanningCount); goto NEXT; }
                                continue;

                            case BEGIN_END:

                                if(itAnchor1->first<=anchor1 && itAnchor2->first>=anchor2 && (anchor1-itAnchor1->first) + (itAnchor2->first-anchor2)<=minRemainingFragLen){ stats.Set(score,splitCount,spanningCount); goto NEXT; }
                                continue;

                            case BEGIN_BEGIN:

                                if(itAnchor1->first<=anchor1 && itAnchor2->first<=anchor2 && (anchor1-itAnchor1->first) + (anchor2-itAnchor2->first)<=minRemainingFragLen){ stats.Set(score,splitCount,spanningCount); goto NEXT; }
                                continue;

                            default: __builtin_unreachable();
                            }
                        }

                        if(splitCount!=0)                   //Panel bedpe is split
                        {
                            switch(junction.orientation)
                            {
                            case END_END:

                                if(itAnchor1->first<=anchor1 && itAnchor2->first<=anchor2 && (anchor1-itAnchor1->first) + (anchor2-itAnchor2->first)<=junction.minRemainingFragLen) stats.Set(score,splitCount,spanningCount);
                                continue;

                            case END_BEGIN:

                                if(itAnchor1->first<=anchor1 && itAnchor2->first>=anchor2 && (anchor1-itAnchor1->first) + (itAnchor2->first-anchor2)<=junction.minRemainingFragLen) stats.Set(score,splitCount,spanningCount);
                                continue;

                            case BEGIN_END:

                                if(itAnchor1->first>=anchor1 && itAnchor2->first<=anchor2 && (itAnchor1->first-anchor1) + (anchor2-itAnchor2->first)<=junction.minRemainingFragLen) stats.Set(score,splitCount,spanningCount);
                                continue;

                            case BEGIN_BEGIN:

                                if(itAnchor1->first>=anchor1 && itAnchor2->first>=anchor2 && (itAnchor1->first-anchor1) + (itAnchor2->first-anchor2)<=junction.minRemainingFragLen) stats.Set(score,splitCount,spanningCount);
                                continue;

                            default: __builtin_unreachable();
                            }
                        }

                        switch(junction.orientation)        //Both are spanning
                        {
                        case END_END:
                        {
                            const int32_t maxAnchor1=max(itAnchor1->first,anchor1),maxAnchor2=max(itAnchor2->first,anchor2);
                            if((maxAnchor1-itAnchor1->first)+(maxAnchor2-itAnchor2->first)<=junction.minRemainingFragLen && (maxAnchor1-anchor1)+(maxAnchor2-anchor2)<=minRemainingFragLen) stats.Set(score,splitCount,spanningCount);
                            continue;
                        }
                        case END_BEGIN:
                        {
                            const int32_t maxAnchor1=max(itAnchor1->first,anchor1),minAnchor2=min(itAnchor2->first,anchor2);
                            if((maxAnchor1-itAnchor1->first)+(itAnchor2->first-minAnchor2)<=junction.minRemainingFragLen && (maxAnchor1-anchor1)+(anchor2-minAnchor2)<=minRemainingFragLen) stats.Set(score,splitCount,spanningCount);
                            continue;
                        }
                        case BEGIN_END:
                        {
                            const int32_t minAnchor1=min(itAnchor1->first,anchor1),maxAnchor2=max(itAnchor2->first,anchor2);
                            if((itAnchor1->first-minAnchor1)+(maxAnchor2-itAnchor2->first)<=junction.minRemainingFragLen && (anchor1-minAnchor1)+(maxAnchor2-anchor2)<=minRemainingFragLen) stats.Set(score,splitCount,spanningCount);
                            continue;
                        }
                        case BEGIN_BEGIN:
                        {
                            const int32_t minAnchor1=min(itAnchor1->first,anchor1),minAnchor2=min(itAnchor2->first,anchor2);
                            if((itAnchor1->first-minAnchor1)+(itAnchor2->first-minAnchor2)<=junction.minRemainingFragLen && (anchor1-minAnchor1)+(anchor2-minAnchor2)<=minRemainingFragLen) stats.Set(score,splitCount,spanningCount);
                            continue;
                        }
                        default: __builtin_unreachable();
                        }
                    }
                }
            NEXT:;
            }

            bgzf_close(bedpeFile);
            if(nBytesRead!=-1)throw runtime_error(string("Error: Could not read bedpe file: ")+filename);
        }

        free(line.s);

        //----------------------------------------------------------------
        //Write results
        //----------------------------------------------------------------

        cout << fixed << setprecision(3) << "#chrname1\tanchor1\tend1\tchrname2\tanchor2\tend2\tname\tscore\tstrand1\tstrand2\torientation\tscores\tsplit\tspan\tremainder";
        for(size_t i=0;i<nSamples;i++) cout << '\t' << string("score_")+sampleNames[i];
        for(size_t i=0;i<nSamples;i++) cout << '\t' << string("split_")+sampleNames[i];
        for(size_t i=0;i<nSamples;i++) cout << '\t' << string("span_")+sampleNames[i];
        cout << '\n';

        for(auto & chrom1 : junctions)
        {
            for(auto & chrom2 : chrom1.second)
            {
                for(auto & anchor1 : chrom2.second)
                {
                    for(auto & anchor2 : anchor1.second)
                    {
                        auto & junction=anchor2.second;

                        cout << junction.line;
                        for(size_t i=0;i<nSamples;i++) cout << '\t' << junction.stats[i].score;
                        for(size_t i=0;i<nSamples;i++) cout << '\t' << junction.stats[i].splitCount;
                        for(size_t i=0;i<nSamples;i++) cout << '\t' << junction.stats[i].spanningCount;
                        cout << '\n';

                        free(junction.stats);
                    }
                }
            }
        }

        cout << flush;

        //----------------------------------------------------------------
        //Done
        //----------------------------------------------------------------

        return 0;
    }
    catch(const runtime_error & error)
    {
        return 1;
    }
}
//----------------------------------------------------------------