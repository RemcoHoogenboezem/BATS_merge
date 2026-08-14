//----------------------------------------------------------------
// Name        : main.cpp
// Author      : Remco Hoogenboezem
// Version     :
// Copyright   :
// Description :
//----------------------------------------------------------------
#include <cstring>
#include "bats_merge.h"
//----------------------------------------------------------------
int main(void)
{
    char command[]="BATS_merge --input-bedpe-file /home/remco/Desktop/test_BATS_merge/13144_junctions.bedpe --pon-bedpe-files /home/remco/Desktop/test_BATS_merge/12732_junctions.bedpe,/home/remco/Desktop/test_BATS_merge/13032_junctions.bedpe,/home/remco/Desktop/test_BATS_merge/13142_junctions.bedpe,/home/remco/Desktop/test_BATS_merge/13143_junctions.bedpe,/home/remco/Desktop/test_BATS_merge/13144_junctions.bedpe --max-frag-len 800";
    char * pCommand=command; int argc=0; char * argv[32]; for(auto pToken=strsep(&pCommand," ");pToken!=nullptr;pToken=strsep(&pCommand," ")) argv[argc++]=pToken;

    return BATSMerge::Run(argc,argv);
}
//----------------------------------------------------------------
