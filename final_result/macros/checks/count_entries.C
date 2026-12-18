#ifndef _COUNT_ENTRIES_C_
#define _COUNT_ENTRIES_C_

// Number of events in the DSTs of a list (one file per line): entries of the DST tree "T", summed.
// Prints "INPUT <n>". The condor wrappers compare it with the number of events Fun4All read, so a
// job that stopped early on a truncated or unreadable file cannot pass as complete.
// Returns 1 (and prints no INPUT line) if a file cannot be opened or has no tree.

#include <TFile.h>
#include <TTree.h>

#include <fstream>
#include <iostream>
#include <string>

int count_entries( const std::string & list = "in.list" )
{
    std::ifstream in( list );
    std::string name;
    Long64_t total = 0;
    int nfiles = 0;
    while ( in >> name )
    {
        auto * f = TFile::Open( name.c_str() );
        if ( !f || f -> IsZombie() )
        {
            std::cout << "count_entries: cannot open " << name << std::endl;
            return 1;
        }
        auto * tree = dynamic_cast< TTree * >( f -> Get( "T" ) );
        if ( !tree )
        {
            std::cout << "count_entries: no tree T in " << name << std::endl;
            return 1;
        }
        total += tree -> GetEntries();
        ++nfiles;
        f -> Close();
    }
    if ( nfiles == 0 )
    {
        std::cout << "count_entries: no files in " << list << std::endl;
        return 1;
    }
    std::cout << "INPUT " << total << std::endl;
    return 0;
}

#endif
