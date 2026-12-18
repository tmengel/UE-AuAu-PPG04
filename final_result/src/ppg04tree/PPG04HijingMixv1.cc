#include "PPG04HijingMixv1.h"

#include <calobase/TowerInfo.h>
#include <calobase/TowerInfoContainer.h>

#include <fun4all/Fun4AllReturnCodes.h>

#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>

#include <iostream>

PPG04HijingMixv1::PPG04HijingMixv1( const std::string & name )
    : SubsysReco( name )
{
}

int PPG04HijingMixv1::process_event( PHCompositeNode * topNode )
{
    const std::array< std::string, k_nlayers > layers { "CEMC", "HCALIN", "HCALOUT" };
    for ( int L = 0; L < k_nlayers; ++L )
    {
        const std::string all_name = m_tower_prefix + "_" + layers[ L ];
        const std::string hij_name = m_hijing_prefix + "_" + layers[ L ];
        auto * all = findNode::getClass< TowerInfoContainer >( topNode, all_name );
        auto * hij = findNode::getClass< TowerInfoContainer >( topNode, hij_name );
        if ( !all || !hij || all -> size() != hij -> size() )
        {
            std::cout << "PPG04HijingMixv1::process_event - " << all_name << " or " << hij_name << " missing or of different size. Abort." << std::endl;
            return Fun4AllReturnCodes::ABORTRUN;
        }
        // size() counts the entries of the TClonesArray on every call: take it once
        const unsigned int nchannels = all -> size();
        for ( unsigned int ch = 0; ch < nchannels; ++ch )
        {
            auto * tower = all -> get_tower_at_channel( ch );
            auto * tower_hij = hij -> get_tower_at_channel( ch );
            if ( !tower -> get_isGood() || !tower_hij -> get_isGood() )
            {
                continue;
            }
            const float e_hij = tower_hij -> get_energy();
            const float e_sig = tower -> get_energy() - e_hij;
            tower -> set_energy( m_signal_weight * e_sig + m_scale[ L ] * e_hij );
            tower_hij -> set_energy( m_scale[ L ] * e_hij );
        }
    }
    return Fun4AllReturnCodes::EVENT_OK;
}
