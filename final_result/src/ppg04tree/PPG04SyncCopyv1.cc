#include "PPG04SyncCopyv1.h"

#include <ffaobjects/SyncDefs.h>
#include <ffaobjects/SyncObject.h>

#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/Fun4AllServer.h>

#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>
#include <phool/phool.h>

#include <iostream>

PPG04SyncCopyv1::PPG04SyncCopyv1( const std::string & name )
    : SubsysReco( name )
{
}

int PPG04SyncCopyv1::process_event( PHCompositeNode * topNode )
{
    auto * data_top = Fun4AllServer::instance() -> topNode( m_data_topnode );
    auto * from = data_top ? findNode::getClass< SyncObject >( data_top, syncdefs::SYNCNODENAME ) : nullptr;
    auto * to = findNode::getClass< SyncObject >( topNode, syncdefs::SYNCNODENAME );
    if ( !from || !to )
    {
        std::cout << PHWHERE << " PPG04SyncCopyv1::process_event - no Sync object on " << m_data_topnode
                  << " or on the output top node. Abort." << std::endl;
        return Fun4AllReturnCodes::ABORTRUN;
    }
    *to = *from;
    if ( Verbosity() > 1 )
    {
        to -> identify();
    }
    return Fun4AllReturnCodes::EVENT_OK;
}
