#ifndef _PPG04SYNCCOPYV1_H_
#define _PPG04SYNCCOPYV1_H_

/*!
 * \file PPG04SyncCopyv1.h
 * \brief Copies the Sync object of the data event onto the Sync object of the embedding job.
 *
 * In the waveform embedding the data are read into their own top node and SyncReco fills the Sync object
 * of the output with the simulation run number and the job's event counter. A later job that reads the
 * embedded DST next to a DST of the same data events can only be synchronised if run, event and segment
 * number of the two agree, so the Sync object of the data is copied over as it is (CopyIODataNodes of
 * ana.589 leaves it untouched). An event without either object is a fatal error. Register it after
 * SyncReco.
 * \author Tanner Mengel <tmengel@bnl.gov>
 * \date 2026-12-18
 */

#include <fun4all/SubsysReco.h>

#include <string>

class PHCompositeNode;

class PPG04SyncCopyv1 : public SubsysReco
{
 public:
    explicit PPG04SyncCopyv1( const std::string & name = "PPG04SyncCopyv1" );
    ~PPG04SyncCopyv1() override = default;

    int process_event( PHCompositeNode * topNode ) override;

    void set_data_topnode( const std::string & name ) { m_data_topnode = name; }

 private:
    std::string m_data_topnode { "TOPData" };
};

#endif
