#ifndef _PPG04HIJINGMIXV1_H_
#define _PPG04HIJINGMIXV1_H_

/*!
 * \file PPG04HijingMixv1.h
 * \brief Rebuilds the towers of an embedded simulation DST from its two parts, in place.
 *
 * The PYTHIA-in-HIJING DSTs hold the towers of the embedded event (<prefix>_<layer>) and of the HIJING
 * event alone with the same noise (<hijing prefix>_<layer>). Per tower
 *     E = signal_weight x ( E_embedded - E_hijing ) + scale_layer x E_hijing
 * is written back to <prefix>_<layer>, and scale_layer x E_hijing to <hijing prefix>_<layer>, so that the
 * difference of the two containers stays the PYTHIA part. signal_weight = 0 gives the minimum-bias HIJING
 * event, scale_layer != 1 a HIJING event scaled per layer. Towers that are not good are left as they are.
 * \author Tanner Mengel <tmengel@bnl.gov>
 * \date 2026-12-18
 */

#include <fun4all/SubsysReco.h>

#include <array>
#include <string>

class PHCompositeNode;

class PPG04HijingMixv1 : public SubsysReco
{
 public:
    explicit PPG04HijingMixv1( const std::string & name = "PPG04HijingMixv1" );
    ~PPG04HijingMixv1() override = default;

    int process_event( PHCompositeNode * topNode ) override;

    void set_tower_prefix( const std::string & prefix ) { m_tower_prefix = prefix; }
    void set_hijing_prefix( const std::string & prefix ) { m_hijing_prefix = prefix; }
    void set_signal_weight( const float weight ) { m_signal_weight = weight; }
    void set_hijing_scales( const float cemc, const float hcalin, const float hcalout ) { m_scale = { cemc, hcalin, hcalout }; }

 private:
    static constexpr int k_nlayers { 3 };

    std::string m_tower_prefix { "TOWERINFO_CALIB" };
    std::string m_hijing_prefix { "TOWERINFO_CALIB_HIJ" };
    float m_signal_weight { 1.0 };
    std::array< float, k_nlayers > m_scale { 1.0, 1.0, 1.0 };
};

#endif
