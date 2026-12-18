#!/usr/bin/env bash
# Environment of the PPG-04 final analysis: release ana.589, calibration tag calo004.
# Two local install areas are chained on top of the release:
#   install/ana.589_rho6  frozen copy of the PPG-14 install (rho candidate 6 jetbackground/jetbase, event
#                         selection modules mbskim, rhocalsel, myana) and its HIJetReco.C; see install/ORIGIN.txt
#   install/ppg04         this project's own code (src/ppg04tree); PPG04_INSTALL selects another build of it
# Source it: source setup.sh

PPG04_ANA="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export PPG04_ANA
export PPG04_RELEASE=ana.589
export PPG04_CDBTAG=calo004
export PPG04_STORE="${PPG04_STORE:-/sphenix/tg/tg01/jets/tmengel/ppg04}"

source /opt/sphenix/core/bin/sphenix_setup.sh -n ${PPG04_RELEASE}

export PPG04_RHO_INSTALL="${PPG04_ANA}/install/ana.589_rho6"
export INSTALLDIR="${PPG04_INSTALL:-${PPG04_ANA}/install/ppg04}"
source "${OPT_SPHENIX}/bin/setup_local.sh" "${PPG04_RHO_INSTALL}" "${INSTALLDIR}" > /dev/null

export ROOT_INCLUDE_PATH="${PPG04_ANA}/macros/fun4all/common:${PPG04_RHO_INSTALL}/macros:${ROOT_INCLUDE_PATH}"
