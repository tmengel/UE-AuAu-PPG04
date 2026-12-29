#!/usr/bin/env bash
# Submit the truthkappa_v002 campaign: Au+Au 180 jobs x 2 files ( about 72k events ), O+O 40 jobs x 5 files
# ( about 40k events ). Output /sphenix/tg/tg01/jets/tmengel/ppg04/truthkappa_v002/{auau,oo}/.
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "${script_dir}/../.."
OUT=/sphenix/tg/tg01/jets/tmengel/ppg04/truthkappa_v002
mkdir -p "${OUT}" condor/logs/truthkappa2_auau condor/logs/truthkappa2_oo
condor_submit condor/truthkappa_v2/truthkappa_v2.job njobs=180 species=auau outdir="${OUT}" nfiles=2 first=1000 tag=truthkappa2_auau
condor_submit condor/truthkappa_v2/truthkappa_v2.job njobs=40 species=oo outdir="${OUT}" nfiles=5 first=1000 tag=truthkappa2_oo
