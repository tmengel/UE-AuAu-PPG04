#!/usr/bin/env bash
# Submit the showerkappa_v001 campaign: Au+Au 150 jobs x 2 files ( about 60k events, 40 % with |z| < 10 cm ),
# O+O 80 jobs x 2 files ( about 160k events ). Output /sphenix/tg/tg01/jets/tmengel/ppg04/showerkappa_v001/{auau,oo}/.
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "${script_dir}/../.."
OUT=/sphenix/tg/tg01/jets/tmengel/ppg04/showerkappa_v001
mkdir -p "${OUT}" condor/logs/showerkappa_auau condor/logs/showerkappa_oo
condor_submit condor/showerkappa/showerkappa.job njobs=150 species=auau outdir="${OUT}" nfiles=2 first=1000 tag=showerkappa_auau
condor_submit condor/showerkappa/showerkappa.job njobs=80 species=oo outdir="${OUT}" nfiles=2 first=1000 tag=showerkappa_oo
