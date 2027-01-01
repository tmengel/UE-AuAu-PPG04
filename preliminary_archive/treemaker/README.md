# treemaker: code that made the preliminary trees

Copies, taken 2027-01-01 from the top level of this repository. Nothing here was built or run for the archive. The
trees themselves are in `../trees/` (hard links); what changed in the CDB and the production since they were made is in
`../CHANGES_SINCE_PRELIM.md`.

## Contents

| Path here | Copied from | Git state |
|---|---|---|
| `src/eventselector/` | `src/eventselector/` | last commit `937d989` (2025-01-29) |
| `src/ppg04base/` (PPG04AnaWriter, CaloSpy, CaloTowerManip) | `src/ppg04base/` | `12e88a7` (2026-05-14) |
| `src/underlyingevent/` | `src/underlyingevent/` | `12e88a7` |
| `macros/` (Fun4All_PPG04*.C, PPG04.C, PPG04_Calo_Calib.C) | `macros/` | `12e88a7` |
| `macros/2024/` (Fun4All_PPG04_2024*.C, Calo_Fitting.C, Calo_Calib.C, DST lists) | `macros/2024/` | `12e88a7`; the `*.list` files are git-ignored (copied from disk) |
| `scripts/` | `scripts/` | `157ffba` (2025-02-07) |
| `filelists/`, `filelists/ignored_lists.tar.gz` | `filelists/` | `12e88a7`; the tar holds the git-ignored lists |
| `source_ppg04.sh`, `change_anabuild.sh` | top level | tracked |
| `condor/` | `condor/` | **never tracked by git**: file dates are the only record |
| `GIT_HISTORY.txt` | `git log` of `src macros scripts filelists` | |

Only tracked source files were copied from `src/` (no `build/`, no autotools products). Install used by the jobs:
`/sphenix/user/tmengel/UE-AuAu-PPG04/install`, release ana.460 (`source_ppg04.sh`).

`12e88a7` is a bulk commit made a year after the production. The recorded state nearest the data trees
(`feb10_basic.root`, 2025-02-10 19:03) is `3c2ad5c` (2025-02-10 11:15); nearest the embedding trees
(`rootfiles/FINAL_EMBED`, 2025-04-03) is `eb660bf` (2025-03-17). To see the code as it was then:
`git show 3c2ad5c:macros/2024/Fun4All_PPG04_2024.C`. The working copy between those commits and the tree dates is not
recorded.

## Which files made which tree

| Tree | Macro | Condor |
|---|---|---|
| `feb7_basic`, `feb10_basic`, `feb10_random` (Au+Au run 54912, 1000 jobs, merged) | `macros/2024/Fun4All_PPG04_2024.C` (+ `Calo_Fitting.C`, `Calo_Calib.C`, `PPG04.C`) | `condor/jobfiles/data-job.sub`, `condor/scripts/runPPG04_2024.sh`, `condor/args/data-job-args.list`, `condor/submitJobs.sh`; merge `condor/MergeOutput.sh`, `filemerger.job`, `merger_args.list` |
| `feb7_embed` | same macro, embed input type | `condor/scripts/runPPG04_Embed.sh` |
| `embed_jet10`, `embed_jet30` (`rootfiles/FINAL_EMBED`) | `macros/Fun4All_PPG04_Embedded.C` | `condor/embedded/embed-job.sub`, `condor/embedded/scripts/runEmbed.sh`, `condor/embedded/args/jet-embed-args.list` |
| embedded DSTs (input of the row above) | `macros/Fun4All_PPG04_2024Prod.C`, `Fun4All_PPG04_Prod.C` | `condor/production/` |

"basic" / "random" is the `calomanip` argument of the job (random = tower eta-phi positions randomized by
`CaloTowerManip`). The assignment of macros to trees is read from the scripts and file dates, not from a job log.

## Left out (logs and outputs)

`condor/logs`, `condor/embedded/logs` (255 M), `condor/embedded/rootfiles` (667 M), `condor/EMBEDDED_DST_OUT` (98 G,
the embedded DSTs), `condor/rootfiles` (998 M, unmerged job outputs), `condor/production/{debugcopy (1.6 G), dsts,
prodlogs}`, `condor/embedded_rootfiles`, `install/`, all build directories.
