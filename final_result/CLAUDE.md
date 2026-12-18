# ppg04-ceo

Stable context for this project. Current state is in `STATUS.md` (imported
below); history is in `LOG.md` (read it only when you need it). Global
standards come from the user-level `CLAUDE.md`.

## Goal
<!-- One to three sentences: the physics question and the deliverable. -->

## Data and simulation
<!-- Run lists, production tags, DST types, triggers, MC samples, file-list
     locations. -->

## Layout
<!-- Only what is not obvious from `ls`: where the modules, macros, condor
     files, outputs and final plots live. -->

## Build and run
<!-- Environment setup, build commands, a quick test that runs in under a
     minute, and how the full pass is run (condor). -->

## Standing decisions
<!-- Conventions that do not change from week to week: jet algorithm and R,
     UE subtraction, centrality and pT binning, cuts, plot labels, and any
     deviation from the global standards with its reason. Date each one. -->

## Where things live
<!-- Overleaf note (project name), slide decks (OneDrive folder), Indico
     category of the group meeting, output areas on GPFS, the GitHub repo. -->

## Working agreement
1. Start from `STATUS.md` and `git log --oneline -10`.
2. Finish a task with `/checkpoint`: it rewrites `STATUS.md`, appends to
   `LOG.md` and commits. Push only after the user has agreed.
3. A decision that will still hold next month goes under "Standing decisions"
   here. Everything else goes in `STATUS.md`.
4. If something needs the user's decision, put it under "Open questions" in
   `STATUS.md` and say so plainly instead of guessing.

@STATUS.md
