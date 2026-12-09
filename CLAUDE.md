# Repository conventions

## Language

- **Write all new code, comments and documentation in English.** This applies to new files and also to new code added to an existing file.
- **Do not translate existing code, comments or documentation.** The history of these repositories is largely German. Rewriting it produces large, noisy diffs that bury the actual change and make `git blame` useless. Leave existing German text untouched, even while editing the code around it.
- **Write commit messages in English.** Keep the subject prefix in square brackets that the history already uses, for example: `[SerRob] Fix plot for vector-valued mode setting`.

This convention was introduced on 2026-08-15. Everything committed before that date is German by default; that is expected and must not be "fixed".

## Generated functions: the mex file can be older than its source

`parroblib_update_template_functions` decides whether to regenerate and recompile from the `'version', N` literal that `robotics/kinematics/pkm_*.m.template` carries and that the generated function reports back in `Stats.version`. It deliberately does **not** compare file dates. Recompiling is expensive and would be triggered constantly, since regenerating an m-file bumps its mtime even when the content is unchanged.
`matlabfcn2mex` does compare the dates, but the updater only calls it once it has already decided to recompile, so that check is not reached in normal operation.

The consequence matters while a template is being developed: the version number is usually bumped once at the start, and every further edit within that version is invisible to the updater. If a mex file was compiled in between, the binary in `sym_<EEFG>/<Name>/tpl/` keeps computing the *old* algorithm while the m-file next to it already holds the new one — both labelled with the same version. This is a known and accepted trade-off, not a defect to fix; after changing a template and testing it, replace the affected mex files yourself.

Symptom: a test fails on an assertion whose numbers the current m-file cannot produce, and the same test passes with `use_mex_functions = false`. Confirm it by comparing the timestamps before suspecting the algorithm:

    ls -l --time-style=full-iso sym_2T1R/P3RRR1/tpl/P3RRR1_invkin_traj*.*

Seen in August 2026 on `P3RRR1_invkin_traj`: m-file 10:19, mex 08:40 of the same day, both at `'version', 13`. It cost a full test suite run and a day of bisecting commits that turned out to be innocent.

Rebuilding one function:

    parroblib_addtopath({'P3RRR1G1P1A1'}); % puts the tpl folder on the path
    matlabfcn2mex({'P3RRR1_invkin_traj'});

The first line is load-bearing. Without it `matlabfcn2mex` reports "m-Datei nicht gefunden", leaves the old binary in place and still returns, so the test repeats with the stale mex and the run looks unchanged.

## The library repairs a stale generated function by itself, in three steps

`parroblib_update_template_functions` does not only compare the `'version', N` literal. It also *calls* each generated function once (a dummy trajectory for `invkin_traj`, `fkine_coll2` against the class method) and treats any error as a reason to rebuild. The retry loop then escalates:

| attempt | what it does |
|---|---|
| 1 | call the function; on error recompile the mex from the generated m-file |
| 2 | still failing: regenerate the m-files from the templates (`serroblib_create_template_functions`, `parroblib_create_template_functions`), then recompile |
| 3 | still failing: `matlabfcn2mex` once more with the full report, then `error('Auch beim dritten Versuch kein Erfolg')` |

So a wrong binary does heal on its own, and a test failure that disappears on the second run of the same script is not flaky -- it is this repair. What it costs is visible in the log and is substantial: on 2026-11-24 for `P2PP1`, 331 s for the recompile of attempt 1, then `Vorlagen-Funktionen für P2PP1G1P1 erstellt (51/51)` and 404.7 s for attempt 2, before `Datei P2PP1_invkin3_mex.mexa64 wurde korrigiert`.

Two consequences:

- **It writes into the shared library.** The regenerated `P2PP1_constr3grad_rq.m`, `P2PP1_invkin3.m` and the new mex appear in this repo's working tree as modifications nobody made by hand. Check `git status` here after a long synthesis run, and expect another session's run to produce the same files.
- **A diagnosis must look for the repair before blaming the algorithm.** Grep the log for `Kompiliere:`, `Vorlagen-Funktionen für ... erstellt` and `wurde korrigiert`: those lines say that the first result came from code that no longer exists.

## The 75 remaining `?` joint groups are not worth another cluster round

`sym_3T3R_list.csv` carried 469 rows whose `Gelenkgruppen` column was `?` (the parallelity of the leg joints was never determined). A cluster campaign in November 2026 filled 394 of them; the remaining 75 were attempted and failed, and attempting them again costs days of cluster time for nothing.

**Why they fail.** Determining the joint groups runs a full dimensional synthesis per PKM, and for these the trajectory IK does not converge: every one of the 75 IK configurations stops at the same 19 % of the trajectory, one fitness evaluation costs about 22 s, and the PSO works through its generations until the job either ends after 8 to 9 h with `Für PKM ... konnte in der Maßsynthese keine funktionierende Lösung gefunden werden. Der Rang der Jacobi konnte gar nicht erst geprüft werden` or is killed by the 12:30 h wall clock. Nothing is written either way, because `parroblib_add_robots_symact.m:1669` keeps the better existing entry. **More walltime does not help**: the limit is `12 + N*0.5/min(N,12)` hours at `parroblib_add_robots_symact.m:1189`, which is 12:30 h for every job of twelve leg chains or fewer, and the jobs that did finish inside it finished with no solution.

**Only three of the 75 rows actually matter**, and that is the first thing to check before spending any time here. Of the 88 actuations of these rows, 3 carry platform rank loss 0, 27 carry 3, 15 carry 4 and 43 carry 5, and `parroblib_filter_robots.m:67` keeps only `Rankloss_Platform <= max_rankdeficit` (default 0). The three the pipeline treats as valid PKM are `P6RRRPRR9V3G5P4A1`, `P6RRRPRR9V4G5P1A1` and `P6RRRRRR5V2G5P1A4`. For the rest the joint group is cosmetic as long as their rank loss stands -- with the caveat in the next paragraph. The joined table of all 75 rows with status, actuation and rank loss is `open_rows_75.csv` in the round-3 archive.

Open, and not answered by a rerun (ticket **#15016**): 64 of the rows carry status 0 with `Anzahl_Akt = 0` in `synthesis_result_lists`, so the kinematics passed a rank check at some earlier point while the pipeline of today cannot even solve their trajectory IK. That matters because a re-check is not a formality: the same campaign lowered the rank loss of 156 actuations of 31 kinematics and raised it for none, so those values had been pessimistic for years. The rank loss of these rows was never re-checked, because the synthesis that would re-check it does not run. Whether the cause is a difference in the synthesis settings of that earlier run or a regression in the trajectory IK is unexamined.

Eight of the 75 are the rows of `S6RRRPRR6V2`, one per coupling from G2P1 through G6P4, and they are a separate case: `synthesis_result_lists/3T3R_var.csv` gives them **status 8, Kugelgelenk-Isomorphismus**, with 0 valid actuations and all their actuations at rank loss 3. They never reached a job at all -- the submission answers `Für FG 3T3R und <GP> gibt es keine PKM` -- and they are excluded on purpose, so filling their joint group has no value unless the isomorphism classification itself is revisited.

The campaign is archived under the test-log root in `20261127_2100_structgeomsynth_cluster_jointgroups`, `20261129_1050_structgeomsynth_cluster_jointgroups_final` and `20261130_0900_structgeomsynth_cluster_jointgroups_round3`, with the job ids and the two failures that cost the first round its results: parallel calls writing the same library cache, and the walltime above.
