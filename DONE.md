# Done

Finished work, newest last. Items arrive from `TODO.md` unchanged.

## The auditme checker reports unaccepted hits and no hook enforces it

The code does not pass the shared auditme checker, and nothing runs the checker
on commit, push or in CI, so hits accumulate unseen and each new checker rule
surfaces as a batch. The findings below are one piece of work: a pre-push hook
fails on any unaccepted hit, so the hooks can be adopted only once every hit is
fixed or accepted.

Fix direction: fix or accept every unaccepted hit, as the first finding below
describes (a hit the rule gets wrong is accepted with
`# auditme: accept[<rule>] <reason>` and raised in the auditme skill's
`requests.md`); then adopt the shared guards with `/project-setup` - the
auditme pre-push hook, the CI gate and its deploy key - so a new hit fails at
push. Re-run the checker with `python3 ~/.claude/skills/auditme/checks/audit.py .`
until it reports no unaccepted hit.

Spec: `agents/specs/auditme-clean/spec.md` (approved 2026-10-31); tasks: `agents/tasks/auditme-clean/tasks-1.md`.

### The auditme checker's 2026-10-31 rules report hits here

Found on 2026-10-31 by running the shared auditme checker at agents `108559d`
on this repository at `394c45fb`. Two checker changes shipped that day (agents
`c437b07`) report hits here:

- `mutable-module-level-exported` now counts the builtin constructor calls
  `list(...)`, `dict(...)` and `set(...)` as their literals:
  - `src/audit/rlib.py:46` `METAFOR_FUNCTIONS`, a `set(...)` read by one other
    file
- the new `raises-section-drift` rule (A4) compares each `Raises:` section with
  the domain errors reaching the caller: 100 hits in 81
  functions; all but two are names a section omits. Sampled hits are real:
  `fsn` (`src/metafopy/bias/fsn.py:159`) calls `check_class` with no `try` and
  omits its `ArgumentError`. List them with the re-run command below.

Cause: the checker gained the rules; the code predates them.

Fix direction: fix or accept each hit - wrap an exported constructor call in
`tuple(...)`, `frozenset(...)` or `types.MappingProxyType(...)`, and correct each
`Raises:` section from the body. A hit the rule gets wrong is accepted with
`# auditme: accept[<rule>] <reason>` on its `def` or assignment line, and the
pattern raised as a request in the auditme skill's `requests.md`.
Re-run with `pre-commit run auditme-all --hook-stage manual --all-files` once
the hooks are adopted, or `python3 ~/.claude/skills/auditme/checks/audit.py .`.

### Older checker rules also report unaccepted hits

Found on 2026-10-31 by `/todo-review`, running the checker at agents `108559d`
on this repository at `9d02a0a`. Besides the hits of the finding above, it
reported 615 unaccepted hits under 24 older rules, most of them
`literal-duplication` (281), `typing-deprecated-alias` (80),
`paired-sibling-helpers` (64), `non-alphabetical-literal` (42),
`non-alphabetical-dict-keys` (26) and `missing-raises-section` (25). They
include seven more `mutable-module-level-exported` hits on literals, such as
`STEPS` (`src/audit/steps.py:180`) and `SETTINGS`
(`src/metafopy/printing.py:99`), and seven `silent-broad-except` hits in
`src/audit/`. List them with the checker command in the Fix direction.

### No auditme hook or CI gate is installed

Found on 2026-10-31 by `/todo-review`. `.pre-commit-config.yaml` holds only
the ruff hooks: no auditme `pre-push` hook and no CI job runs the checker,
although the first finding above re-runs it "once the hooks are adopted" and
`agents/lessons.md` says to check auditme hits before opening a PR. The shared
git conventions ask for the project's whole-tree checks as a `pre-push` hook
and in CI.

Done: 2026-11-01 - agents/specs/auditme-clean/spec.md, agents/tasks/auditme-clean/tasks-1.md.

## Windows CI fails `test_import_metafopy_does_not_load_altair`

Found on 2026-11-01 in CI run 41299245958 on `c00e511`: lint, Ubuntu and
macOS passed, and Windows failed this one test with `assert 1 == 0`. It also
failed on Windows alone on `fe07de6`, so every push to `main` has shown red
since then. The log shows the child process dying in `import _overlapped`
with `OSError: [WinError 10106] The requested service provider could not be
loaded or initialized`.

Cause: the test in `src/tests/test_interactive.py` runs the child with
`env={'PYTHONPATH': ':'.join(sys.path)}`, which replaces the whole
environment. Without `SYSTEMROOT`, Winsock cannot start on Windows, so
asyncio's `_overlapped` fails to load. The `PYTHONPATH` it passes has no
effect anyway: `-I` makes the child ignore every `PYTHON*` variable, and it
finds metafopy through the virtual environment's install. The `':'` join
would also split Windows paths at their drive letters.

Fix direction: drop the `env` argument so the child inherits the parent's
environment, and keep `-I`. Check it on the Windows CI job.

Done: 2026-11-01 - `src/tests/test_interactive.py` runs the child without `env`, so it inherits `SYSTEMROOT` (`0687fd5`); every job of CI run 41309320319 on that commit passed, Windows included.

## The metafor audit cannot start R on macOS 27.2

Found on 2026-11-01 by the first run of `bin/metafor-audit.sh` on this machine
(macOS 27.2, R 4.6.2, run `.audit/runs/20261101-204233`): `check-r` and
`universe` passed, then `matrix` stopped with `subprocess.SubprocessError:
Exception occurred in preexec_fn` when it started its first R shard, so no
case was compared.

Cause: `audit.rdriver.start` passes `preexec_fn=limit_memory`, which calls
`audit.config.limit_memory` (`src/audit/config.py:27`), and that sets
`resource.setrlimit(resource.RLIMIT_AS, (MEMORY_LIMIT, MEMORY_LIMIT))` with
`MEMORY_LIMIT` at 4 GiB. On macOS 27.2 the call raises `ValueError: current
limit exceeds maximum limit` for every finite limit tried (4, 8 and 64 GiB,
and a finite soft limit with an unlimited hard one), checked in a plain
Python process the same day.

Fix direction: make the cap best-effort where the platform refuses it (catch
the `ValueError` on macOS, as Windows already skips it), or cap with a limit
macOS honours, so the shard still starts; keep the cap on Linux, where it
works. The R shards are already killed after twice the case timeout, so a
runaway shard is still stopped. Then rerun the audit item below.

Done: 2026-11-01 - `audit.config.limit_memory` returns when `setrlimit` raises `ValueError`; tests in `src/tests/test_harness_engine.py`. The rerun (`.audit/runs/20261101-211517`) started R and completed `matrix`, then stopped in `options` on a new defect, filed in `TODO.md`.

## The metafor audit's options step loses a Python worker on macOS

Found on 2026-11-01 by the second run of `bin/metafor-audit.sh` on this
machine (macOS 27.2, R 4.6.2, run `.audit/runs/20261101-211517`), the first
after the memory cap stopped failing: `check-r`, `universe` and `matrix`
(2503 cases, 3298 findings) completed, and every R shard of `options`
finished, but `options` then stopped with
`concurrent.futures.process.BrokenProcessPool: A process in the process pool
was terminated abruptly`. No Python shard wrote its `py-*.json`, and macOS
wrote no crash report for it.

Cause: unconfirmed. `audit.engine.run_cases` runs the Python side of each
shard in a `ProcessPoolExecutor` (`src/audit/engine.py:96`), and a worker that
dies takes the whole step with it. Suspected: a case that grows without
bound, now that macOS runs workers without the 4 GiB address-space cap (see
the macOS item in `DONE.md`), so the system kills the worker where Linux
would raise `MemoryError` inside it.

Fix direction: run the step alone (`bin/metafor-audit.sh --steps options`)
and watch the workers' memory to find the case; then decide between a memory
guard macOS honours (for example checking the resident size between cases)
and making a lost worker a reported finding for its shard rather than the end
of the step.

Done: 2026-11-02 - the cause was `permutest(exact=True)` on fits with moderators, which allocated arrays for every permutation (13! for `uni_mods_year`) and built them all as a list. `metafopy.methods.permutest.permutation_arrays` now refuses arrays over 16 GB with R's "Number of iterations requested too large.", and `multiset_perms` yields one permutation at a time; tests in `src/tests/test_permutest_vif_plots.py` and `src/tests/test_permutest_ls_plots.py`. The rerun `bin/metafor-audit.sh --steps options` (`.audit/runs/20261102-061046`) completed: 20029 cases, 16758 findings, and every exact permutest case has R's outcome. Hardening the harness against a lost worker is filed in `TODO.md`.

## A Python audit worker that dies stops the whole audit step

Found on 2026-11-02 while fixing the lost worker in `options` (see `DONE.md`):
`audit.engine.run_cases` runs the Python side of the shards in a
`ProcessPoolExecutor`, so one worker killed by the system (out of memory, a
crash in compiled code) raises `BrokenProcessPool` and ends the step, and no
shard writes its results. On macOS 27 the Python workers run without a memory
cap, because `setrlimit(RLIMIT_AS)` is refused there, so any case that grows
without bound kills its worker instead of raising `MemoryError`. The case
that did so (`permutest(exact=True)`) is fixed; nothing stops the next one.

Fix direction: watch each Python worker's resident size between cases, or
from a thread, and record a case that passes a limit as an error; and make
`run_cases` record a dead worker's current case as a finding for its shard,
then carry on with the rest of that shard, as the R side already does
(`r-N-attempt1.jsonl`).

Spec: agents/specs/audit-shard-survival/spec.md; tasks: agents/tasks/audit-shard-survival/tasks-1.md.

Done: 2026-11-02 - agents/specs/audit-shard-survival/spec.md, agents/tasks/audit-shard-survival/tasks-1.md.

## The audit's scripts step stops when one of its processes dies

Found on 2026-11-02 while writing `agents/specs/audit-shard-survival/spec.md`,
whose review chose to keep this step out of that spec:
`audit.scripts.run` runs the Python side of the scripts step in a
`concurrent.futures.ProcessPoolExecutor`, so one worker killed by the system
raises `BrokenProcessPool` and ends the step. Its R processes are started
once each with no restart, and a shard whose `r-N.json` is missing raises
`RuntimeError`. Neither side has a memory watch on macOS.

Cause: the scripts shards write no per-unit start lines (`runscripts.R`), so
the case-level restart of the cases path cannot be applied to them.

Fix direction: after the shard survival spec ships, make `runscripts.R` and
`audit.scripts.run_shard` write a start line before each unit, and run both
sides through that spec's `audit.engine.run_shard` and `watch`.

Note 2026-11-02: the shard survival spec shipped (merged at `eadb479`);
`audit.engine.run_shard` and `watch` are on `main`, so this item can start.
`audit.scripts` still runs its Python side in a `ProcessPoolExecutor`.

Spec: agents/specs/scripts-shard-survival/spec.md; tasks: agents/tasks/scripts-shard-survival/tasks-1.md.

Done: 2026-11-02 - agents/specs/scripts-shard-survival/spec.md, agents/tasks/scripts-shard-survival/tasks-1.md.

## Remove the auditme accept markers once the shared rules stop the false positives

Found on 2026-11-01 while clearing the auditme hits
(`agents/specs/auditme-clean/spec.md`): some hits were the rules getting the
code wrong, not the code. Each site is accepted with a marker and listed by
rule in `agents/specs/auditme-clean/requests.md`.

Cause: the shared auditme rules decide from the shape of a call or a
`raise` alone; the fix is in the agents repository, filed in its `TODO.md` as
"auditme rules report hits the code does not have".

Fix direction: once that item ships, bump the agents rev in
`.pre-commit-config.yaml`, remove each marker listed in `requests.md` that
the new rules no longer need, and delete its entry there.

Note 2026-11-02: the agents item shipped on 2026-11-01 (its `DONE.md`,
`agents/specs/auditme-false-positives/spec.md`), merged on its `origin/main`
at `827a373`. `.pre-commit-config.yaml` still pins `8b43d9b`, which predates
it, so this item can start.

Done: 2026-11-02 - `.pre-commit-config.yaml` pins agents `49dab9d`; the 12 markers its rules no longer need (every `passthrough-shim`, `missing-raises-section` and RUF022 `__all__` marker, and the `raises-section-drift` markers of `coef_summary` and `llplot`) are removed, and `agents/specs/auditme-clean/requests.md` keeps only the requests whose sites still hit; `pre-commit run auditme-all --hook-stage manual --all-files` passes.

## Run the metafor audit to find the next gaps against R metafor

Found on 2026-11-01: `TODO.md` held no open port work, and this checkout
has no earlier run under `.audit/runs/` to draw from.
`bin/metafor-audit.sh` compares metafopy with R metafor across every exported
function and argument (see `src/audit/README.md`).

Cause: new port work is found by the audit harness, and it has not been run
since the auditme work.

Fix direction: run `bin/metafor-audit.sh` in the background, then file each
cause in its `wrong-or-missing.md` here with `/todo-add`. Run
`bin/metafor-audit.sh --recall` too, and fix any miss in `src/audit/data/`.

<!-- doc-counts: accept-start note of 2026-11-02 - a dated record, not a claim about the present -->
Note 2026-11-02: `bin/metafor-audit.sh --steps options` completed into
`.audit/runs/20261102-061046` at `2fc8c6d`; its `wrong-or-missing.md` lists
81 causes, none yet filed here. The `matrix` step last ran in
`.audit/runs/20261101-211517`, and no recall run was found. Still to do: file
those causes, run the whole audit in one run, and run `--recall`.
<!-- doc-counts: accept-end -->

Note 2026-11-02: the shard survival queue ran the `options` step again into
`.audit/runs/20261102-143634` in its worktree, which was removed at the merge
(`eadb479`), so that report is gone; `20261102-061046` is still the latest
`options` run in this checkout. That run's one new cause unrelated to the
change was a `gosh` case whose R cluster could not open its port, taken as a
clash in that run; it is not filed unless the next run shows it again.

Note 2026-11-02: nothing now stops a whole-audit run: the `options` and
`scripts` steps both survive a dead process (merged at `eadb479` and
`7c11296`). The scripts shard survival queue ran `--steps scripts` into
`.audit/runs/20261102-210939` in its worktree, removed at the merge; its
report is gone, and its figures are in Task 6's notes in
`agents/tasks/scripts-shard-survival/tasks-1.md`: three causes (two wrong
values and one universe difference), not yet filed here.

Done: 2026-11-02 - the whole audit ran into `.audit/runs/20261102-223017` at `ffd5ffe` (143 causes, 1740 findings) and `--recall` into `.audit/runs/recall-20261102-230628` (176 of 177 reproduced); every cause is filed in `TODO.md` in one item per family, and the recall miss with the harness item.

## The audit harness misses one recall item and carries stale ledger entries

<!-- doc-counts: accept-start found on 2026-11-02 - a dated record, not a claim about the present -->
Found on 2026-11-02 by the whole audit `.audit/runs/20261102-223017` at metafopy `ffd5ffe` (metafor 5.2-1). The recall check (`bin/metafor-audit.sh --recall`, `.audit/runs/recall-20261102-230628`) reproduced 176 of 177 items of audits 4 to 6; it missed `a6-glmm-um-rs`: `rma_glmm(measure='OR', model='UM.RS')` on bcg: se 0.18214 where R gives 0.18147. The audit also reported the universe and the ledger lines below. The run's report is local and not in
git, so its cause lines are copied below as it printed them.

Cause: not yet traced. The miss is either a probe the harness no longer runs or a ledger entry in `src/audit/data/known.toml` that now hides it; the stale ledger entries match nothing in this run; the universe changed since `src/audit/data/universe.json` was written.

Fix direction: fix the recall miss in the harness (`src/audit/data/`), not in a report, as `AGENTS.md` says; remove or narrow each stale ledger entry; review the universe change and refresh it with `bin/metafor-audit.sh --update-universe`. Rerun `--recall` to confirm.

Note 2026-11-03: traced to the R oracle moving unchecked: R 4.3.3 and lme4
2.0.6 when `docs/differences.md` was captured (2026-10-21), R 4.6.2 and lme4
2.1-0 in the runs of 2026-11-01 and 2026-11-02. `setup.R` installs every
package but metafor, metadat and gsl at its newest version, and `check_r`
compares the library only with a `data/r-versions.json` that was never
committed. On 2026-11-02 R gave `glmm_rs` se 0.182140 and Python 0.182139.

Spec: agents/specs/r-oracle-pin/spec.md; tasks: agents/tasks/r-oracle-pin/tasks-1.md.

Causes, from the run's `wrong-or-missing-full.md`:

- the R universe differs from data/universe.json; refresh it with `bin/metafor-audit.sh --update-universe` (1 cases; `universe`)
- Stale ledger entries: construct/glmm_cm/*refused-where-R-works 'EstimationError: Cannot compute var-cov matrix of the fixed effects.', */glmm_rs* value-diff, matrix/dfbetas/mv_wide value-diff '*element 17: R None*', matrix/rstudent/mv_wide print-diff "*line 19: R '18      NA     NA      NA'*", options/selmodel/* print-diff "*R 'delta.1*', Python 'delta.1 *'"
<!-- doc-counts: accept-end -->

Done: 2026-11-03 - agents/specs/r-oracle-pin/spec.md, agents/tasks/r-oracle-pin/tasks-1.md.

## The audit reports R's cluster port clash as a difference from R

<!-- doc-counts: accept-start found on 2026-11-03 - a dated record, not a claim about the present -->
Found on 2026-11-03 by `/todo-review`. The `DONE.md` entry of the whole-audit item records, in its note of 2026-11-02, a `gosh` case in `.audit/runs/20261102-143634` whose R cluster could not open its port, "not filed unless the next run shows it again". The whole audit `.audit/runs/20261103-071849` (metafopy `f040b41`, R 4.6.2) showed it again, on `profile`: `R: creation of server socket failed: port 11347 cannot be opened` (noted on the location-scale item).
<!-- doc-counts: accept-end -->

Cause: nothing in `src/audit/` sets the port of R's `parallel` clusters, so each R process takes a random port when it starts one (R's default), and shards running side by side can take the same port. R's failure is then reported as a cause, though it is not a difference of metafopy.

Fix direction: give each R process the harness starts its own port range (`R_PARALLEL_PORT` in its environment, derived from the shard), with a test that two shards never share a port; then check that the next whole audit shows no socket failure.

Done: 2026-11-03 - `audit.rdriver.cluster_port` gives each R process a free port of its own in `R_PARALLEL_PORT` (branch `fix/r-cluster-port`); tests `test_each_r_process_gets_its_own_free_cluster_port` and `test_r_takes_the_cluster_port_it_is_given` in `src/tests/test_harness_engine.py`. The next whole audit confirms no socket failure.

## gosh gives different subsets and results from R on every fit

<!-- doc-counts: accept-start found on 2026-11-02 - a dated record, not a claim about the present -->
Found on 2026-11-02 by the whole audit `.audit/runs/20261102-223017` at metafopy `ffd5ffe` (metafor 5.2-1). Every `gosh` fit differs from R, in which subsets are included and in every result of them. The run's report is local and not in
git, so its cause lines are copied below as it printed them.

Cause: not yet traced. Every fit is affected, so the likely cause is the choice or order of subsets in `src/metafopy/methods/gosh.py` (random subsets when there are more than `subsets` of them), not one statistic.

Fix direction: compare the subset matrix `incl` with R's for one small fit first; the printed summaries follow from it.

Spec: agents/specs/r-fused-arithmetic/spec.md (implemented); tasks: agents/tasks/r-fused-arithmetic/tasks-1.md.

Causes, from the run's `wrong-or-missing-full.md`:

- `$incl` element 259: R False, Python True (86 cases; `gosh`, `print`)
- `$res$H2` element 9: R 2.01139580879891, Python 22.871620858684505 (relative 0.91) (86 cases; `gosh`, `print`)
- `$res$I2` element 9: R 50.2832811112825, Python 95.62776942579347 (relative 0.47) (86 cases; `gosh`, `print`)
- `$res$QE` element 9: R 10.0569790439946, Python 114.35810429342253 (relative 0.91) (86 cases; `gosh`, `print`)
- `$res$k` element 3: R 4, Python 5.0 (relative 0.2) (86 cases; `gosh`, `print`)
- `$res$estimate` element 6: R -0.0270396616679308, Python -0.5357504809424486 (relative 0.95) (50 cases; `gosh`, `print`)
- `$res$tau` element 0: R 0.384719728838867, Python 0.0 (relative 1) (60 cases; `gosh`)
- `$res$tau2` element 0: R 0.148009269757851, Python 0.0 (relative 1) (60 cases; `gosh`)
- `$res$intrcpt` element 0: R -0.408765362241168, Python 0.3991816712497156 (relative 2) (36 cases; `gosh`)
- `[]$ci.lb$intrcpt` element 3: R None, Python -1.3381058095114846 (33 cases; `profile`)
- `[]$ci.ub$intrcpt` element 3: R None, Python 0.07707642670447312 (32 cases; `profile`)
- `$fit` element 0: R False, Python True (24 cases; `gosh`)
- `$res$ablat` element 2: R 0.00233066315964768, Python -0.012250480672567066 (relative 1.2) (24 cases; `gosh`)
- `$res$factor.alloc.random` element 1: R -0.651139340705579, Python None (12 cases; `gosh`)
- `$res$factor.alloc.systematic` element 1: R -0.58522921765392, Python None (12 cases; `gosh`)
- `$res$year` element 0: R None, Python 0.014467269976428554 (12 cases; `gosh`)
- `$beta$sim` element 1152: R None, Python 1.0193929566782072 (2 cases; `vif`)
- `$log.year...1900...1000.` element 53: R None, Python 0.0633444763804744 (1 cases; `dfbetas`)
- `[]$beta$<name>` element 2: R None, Python 5.766776911948009 (1 cases; `profile`)
- `[]$beta$intrcpt` element 2: R None, Python -40.15864014777602 (1 cases; `profile`)
- `[]$ci.lb$<name>` element 2: R None, Python -13.618798384495301 (1 cases; `profile`)
- `[]$ci.ub$<name>` element 2: R None, Python 25.15235220839132 (1 cases; `profile`)
- `[]$ll` element 2: R None, Python -9.81822951023776 (1 cases; `profile`)
- line 4: R 'k         6.0000  2.0000  5.0000  6.0000  7.0000  10.0000', Python 'k         6.2500  2.0000  5.0000  6.0000   7.2500  10.0000' (36 cases; `gosh`, `print`)
- line 4: R 'k         6.1000  3.0000  4.7500  6.0000   8.0000  11.0000', Python 'k         7.5000  4.0000  5.7500  8.0000   9.2500  11.0000' (14 cases; `gosh`)
- line 2: R 'Model fits succeeded: 17', Python 'Model fits succeeded: 19' (12 cases; `gosh`)
- line 4: R 'k        6.7500  4.0000  5.0000  6.5000  8.0000 11.0000', Python 'k        6.7000  3.0000  5.7500  7.0000  8.0000 11.0000' (11 cases; `gosh`)
- line 4: R 'k         6.4000    3.0000   5.0000   6.0000  7.2500 11.0000', Python 'k         6.7500    4.0000   5.0000   6.5000  8.0000 11.00 (10 cases; `gosh`)
- line 3: R '1.0000', Python '1.00' (4 cases; `vif`)
- line 4: R 'k                        5.5000  3.0000  4.2500  5.5000  6.7500  8.0000', Python 'k                        6.2000  4.0000  5.0000 (1 cases; `gosh`)
- line 4: R 'k         5.5000    3.0000    4.2500   5.5000  6.7500   8.0000', Python 'k          6.2000    4.0000   5.0000   6.0000  7.0000 10 (1 cases; `gosh`)
- line 4: R 'k        7.2000  5.0000  6.0000  7.0000  8.7500 10.0000', Python 'k        6.8000  3.0000  6.0000  7.0000  8.0000  9.0000' (1 cases; `gosh`)
<!-- doc-counts: accept-end -->

Note 2026-11-03: the whole audit `.audit/runs/20261103-071849` on the pinned R 4.6.2 and lme4 2.1-0 (metafopy `f040b41`) lists every cause below again; none vanished. The `dfbetas` cause (`$log.year...1900...1000.`) is now matched by the ledger entry of `matrix/dfbetas/mv_wide`, which names element 53 where it named element 17, so a rerender no longer lists it.

Note 2026-11-03: `bin/metafor-audit.sh --only gosh` on the pinned R 4.6.2 with the fused `dbinom` (metafopy `5b09d65`, run `.audit/runs/20261103-204725`, local) lists no `$incl`, `$res` or summary-line (`k`, `Model fits succeeded`) difference for a `gosh` case: the causes that came from different random subsets have gone. The only `gosh` findings left are `matrix/gosh/uni_digits` (`$digits` R 2, Python 4.0, and its `print` line) and the `scripts/gosh/*` missing fields (`chksum*`, `verbose`), all matched by the ledger. Two ledger entries (`matrix/gosh/*` and `options/gosh/trimfill_bcg/*` in `src/audit/data/known.toml`) still give the reason "R 4.3.3"; they hide any `matrix/gosh` difference, so their reason is stale and the match should be narrowed to `uni_digits`. The slice did not run the `vif`, `dfbetas` or `profile` causes listed above; they stay open here until a whole audit lists them or not.

Note 2026-11-04: the two ledger entries are removed. Without them, `bin/metafor-audit.sh --only gosh` (run `.audit/runs/20261104-070314`, local) listed only `matrix/gosh/uni_digits`: `gosh` dropped the fit's `digits` (R keeps `x$digits`), now fixed in `gosh.assemble` with `test_gosh_keeps_the_digits_of_the_fit`, after which the slice lists no `gosh` finding (`.audit/runs/20261104-070917`). Every `gosh` cause above has gone. The slice `--only vif --only dfbetas --only profile` (`.audit/runs/20261104-071144`) still lists the `vif` and `profile` causes above (`[]$ci.lb$intrcpt` R None in 33 cases, `$beta$sim`, `[]$ll`, the `vif` print `1.0000` against `1.00`) and none for `dfbetas`; they are not `gosh` differences, and they keep this item open.

Done: 2026-11-04 - the gosh causes went with the fused `dbinom` (spec `agents/specs/r-fused-arithmetic/spec.md`, tasks `agents/tasks/r-fused-arithmetic/tasks-1.md`) and `c424565` (`gosh` keeps the fit's `digits`); `.audit/runs/20261104-070917` lists no `gosh` finding. Its `vif` and `profile` causes moved to the location-scale, selection-model and multivariate items, by the dated notes of 2026-11-04 there.

## Location-scale fits differ from R in estimates, permutation tests, profile bounds and print

<!-- doc-counts: accept-start found on 2026-11-02 - a dated record, not a claim about the present -->
Found on 2026-11-02 by the whole audit `.audit/runs/20261102-223017` at metafopy `ffd5ffe` (metafor 5.2-1). Location-scale fits (`rma` with `scale`; the `ls_*` fits) differ in the last digits of their standard errors and tests, in `permutest` (permuted coefficients of the opposite sign), in `confint` scale bounds where R gives `NA`, in `vif`, in four optimizers metafopy refuses, and in the headings of their print. The run's report is local and not in
git, so its cause lines are copied below as it printed them.

Cause: not yet traced; several may share one. The findings point at `src/metafopy/models/rma_ls_fit.py` (convergence), `src/metafopy/methods/ls_permutest.py`, `src/metafopy/methods/ls_confint.py`, `src/metafopy/methods/ls_vif.py` and `src/metafopy/models/rma_ls_result.py` (print). The R process killed for memory is R's own limit on `permutest(exact=TRUE)`, not a metafopy fault.

Fix direction: start with the fit itself (the 211-case `QM` and 127-case `se` differences on `ls_year` and `ls_na`), since the tests, `confint` and `permutest` are built on it; then `permutest`'s signs, the `confint` bounds where R gives up, the optimizers, and the print headings. Split this item if the parts turn out to have separate causes.

Causes, from the run's `wrong-or-missing-full.md`:

- R: R passed the memory limit of 4 GiB (killed) (2 cases; `permutest`)
- EstimationError: Optimizer (Rcgmin) did not achieve convergence (ABNORMAL: ). (1 cases; `rma`)
- EstimationError: Optimizer (Rvmmin) did not achieve convergence (ABNORMAL: ). (1 cases; `rma`)
- EstimationError: Optimizer (lbfgsb3c) did not achieve convergence (ABNORMAL: ). (1 cases; `rma`)
- EstimationError: Optimizer (optimParallel) did not achieve convergence (ABNORMAL: ). (1 cases; `rma`)
- `$QM.perm` element 14: R 0.0200910239625718, Python 11.119548182959777 (relative 1) (50 cases; `permutest`)
- `$beta.perm$intrcpt` element 19: R -47.5589351508886, Python 45.83744578027836 (relative 2) (50 cases; `permutest`)
- `$beta.perm$year` element 19: R 0.0238767715964596, Python -0.023592544278131733 (relative 2) (50 cases; `permutest`)
- `$zval.perm$intrcpt` element 19: R -1.32883778217893, Python 1.9383745471523741 (relative 1.7) (50 cases; `permutest`)
- `$zval.perm$year` element 19: R 1.3115090918244, Python -1.9512703736744204 (relative 1.7) (50 cases; `permutest`)
- `$beta$prop` element 1: R 0.998998998998999, Python 0.998 (relative 0.001) (2 cases; `vif`)
- `$vcovmat` element 10: R 0.600577420109585, Python 0.6005034810249658 (relative 0.00012) (2 cases; `rma`)
- `$alpha$prop` element 1: R 0.698396793587174, Python 0.6717325227963525 (relative 0.038) (1 cases; `vif`)
- `$alpha$sim` element 1990: R 1.00000000064568, Python None (1 cases; `vif`)
- `$ci.lb.alpha` element 1: R -0.137767763314913, Python -0.13771275253750662 (relative 0.0004) (1 cases; `rma`)
- `$ci.ub.alpha` element 0: R 3.49331755351219, Python 3.4915535605161026 (relative 0.0005) (1 cases; `rma`)
- `$pval.alpha` element 0: R 0.626571724710284, Python 0.6264407445288733 (relative 0.00021) (1 cases; `rma`)
- `$se.alpha` element 1: R 0.0701795309043885, Python 0.07015146427298927 (relative 0.0004) (1 cases; `rma`)
- `$va` element 2: R -0.162084992095922, Python -0.1619553584200976 (relative 0.0008) (1 cases; `rma`)
- `$zval.alpha` element 1: R -0.00311216515101929, Python -0.0031133933120681464 (relative 0.00039) (1 cases; `rma`)
- line 12: R 'QM(df = 2) = 1.2830, p-val = 0.5265', Python 'QM(df = 2) = 1.2828, p-val = 0.5266' (211 cases; `permutest`, `print`, `rma`, `rma.glmm` and 2 more)
- line 14: R 'intrcpt  -10.4383  5.5982  -1.8646  0.0622  -21.4105  0.5339  .', Python 'intrcpt  -10.4383  5.5980  -1.8646  0.0622  -21.4102   (127 cases; `print`, `rma`, `summary`, `update`)
- line 2: R 'alpha.1 -10.4383    NA -2.9930', Python 'alpha.1 -10.4383 -27.0874 -2.9930' (44 cases; `confint`)
- line 2: R 'alpha.1  -3.0288 -18.7856 0.4381', Python 'alpha.1  -3.0288 -25.1411 0.4381' (43 cases; `confint`)
- line 14: R 'intrcpt           -3.0288  2.1031  -1.4401  0.1498   -7.1508   1.0933', Python 'intrcpt           -3.0288  2.1032  -1.4401  0.14 (6 cases; `rma`)
- line 6: R '0.3083  0.8897', Python '0.3077  0.8898' (5 cases; `vif`)
- line 14: R 'intrcpt  -10.4383  5.5982  -1.8646   8  0.0992  -23.3477  2.4711  .', Python 'intrcpt  -10.4383  5.5980  -1.8646   8  0.0992  -2 (5 cases; `rma`)
- line 12: R 'Test of Scale Coefficients (coefficients 2:3):', Python 'Model Results (Scale):' (3 cases; `rma`)
- line 6: R 'ablat   -0.0189  0.0017  -11.0003  <.0001  -0.0223  -0.0155  ***', Python '-0.0189  0.0017  -11.0003  <.0001  -0.0223  -0.0155  * (3 cases; `rma`)
- line 14: R 'intrcpt           -5.4749  27.8296  -0.1967  0.8440  -60.0200  49.0701', Python 'intrcpt           -5.4749  27.8241  -0.1968  0. (3 cases; `rma`)
- line 13: R 'I(ni/100)     -1.00  0.61  -1.64  0.05   -2.19   0.19  *', Python 'I(ni/100)     -1.00  0.61  -1.64  0.05   -2.19   0.19  .' (2 cases; `permutest`)
- line 2: R 'alpha.1    -3.03 -18.79  0.44', Python 'alpha.1    -3.03 -25.14  0.44' (2 cases; `confint`)
- line 2: R 'alpha.1   -10.44    NA -2.99', Python 'alpha.1   -10.44 -27.09 -2.99' (2 cases; `confint`)
- line 1: R "'log Lik.' -3.214979 (df=4)", Python "'log Lik.' -3.21498 (df=4)" (1 cases; `logLik`)
- line 2: R '-10.3388 5.5402 -21.1974 0.5199', Python '-10.3388 5.5401 -21.1971 0.5196' (1 cases; `predict`)
- line 2: R '-3.5286 1.7967 -7.0501 -0.0071', Python '-3.5286 1.7970 -7.0506 -0.0066' (1 cases; `predict`)
- line 3: R 'I(ni/100)  1.0094  0.28', Python 'I(ni/100)  1.0094  0.30' (1 cases; `vif`)
- line 2: R 'QS(df = 1) = 0.5476, p-val = 0.4593', Python 'QS(df = 1) = 0.5474, p-val = 0.4594' (1 cases; `anova`)
- line 4: R 'Test of Location Coefficients (coefficients 2:3):', Python 'Model Results (Location):' (1 cases; `rma`)
- line 15: R 'Test of Scale Coefficients (coefficients 2:3):', Python 'intrcpt' (1 cases; `rma`)
- line 6: R 'allocrandom      2.2723  0.50', Python 'allocrandom      2.2723  0.97' (1 cases; `vif`)
- line 6: R 'alpha.3   1.1903 <-10.7124    NA', Python 'alpha.3   1.1903 <-10.7124 >13.0929' (1 cases; `confint`)
- line 2: R 'alpha.1  -3.0288 -17.9949 -0.1956', Python 'alpha.1  -3.0288 -25.2283 -0.1956' (1 cases; `confint`)
- line 2: R 'alpha.1 -10.4383    NA    NA', Python 'alpha.1 -10.4383    NA -2.9930' (1 cases; `confint`)
- line 17: R 'imag         2.1262  1.1857   1.7932  0.0729  -0.1978   4.4502   .', Python 'imag         2.1258  1.1857   1.7929  0.0730  -0.19 (1 cases; `rma`)
- line 12: R 'intrcpt                                              0.0876  -1.2308  0.0846  .', Python 'intrcpt                                (1 cases; `rma`)
- line 14: R 'intrcpt           -3.4482  6.0407  -0.5708  0.5681  -15.2878   8.3913', Python 'intrcpt           -3.4482  6.0391  -0.5710  0.56 (1 cases; `rma`)
- line 8: R 'intrcpt       6.9574  27.4113   0.2538  0.7996  -46.7677  60.6825', Python 'intrcpt       6.9587  27.4109   0.2539  0.7996  -46.7 (1 cases; `rma`)
- line 3: R 'intrcpt     0.2303 0.0655  3.5166  <.1  0.1019  0.3586     NA     NA', Python 'intrcpt     0.2303 0.0655  3.5166 0.0004  0.1019   (1 cases; `vif`)
- line 15: R 'intrcpt     -2.3458  0.8353  -2.8082  0.0050  -3.9830  -0.7085  **', Python 'intrcpt     -2.3456  0.8354  -2.8079  0.0050  -3.98 (1 cases; `rma`)
- line 3: R 'intrcpt   0.2677 0.2247  1.1914  0.2 -0.1727  0.7080     NA     NA', Python 'intrcpt   0.2677 0.2247  1.1914 0.2335 -0.1727  0.70 (1 cases; `vif`)
- line 11: R 'intrcpt  -10.4383  5.5982  -1.8646  0.0500   -21.4105  0.5339  *', Python 'intrcpt  -10.4383  5.5980  -1.8646  0.0500   -21.4102 (1 cases; `permutest`)
- line 11: R 'intrcpt  -10.4383  5.5982  -1.8646  0.1500   -21.4105  0.5339', Python 'intrcpt  -10.4383  5.5980  -1.8646  0.1500   -21.4102  0 (1 cases; `permutest`)
- line 14: R 'intrcpt  -10.4383  5.5982  -1.8646  0.0622  -19.6465  -1.2301  .', Python 'intrcpt  -10.4383  5.5980  -1.8646  0.0622  -19.6462  (1 cases; `rma`)
- line 3: R 'intrcpt -35.8515 40.6744 -0.8814  0.4 -115.5718 43.8688     NA     NA', Python 'intrcpt -35.8509 40.6745 -0.8814 0.3781 -115.5715 (1 cases; `vif`)
- line 3: R 'intrcpt -81.2229 19.3071 -4.2069  <.1 -119.0641 -43.3817     NA     NA', Python 'intrcpt -81.2229 19.3071 -4.2069 <.0001 -119.064 (1 cases; `vif`)
- line 1: R 'pred     se   ci.lb  ci.ub   pi.lb  pi.ub X.intrcpt X.I.ni.100. X.meta', Python 'pred     se   ci.lb  ci.ub   pi.lb  pi.ub X.intr (1 cases; `predict`)
- line 1: R 'pred     se   ci.lb  ci.ub   pi.lb  pi.ub Z.intrcpt Z.I.ni.100. Z.imag', Python 'pred     se   ci.lb  ci.ub   pi.lb  pi.ub Z.intr (1 cases; `predict`)
- line 2: R 'year  379.7309 223.8329 -58.9736 818.4354', Python '1 379.7302 223.8271 -58.9629 818.4233' (1 cases; `predict`)
<!-- doc-counts: accept-end -->

Note 2026-11-03: the whole audit `.audit/runs/20261103-071849` on the pinned R 4.6.2 and lme4 2.1-0 (metafopy `f040b41`) lists every cause below again; none vanished. One cause appeared that belongs to no item: `R: creation of server socket failed: port 11347 cannot be opened` (`profile`, R's own failure to open a port while shards ran; not a difference of metafopy).

Note 2026-11-04: the `vif` causes the gosh item carried belong here: the slice `.audit/runs/20261104-071144` (local) lists them on the `ls_bcg`, `ls_year`, `ls_na` and `ls_bangert` cases. It also lists `vif` print differences with `digits=2` not recorded above: R '1.0000', Python '1.00' (`ls_bcg`, `ls_na`); R '4.7231  4.7231', Python '4.72  4.72' (`ls_year`); R '1.0094  1.0094', Python '1.01  1.01' (`ls_bangert`); and on `options/vif/ls_bangert/sim=true` `$beta$sim` element 1285 (R 1.83095037872554, Python 1.0234467077414686) and `$beta$prop` (R 0.282, Python 0.296). The R port clash the note of 2026-11-03 names was filed and fixed in `a6059a2` (each R process gets its own port); see `DONE.md`.

Done: 2026-11-04 - re-checked on the slices `.audit/runs/20261104-092750` and `20261104-094213` (local). The fit, `permutest`, `confint` and optimiser differences are stop points or failures of R's `nlminb` on flat scale likelihoods, accepted by decision of the operator (2026-11-04) in `src/audit/data/known.toml` and `docs/differences.md` ("Refits of a location-scale model that R's optimiser leaves short"); the missing scale-test headings follow from the Hessian difference already accepted there. Fixed: the `vif` print of location-scale fits (`test_ls_vif.py`), the row name of a single location coefficient and the wrapping of a wide coefficient table (`test_rma_ls.py`). The `predict` row name moved to the printed-output item; the printed call of `update` is in that item already.

## Generalised linear mixed models differ from R in tests and a warning

<!-- doc-counts: accept-start found on 2026-11-02 - a dated record, not a claim about the present -->
Found on 2026-11-02 by the whole audit `.audit/runs/20261102-223017` at metafopy `ffd5ffe` (metafor 5.2-1). `rma.glmm` fits differ in their tests (`Wld` 268.5990 against 191.7124 for `model="CM.EL"`), in small values, and do not give R's Hessian warning for the saturated model. The run's report is local and not in
git, so its cause lines are copied below as it printed them.

Cause: not yet traced. The findings point at `src/metafopy/models/rma_glmm.py` and `src/metafopy/models/glmm_fit.py`.

Fix direction: start with the `Wld` difference, which is far beyond rounding.

Causes, from the run's `wrong-or-missing-full.md`:

- `$prob` element 0: R 0.00197382147421394, Python 0.0019733636664781558 (relative 0.00023) (1 cases; `predict`)
- line 11: R 'QM(df = 1) = 76.2183, p-val < .0001', Python 'QM(df = 1) = 76.2266, p-val < .0001' (5 cases; `rma`, `rma.glmm`)
- line 11: R '-0.7138  0.1691  -4.2219  <.0001  -1.0451  -0.3824  ***', Python '-0.7138  0.1690  -4.2225  <.0001  -1.0451  -0.3825***' (2 cases; `rma.glmm`)
- line 3: R 'tau^2 (estimated amount of residual heterogeneity):     0.2733', Python 'tau^2 (estimated amount of residual heterogeneity):      (2 cases; `rma.glmm`)
- line 5: R 'I^2 (residual heterogeneity / unaccounted variability): 61.79%', Python 'I^2 (residual heterogeneity / unaccounted variability):  (1 cases; `rma.glmm`)
- line 8: R 'Wld(df = 12) = 268.5990, p-val < .0001', Python 'Wld(df = 12) = 191.7124, p-val < .0001' (1 cases; `rma.glmm`)
- line 14: R 'intrcpt     -10.2984  18.9350  -0.5439  0.5865  -47.4102  26.8135', Python 'intrcpt     -10.3059  18.9351  -0.5443  0.5863  -47. (1 cases; `rma.glmm`)
- line 14: R 'intrcpt  -61.2823  29.0390  -2.1103  0.0348  -118.1976  -4.3670  *', Python 'intrcpt  -61.2807  29.0369  -2.1104  0.0348  -118.1 (1 cases; `rma.glmm`)
- Cannot invert the Hessian for the saturated model. (4 cases; `rma.glmm`)
<!-- doc-counts: accept-end -->

Note 2026-11-03: the whole audit `.audit/runs/20261103-071849` on the pinned R 4.6.2 and lme4 2.1-0 (metafopy `f040b41`) lists every cause below again; none vanished. `rma_glmm(model='UM.RS')` no longer differs from R in se, so its value-diff ledger entry was removed. The warning `Cannot invert the Hessian for the saturated model.` is now a `warning-extra` ledger entry for the `control` optimizer cases (R inverts, metafopy warns); the `warning-missing` entry for the other cases stays, and the refused-where-R-works entry for `glmm_cm` was removed.

Note 2026-11-04: re-checked on the slice `.audit/runs/20261104-105354` (local, metafopy `a7b8700`); every cause above is listed again except the Hessian warning, which the ledger matches. On `construct/glmm_bcg/mods=~ alloc` (UM.FS) R's log-likelihood is -70.4602835 and metafopy's -70.4652470: metafopy's fit stops short of R's maximum (tau2 0.27290 against 0.27334, QM 1.8844 against 1.8981), so these differences are a defect of metafopy's fit, not a stop point of R's optimiser. Start there.

Note 2026-11-04 (correcting the note above): metafopy's fit does not stop short. The log-likelihood compared there is metafor's `ll.QE - deviance(res.ML)/2`, not the objective glmer maximises. For `~ alloc` R's `glmer()` reports 'Model failed to converge with max|grad| = 0.0186874 (tol = 0.002)', and on glmer's Laplace objective metafopy's estimates are 4.4e-5 higher than R's. R also stops before converging for `~ year`, `~ 0 + alloc` and `nAGQ = 3`; where it converges (`~ I(ablat^2)`, `~ ablat + I(ablat^2) + year`) the maxima agree to 1e-8 and the `QM` difference comes from lme4's finite-difference Hessian at estimates that differ in the sixth digit. The `Wld` of `model = 'CM.EL'` is the noisy saturated Hessian already accepted for `glmm_cm`.

Done: 2026-11-04 - by decision of the operator (2026-11-04) the differences are accepted as R's glmer stopping before convergence or lme4's finite-difference Hessian: the print-diff entry of `construct/glmm_bcg/*` and the `$prob` entry of `options/predict/glmm_bcg/*` in `src/audit/data/known.toml`, next to the value-diff entry of `*/glmm_bcg*` that already accepted the values; `docs/differences.md` ("rma_glmm with UM.FS: z value in the fourth digit"). The re-rendered slice `.audit/runs/20261104-105354` lists no GLMM finding but the printed call of `update`, which the printed-output item holds.

## `I()` in a formula reads `|` as a bitwise OR where R's is a logical OR

<!-- doc-counts: accept-start found on 2026-11-04 - a dated record, not a claim about the present -->
Found on 2026-11-04 during the review of `TODO.md`, checking the location-scale causes of the small-numeric item. `rma('yi', 'vi', mods='~ablat+year', scale='~0+I(1|ablat)', data=dat)` on `dat.bcg` (`escalc(measure='RR')`) gives the scale column 45, 55, 43, 53, 13, ... (the bitwise OR of 1 and the integer `ablat`) and a log-likelihood of -8.4771; R's `1|ablat` is a logical OR, the column is 1 in every row, the model is `scale = ~ 1` and R's log-likelihood is -8.1069 (metafopy's `scale='~1'` gives -8.10687, as R). The audit case `construct/uni_mods_year/scale={"$formula":"~ 0 + I(1|ablat)"}` lists only a tiny `$ci.ub` difference for it, so the harness does not see this.
<!-- doc-counts: accept-end -->

Cause: `metafopy.formula.design_matrix` hands `I(...)` to formulaic, which evaluates it as Python; `r_power` rewrites R's `^` only, so R's logical `|`, `&` and `!` reach Python's bitwise operators (on integers they give numbers, on floats an error).

Fix direction: translate R's logical operators inside `I()` (and anywhere formulaic evaluates R code) to element-wise logical operations, next to `r_power`; then find why the audit case shows no difference (how the harness passes the data or the formula) and make it show one before the fix.

Note 2026-11-04: the audit case is `I(1/ablat)`; `label()` (`src/audit/domains.py:116`) shows `/` as `|` in case ids. No audit domain used `|`, `&` or `!` inside `I()`, so the harness had nothing to see. The fix adds a unit test, and domain values with R's logical operators, so the audit covers them.

Note 2026-11-04: the same cause has a second symptom, folded into this item by decision of the operator (2026-11-04): R's `model.matrix` codes a logical `I()` term as a factor with levels FALSE and TRUE (`~ I(ablat > 30)` gives the column `I(ablat > 30)TRUE`, `~ 0 + I(ablat > 30)` a FALSE and a TRUE column); metafopy gave one numeric column named `I(ablat > 30)`. `emmprep()` of a fit with `|` in `I()` failed (Python reads `ablat > 30 | year < 1970` as a chained comparison).

Done: 2026-11-04 - `metafopy.formula.r_logical_calls` translates R's `|`, `&` and `!` in a call into element-wise `r_or`, `r_and` and `r_not` (R's three-valued logic through pandas' nullable booleans); `design_matrix` evaluates such a call into a placeholder column named by the call's R text (`r_logical_terms`), `emm_grid` evaluates the translated formula (`r_logical_formula`), and the context's `I()` (`r_identity`) makes a logical value R's FALSE/TRUE factor. Tests: `src/tests/test_formula.py` (names and columns as R's `model.matrix`, missing values, the `scale` fit's log-likelihood -8.10687), `src/tests/test_emmeans.py::test_reference_grid_of_a_logical_term`. Audit domains `I(ablat > 30)`, `I(ablat > 30 | year < 1970)`, `I(!(ablat > 30) & year < 1970)` (mods) and `~ 0 + I(1 | ablat)` (scale); the slice `.audit/runs/20261104-175221` (local) lists no value or name difference for them, only the missing scale-test heading of `ls_bcg` that other formulas show too.

## Accepted location-scale differences that no ledger entry matches

Cause: the operator accepted on 2026-11-04 the differences of location-scale fits that come from R's `nlminb` stopping at another point of a flat scale likelihood, or from R's numerical Hessian at the same maximum; the ledger entries written then match the `ls_*` fixtures and some `uni_*/scale=` cases by their details, so these cases are still listed as new.

Fix direction: check each case below against R (log-likelihood and estimates: the same maximum with other standard errors is the Hessian, other estimates a stop point); add a ledger entry with that evidence to `src/audit/data/known.toml` for each that is, and file any that is neither as a defect; re-render a slice to see the findings move to `known`.

### The missing scale-test heading of `ls_bcg` variants (filed 2026-11-04)

<!-- doc-counts: accept-start found on 2026-11-04 - a dated record, not a claim about the present -->
Found on 2026-11-04 by the slices `.audit/runs/20261104-174649` and `20261104-175221` (local, metafopy `3ec15be` with the change of `e1b260f`). On `construct/ls_bcg/mods=` with `~ ablat + alloc`, `~ ablat - 1`, `~ poly(ablat, 2)`, `~ ablat:alloc`, `~ I(ablat > 30)` and `~ I(ablat > 30 | year < 1970)`, R prints 'Test of Scale Coefficients (coefficients 2:3):' where metafopy goes on to 'Model Results (Scale):'. The audit lists them as new: no entry of `src/audit/data/known.toml` matches them, although the `Done:` line of the location-scale item in `DONE.md` (2026-11-04) says "the missing scale-test headings follow from the Hessian difference already accepted there". On the fixture itself (`mods = ~ ablat`, `scale = ~ alloc`) R and metafopy agree (`QS` 0.53647, scale se 2.1032, 5.1596, 2.4847). With `mods = ~ ablat + alloc` the scale estimates run off along the flat likelihood and stop at different points (R's intercept -21.54, metafopy's -33.715); R's Hessian there still inverts (se 44590.91, `QS` 0.1679, p 0.9195), metafopy's does not (se and `QS` NaN).
<!-- doc-counts: accept-end -->

Cause: R's `nlminb` stops at another point of a flat scale likelihood, the case accepted by decision of the operator (2026-11-04); `print` of a location-scale fit leaves out the scale test when `QS` is NaN (`src/metafopy/models/rma_ls_print.py:115`), so the difference shows as a missing heading.

Fix direction: add the print-diff entry the `Done:` line promised to `src/audit/data/known.toml` (match `construct/ls_bcg/mods=*`, detail `line *: R 'Test of Scale Coefficients*', Python 'Model Results (Scale):'`), with this evidence as its reason; re-render a slice to see the findings move to `known`.

### Location-scale fits of `uni_*` fixtures (copied from the small-numeric item)

- `$H` element 3: R 0.978416389473902, Python 0.9791954341103023 (relative 0.0008) (1 cases; `rma`)
- line 15: R 'allocrandom      -22.3482  55186.2609  -0.0004  0.9997  -108185.4320', Python 'allocrandom      -27.1962  626049.2249   0.0000   (1 cases; `rma`)
- line 11: R 'intrcpt   -1.1536  2.3709  -0.4866  0.6266  -5.8005  3.4933', Python 'intrcpt   -1.1536  2.3700  -0.4867  0.6264  -5.7987  3.491 (1 cases; `rma`)
- `$ci.ub` element 1: R -0.00033139675441687, Python -0.00033145363275964915 (relative 0.00017) (2 cases; `rma`)

Note 2026-11-04: the construct run `.audit/runs/20261104-193457` (local, metafopy `548759d`; `--only 'scale=' --only 'construct/ls_'`) lists these again as new: on `uni_reml` with `scale = ~ ablat` also `$va`, `$se.alpha`, `$zval.alpha`, `$pval.alpha`, `$ci.lb.alpha` and `$ci.ub.alpha` (relative 0.0002 to 0.0008; log-likelihood -12.2023666 in both, from the small-numeric item's note); on `uni_mods_year` with `scale = ~ ablat` `$ci.ub` (R 0.00181749426921627, Python 0.0018172047295845102) and 'QM(df = 1) = 0.0795, p-val = 0.7780' against '0.0793, p-val = 0.7782', with `scale = ~ alloc` the row 'intrcpt -4.8337' against '-4.8336', with `scale = ~ 0 + I(1/ablat)` the row '-73.4722  35.3727' against '-73.4724  35.3725' (also on `ls_year`); and on `construct/ls_year/optbeta=true` R's 'Test of Location Coefficients (coefficients 2:3):' where metafopy goes on to 'Model Results (Location):'.

Done: 2026-11-04 - checked each case against R 4.6.2 (metafor 5.2-1): every fit reaches R's log-likelihood to 1e-7 (`ls_bcg` variants -7.0165323 to -9.8717849, `uni_reml` -12.2023666, `uni_mods_na` -2.8010620, `uni_mods_year` -8.0233988 and -7.8420579 and -7.9073957; `ls_year` with `optbeta = TRUE` -7.6022560 against -7.6022565), with the scale estimates at other points of the flat likelihood or other numerical Hessians; none is a defect. Ledger (`src/audit/data/known.toml`): a print-diff entry for the missing test headings of `construct/ls_bcg/mods=*` and `construct/ls_year/optbeta=true`, the value-diff entry of `uni_mods*/scale=*` extended to `uni_reml` and `$ci.ub`, the print-diff entry of named rows extended to `construct/uni_*/scale=*`; `docs/differences.md` ("Refits of a location-scale model that R's optimiser leaves short"). The re-rendered run `.audit/runs/20261104-193457` (local) lists no new finding but the one-row scale tables of the printed-output item.

## Numerical Hessians and failed refits of R outside the accepted fits

Cause: as for the location-scale and GLMM fits accepted on 2026-11-04, R and metafopy reach the same maximum, but R's finite-difference Hessian, taken at a point that differs in the last digits, gives other standard errors, or cannot be inverted for some refits; or R's optimiser fails a refit that metafopy completes. The evidence is in the notes of 2026-11-04 on the selection-model item (`selmodel(type='beta')` of `trimfill_bcg`: same log-likelihood -99.049066667 and `delta`; `profile()` of `sel_bcg`: 'Error when trying to invert the Hessian') and on the multivariate item (`profile()` of `mv_wide`: R's refit fails, `ll` NA).

Fix direction: the decision of 2026-11-04 named location-scale and GLMM fits only; ask the operator whether it extends to these selection-model and multivariate cases, then add ledger entries with this evidence to `src/audit/data/known.toml` and `docs/differences.md`, or trace them further if not.

### Selection models (copied from the selection-model item)

- `$pval.delta` element 1: R 9.65330124664416e-05, Python 9.648235818601725e-05 (relative 0.00052) (1 cases; `selmodel`)
- `$se` element 0: R 0.0695218232173794, Python 0.06949089045726904 (relative 0.00044) (1 cases; `selmodel`)
- `$zval` element 0: R -2.3598482640218, Python -2.360898712835864 (relative 0.00044) (1 cases; `selmodel`)
- line 5: R '-0.1641  0.0695  -2.3598  0.0183  -0.3003  -0.0278  *', Python '-0.1641  0.0695  -2.3609  0.0182  -0.3003  -0.0279*' (3 cases; `rma`, `selmodel`)

Note 2026-11-04: the `profile` causes the gosh item carried belong here. The slice `--only vif --only dfbetas --only profile` (`.audit/runs/20261104-071144`, local) lists `[]$ci.lb$intrcpt` and `[]$ci.ub$intrcpt` element 3 with R None, Python a value, on `matrix/profile/sel_bcg`, `matrix/profile/sel_digits` and the `options/profile/sel_bcg/*` cases, and `[]$ci.lb$intrcpt` element 2 (R -0.402157171730945, Python -0.40209684929512357) and `[]$ci.ub$ablat` on `matrix/profile/sel_mods_bcg`.

### Multivariate profile (copied from the multivariate item)

Note 2026-11-04: the `profile` causes on `matrix/profile/mv_wide` that the gosh item carried belong here: the slice `.audit/runs/20261104-071144` (local) lists `[]$ll`, `[]$beta$intrcpt`, `[]$beta$log(year - 1900 + 1000)` and `[]$ci.lb`/`[]$ci.ub` of both coefficients, element 2, R None, Python a value - the same pattern as `rstudent` and `confint` here.

Done: 2026-11-04 - by decision of the operator (2026-11-04) the decision on location-scale and GLMM fits extends to these cases: R's numerical Hessian of `selmodel(type='beta')` of `trimfill_bcg` (same log-likelihood and `delta`; R's se 0.06952 with either of its optimisers, metafopy's 0.06949), R's Hessian that it cannot invert in the `profile()` refits of `sel_bcg` and `sel_digits` (and the 1e-4 interval differences of `sel_mods_bcg`), and R's failed `profile()` refit of `mv_wide`. Three entries in `src/audit/data/known.toml`, the section "Numerical Hessians of selection models and failed refits of rma_mv" in `docs/differences.md`. The re-rendered slice `.audit/runs/20261104-210502` (local, `--only selmodel --only profile`) lists no finding of these cases; the two left (the `negexp` print row of `uni_factor`) belong to the selection-model item.

## Selection models, trimfill and profile differ from R in small values and print

<!-- doc-counts: accept-start found on 2026-11-02 - a dated record, not a claim about the present -->
Found on 2026-11-02 by the whole audit `.audit/runs/20261102-223017` at metafopy `ffd5ffe` (metafor 5.2-1). `selmodel` fits differ in standard errors and tests in the fourth digit, `profile` on them gives values where R gives none, and `trimfill` gives a different `se.k0`. The run's report is local and not in
git, so its cause lines are copied below as it printed them.

Cause: not yet traced. The findings point at `src/metafopy/models/selmodel.py` and `src/metafopy/models/sel_opt.py` (convergence), `src/metafopy/methods/profile.py` and `src/metafopy/bias/trimfill.py`.

Fix direction: compare `selmodel` on bcg with R at a tighter tolerance first; then `trimfill`'s `se.k0`.

Causes, from the run's `wrong-or-missing-full.md`:

- `element #: R #   < p <= #     #   #   NA    NA    NA     NA     NA   , Python #   < p <= #` element 25: R 0.1   < p <= 0.5     2   98.1051   NA    NA    NA     NA     NA   , Python 0.1   < p <= 0.5     2   98.1050   NA    NA    NA   (5 cases; `print`)
- `$se.k0` element 0: R 2.42672899037311, Python 2.5278357875775743 (relative 0.04) (3 cases; `trimfill`)
- `$ys` element 941: R 5.43592478667369e-05, Python 5.434893707014758e-05 (relative 0.00019) [plot(sav, ylim = c(0, 50), ci = TRUE, bty = "l", seed  (2 cases; `the examples and tests of metafor`)
- `$pval.delta` element 1: R 9.65330124664416e-05, Python 9.648235818601725e-05 (relative 0.00052) (1 cases; `selmodel`)
- `$se` element 0: R 0.0695218232173794, Python 0.06949089045726904 (relative 0.00044) (1 cases; `selmodel`)
- `$zval` element 0: R -2.3598482640218, Python -2.360898712835864 (relative 0.00044) (1 cases; `selmodel`)
- `[]$ci.ub$ablat` element 2: R -0.0128066816910312, Python -0.012807994996842143 (relative 0.0001) (1 cases; `profile`)
- `element #: R #   < p <= #     #   #   NA    NA    NA     NA     NA , Python #   < p <= #` element 22: R 0.1   < p <= 0.5     2   98.1051   NA    NA    NA     NA     NA , Python 0.1   < p <= 0.5     2   98.1050   NA    NA    NA     (1 cases; `print`)
- line 5: R '-0.1641  0.0695  -2.3598  0.0183  -0.3003  -0.0278  *', Python '-0.1641  0.0695  -2.3609  0.0182  -0.3003  -0.0279*' (3 cases; `rma`, `selmodel`)
- line 1: R 'Estimated number of missing studies on the left side: 0 (SE = 2.4267)', Python 'Estimated number of missing studies on the left s (3 cases; `trimfill`)
- line 17: R '0.0037  2.1304  0.0017  0.9986  0.0000  4.1793', Python '0.0037  2.1307  0.0017  0.9986  0.0000  4.1798' (2 cases; `selmodel`)
<!-- doc-counts: accept-end -->

Note 2026-11-03: the whole audit `.audit/runs/20261103-071849` on the pinned R 4.6.2 and lme4 2.1-0 (metafopy `f040b41`) lists every cause below again; none vanished; the stale `delta.1` print-diff ledger entry of `options/selmodel/*` was removed, because the pinned R no longer shows that print difference.

Note 2026-11-04: the `profile` causes the gosh item carried belong here. The slice `--only vif --only dfbetas --only profile` (`.audit/runs/20261104-071144`, local) lists `[]$ci.lb$intrcpt` and `[]$ci.ub$intrcpt` element 3 with R None, Python a value, on `matrix/profile/sel_bcg`, `matrix/profile/sel_digits` and the `options/profile/sel_bcg/*` cases, and `[]$ci.lb$intrcpt` element 2 (R -0.402157171730945, Python -0.40209684929512357) and `[]$ci.ub$ablat` on `matrix/profile/sel_mods_bcg`.

Note 2026-11-04: re-checked on the slice `.audit/runs/20261104-105354` (local, metafopy `a7b8700`); every cause above is listed again. `selmodel(type='beta')` of `trimfill_bcg` has R's log-likelihood (-99.049066667) and `delta`, and R's `optimizer='BFGS'` gives R's se too; only the se (0.06952 against 0.06949) differs, so it is the numerical Hessian. In `profile()` of `sel_bcg` R's refits converge but R cannot invert their Hessian ('Error when trying to invert the Hessian'), so its `ci.lb`/`ci.ub` are NA where metafopy's Hessian inverts. `trimfill`'s `se.k0` is not yet traced.

Note 2026-11-04: the `selmodel` standard-error findings (`$se`, `$zval`, `$pval.delta`, the line-5 row) and the `profile` intervals where R gives none are worked in the item "Numerical Hessians and failed refits of R outside the accepted fits"; `trimfill`'s `se.k0` and the print of the step table stay here.

Note 2026-11-05: `trimfill`'s `se.k0` (and its printed SE) is accepted by decision of the operator (2026-11-05): it differs only for `trimfill()` of a trim-and-fill result (`trimfill_bcg`, estimators L0 and Q0), where each filled study ties with its mirror image in exact arithmetic and R breaks the tie by a last-bit difference of its OpenBLAS FE estimate (4 ulp; rank sum 71 in R, 75 here; `k0` agrees). Ledger entries in `src/audit/data/known.toml`, section "trimfill of a trim-and-fill result: SE of k0" in `docs/differences.md`; the slice `.audit/runs/20261105-080128` (local, `--only trimfill`) lists neither. The print of the step table, the `$ys` plot value and the `negexp` row of `uni_factor` remain.

Note 2026-11-05: the print of the step table (`98.1051` against `98.1050`, the `options/print/sel_bcg/*` cases) is accepted by decision of the operator (2026-11-05) as an optimiser stop on a flat likelihood: the third `delta` of `selmodel(type='stepfun')` on `dat.bcg` is 98.1050604 in R and 98.1050385 here; both run the ported BFGS, their first 13 likelihood evaluations agree and later ones differ by 1 to 3 ulp (SciPy's `ndtr` and `ndtri` in place of R's `pnorm` and `qnorm`), which the finite-difference gradient magnifies where no p-value falls in the second interval. Ledger entry in `src/audit/data/known.toml`, paragraph under "selmodel on a flat likelihood" in `docs/differences.md`; the slice `.audit/runs/20261105-131208` (local, `--only '*/print/sel_bcg*'`) lists no new finding. The `$ys` plot value and the `negexp` row of `uni_factor` remain.

Done: 2026-11-05 - every cause is accepted or worked elsewhere: the selmodel standard errors and the profile intervals in the item "Numerical Hessians and failed refits of R outside the accepted fits" (`f28ec07`); trimfill's `se.k0` and its print (`6a19203`); the step-table print of `sel_bcg` as an optimiser stop on a flat likelihood (`30a89e8`); the `$ys` value of `plot()` of the beta model of metafor's tests, added to the ledger entry on `scripts/misc_selmodel/*` (metafopy's log-likelihood is 5e-7 higher, -2.7924029 against -2.7924034, `delta` differs by 1.5e-5 relative and the selection function at p = 0.94 by 2e-4), and the printed `delta` row of `negexp` on `uni_factor`, a print-diff entry beside the accepted Hessian values, in this commit. The slice `.audit/runs/20261105-140443` (local, `--only selmodel --only trimfill --only profile --only sel_`, steps matrix and options) lists as new only the printed call of `update` and R's failed print of `leave1out` on `trimfill_bcg`, both causes of the item "Printed output differs from R in layout, row names and the printed call"; `.audit/runs/20261105-135933` (`--only scripts/misc_selmodel`) lists none.

## Multivariate fits differ from R in the Hessian, ranef, rstudent and confint

<!-- doc-counts: accept-start found on 2026-11-02 - a dated record, not a claim about the present -->
Found on 2026-11-02 by the whole audit `.audit/runs/20261102-223017` at metafopy `ffd5ffe` (metafor 5.2-1). `rma.mv` fits return a Hessian of a different size, `ranef` accepts what R refuses, and `rstudent` and `confint` give values where R gives `NA`. The run's report is local and not in
git, so its cause lines are copied below as it printed them.

Cause: not yet traced. The findings point at `src/metafopy/models/rma_mv.py`, `src/metafopy/methods/mv_ranef.py` and `src/metafopy/methods/mv_diagnostics.py`.

Fix direction: start with the Hessian's size (R 9, Python 4 on `mv_sp`), which decides what the other results are built on.

Causes, from the run's `wrong-or-missing-full.md`:

- R: Non-numeric argument to mathematical function (2 cases; `ranef`)
- `$hessian` length R 9, Python 4 (3 cases; `rma.mv`)
- `$vvc` length R 9, Python 4 (3 cases; `rma.mv`)
- `$sim_1` element 28: R 0.00452385962595871, Python 0.004523223001831139 (relative 0.00014) (1 cases; `simulate`)
- `[]$random` element 4: R 0.0626269108525104, Python 0.06260801509732174 (relative 0.0003) (1 cases; `confint`)
- line 3: R '2       NA     NA      NA', Python '2  -0.3409 0.4999 -0.6819' (1 cases; `rstudent`)
- line 8: R 'tau^2.3   0.0007    NA    NA', Python 'tau^2.3   0.0007 0.0002 0.0062' (1 cases; `confint`)
<!-- doc-counts: accept-end -->

Note 2026-11-03: the whole audit `.audit/runs/20261103-071849` on the pinned R 4.6.2 and lme4 2.1-0 (metafopy `f040b41`) lists every cause below again; none vanished. The `rstudent` cause (line 3) is now matched by the ledger entry of `matrix/rstudent/mv_wide`, which names line 3 where it named line 19, so a rerender no longer lists it.

Note 2026-11-04: the `profile` causes on `matrix/profile/mv_wide` that the gosh item carried belong here: the slice `.audit/runs/20261104-071144` (local) lists `[]$ll`, `[]$beta$intrcpt`, `[]$beta$log(year - 1900 + 1000)` and `[]$ci.lb`/`[]$ci.ub` of both coefficients, element 2, R None, Python a value - the same pattern as `rstudent` and `confint` here.

Note 2026-11-04: re-checked on the slice `.audit/runs/20261104-105354` (local, metafopy `a7b8700`); every cause above is listed again. In `profile()` of `mv_wide` R's refit fails at one grid point (`ll` NA) and metafopy's converges: the pattern accepted for location-scale fits on 2026-11-04, a decision that named those fits only. The Hessian of `mv_sp` (R 9 entries, metafopy 4) is a different set of parameters, not an optimiser stop point.

Note 2026-11-04: the `profile` findings of `mv_wide` (R's refit fails at one grid point) are worked in the item "Numerical Hessians and failed refits of R outside the accepted fits"; the Hessian size, `ranef`, `rstudent`, `confint` and `simulate` stay here.

Note 2026-11-05: the Hessian size (`$hessian` and `$vvc`, R 9 entries, metafopy 4, on `construct/mv_sp/optbeta=true`, `lambda1=0.5` and `lambda2=0.5`) is accepted by decision of the operator (2026-11-05) as an optimiser stop on a flat likelihood: with `optbeta` the REML likelihood of the SPEXP fit is flat in `rho`; R's `nlminb` stops at 0.0561 (-31.9135075280) and metafopy at 0.0427 (-31.9135075251), and the `rho` row of the Hessian (8.6e-7 in R, 4e-9 here) falls within `hesstol` (1.5e-8) only here, so only metafopy drops it. Ledger entry in `src/audit/data/known.toml`, section "rma_mv with struct SPEXP: the range rho and the Hessian" in `docs/differences.md`; the slice `.audit/runs/20261105-143417` (local, `--only mv_`, steps matrix and construct, re-rendered) lists as new only `confint` of `mv_gen` and `mv_wide` and `simulate` of `mv_wide`. `ranef`, `confint` and `simulate` remain.

Done: 2026-11-05 - every cause is accepted, matched or worked elsewhere: the Hessian size of `mv_sp` with `optbeta` (`cdb906c`); `rstudent` of `mv_wide` by its existing ledger entry (note of 2026-11-03); the `profile` refit of `mv_wide` in the item "Numerical Hessians and failed refits of R outside the accepted fits" (`f28ec07`); and, in this commit, `ranef(transf=transf.ilogit)`, where R stops because `ranef.rma.mv` gives a data frame to `plogis` (metafopy gives R's values for the element-wise function), the printed `NA` limits of `tau^2.3` of `confint` of `mv_gen` beside its accepted values, and `confint` and `simulate` of `mv_wide`, which stop inside R's root tolerance (both give 0.0626101223 at tol 1e-10) or carry coefficients that agree to 1.5e-6, by decision of the operator (2026-11-05). Ledger entries in `src/audit/data/known.toml`, sections "ranef() of an rma_mv fit with transf=transf_ilogit" and "rma_mv with three levels: confint() and simulate() in the fifth digit" in `docs/differences.md`. The slice `.audit/runs/20261105-151105` (local, `--only mv_`, steps matrix, options and construct) lists as new only the printed call of `update` of `mv_ks` and `mv_sp`, a cause of the item "Printed output differs from R in layout, row names and the printed call".

## Small numeric differences from R in rma, hettest and emmeans

<!-- doc-counts: accept-start found on 2026-11-02 - a dated record, not a claim about the present -->
Found on 2026-11-02 by the whole audit `.audit/runs/20261102-223017` at metafopy `ffd5ffe` (metafor 5.2-1). A few single cases differ from R in the fourth digit or in one coefficient, outside the families above. The run's report is local and not in
git, so its cause lines are copied below as it printed them.

Cause: not yet traced; each may be separate. The cases name `rma`, `hettest` and `contrast_adjust_mvt`.

Fix direction: check each case against R; ledger the ones that are rounding below the threshold with a reason, and fix the rest.

Causes, from the run's `wrong-or-missing-full.md`:

- `$ci.ub` element 1: R -0.00033139675441687, Python -0.00033145363275964915 (relative 0.00017) (2 cases; `rma`)
- `$H` element 3: R 0.978416389473902, Python 0.9791954341103023 (relative 0.0008) (1 cases; `rma`)
- `$pval` element 0: R 0.928, Python 0.927 (relative 0.0011) (1 cases; `hettest`)
- `element #: R #, Python # (relative #) [expect_equivalent(c(residuals(res)), c(dat$yi - coe` element 5: R 0.0904795669122727, Python 0.09049455961258412 (relative 0.00017) [expect_equivalent(c(residuals(res)), c(dat$yi - coef(res)))] (1 cases; `the examples and tests of metafor`)
- line 20: R '---', Python 'intrcpt' (7 cases; `rma`)
- line 5: R 'X^2(df = 12) = 5.6201, p = 0.9280', Python 'X^2(df = 12) = 5.6201, p = 0.9270' (1 cases; `hettest`)
- line 15: R 'allocrandom      -22.3482  55186.2609  -0.0004  0.9997  -108185.4320', Python 'allocrandom      -27.1962  626049.2249   0.0000   (1 cases; `rma`)
- line 2: R 'alternate - random        0.448 0.516 Inf   0.868  0.6580', Python 'alternate - random        0.448 0.516 Inf   0.868  0.6578' (1 cases; `contrast_adjust_mvt`)
- line 13: R 'intrcpt                   -0.5506  0.2503  -2.2003  0.0278  -1.0411  -0.0601  *', Python 'intrcpt                   -0.5506  0.2 (1 cases; `rma`)
- line 11: R 'intrcpt   -1.1536  2.3709  -0.4866  0.6266  -5.8005  3.4933', Python 'intrcpt   -1.1536  2.3700  -0.4867  0.6264  -5.7987  3.491 (1 cases; `rma`)
<!-- doc-counts: accept-end -->

Note 2026-11-03: the whole audit `.audit/runs/20261103-071849` on the pinned R 4.6.2 and lme4 2.1-0 (metafopy `f040b41`) lists every cause below again; none vanished and none appeared.

Note 2026-11-04: `line 20: R '---', Python 'intrcpt'` (7 cases) and the `intrcpt -0.5506` row (1 case) were the wrapping of a wide coefficient table: `metafopy.printing.fmt_table` counted a blank column of significance stars two characters wide where R counts one. Fixed with the location-scale print (`test_print_wraps_a_wide_table_as_r`); the `construct` step lists neither since (`.audit/runs/20261104-100918`, local).

Note 2026-11-04: the `rma` causes still listed by the whole `construct` run `.audit/runs/20261104-100918` (re-rendered with today's ledger) are location-scale fits: `uni_reml` with `scale = ~ ablat` (`$H`, the scale row `-1.1536 2.3709`; log-likelihood -12.2023666 in both), `uni_mods_na` with `scale = ~ alloc` (the degenerate `alloc` scale of `ls_bcg`) and `uni_mods_year` with `scale = ~ 0 + I(1|ablat)` (`$ci.ub`; see the item on `I()` reading `|` as a bitwise OR). The first two fall under the operator's decision of 2026-11-04 on location-scale fits. `hettest`, the emmeans contrast and the script residual were not re-run.

Note 2026-11-04 (correcting the note above): the case `uni_mods_year` has `scale = ~ 0 + I(1/ablat)`; case ids show `/` as `|` (`label()`, `src/audit/domains.py:116`), so it has nothing to do with the item on `I()` reading `|` as a bitwise OR (now in `DONE.md`). The `rma` causes of location-scale fits are worked in the item "Accepted location-scale differences that no ledger entry matches"; `hettest`, the emmeans contrast and the script residual stay here.

Done: 2026-11-05 - every cause is fixed, accepted or worked elsewhere: the wrapping of a wide table (`line 20`, the `intrcpt -0.5506` row) was fixed with the location-scale print (note of 2026-11-04); the `rma` causes of location-scale fits in the item "Accepted location-scale differences that no ledger entry matches"; and, in this commit, `hettest(test='lrt')` of `uni_counts`, accepted by decision of the operator (2026-11-05): the 1000 bootstrap statistics agree to 3e-15 and only the data's own statistic, compared with itself, falls 4 ulp above the observed one in R and 8 ulp below here (p 0.928 against 0.927); the printed p value of the `mvt` contrast beside its accepted value; and the residual of `rma.glmm` in metafor's `misc_residuals` test, added to the entry on the GLMM fits of metafor's tests. Ledger entries in `src/audit/data/known.toml`, section "hettest(): the data compared with itself" in `docs/differences.md`. The slices `.audit/runs/20261105-153109` (`--only hettest`), `.audit/runs/20261105-154426` (`--only emmeans/contrast_adjust`) and `.audit/runs/20261105-154513` (`--only scripts/misc_residuals`), local and re-rendered, list no new finding.

## vif() of location-scale fits differs from R with sim, reestimate and table

<!-- doc-counts: accept-start found on 2026-11-05 - a dated record, not a claim about the present -->
Found on 2026-11-04 by the slice `.audit/runs/20261104-092750` and again on 2026-11-05 by `.audit/runs/20261105-162814` (local, `--only scale= --only ls_`, options step, metafopy `e23afc5`'s parent), where every case below is listed as new. The location-scale item in `DONE.md` (2026-11-04) carried some of them in its body, but its Done line records only the fix of the `vif` print digits, and no ledger entry matches them.

- `options/vif/ls_bangert/sim=true`: `$beta$prop` element 1 R 0.282, Python 0.296; `$alpha$prop` element 1 R 0.698396793587174, Python 0.6717325227963525; `$beta$sim` element 1285 R 1.83095037872554, Python 1.0234467077414686; `$alpha$sim` element 1990 R 1.00000000064568, Python None; print line 3 R 'I(ni/100)  1.0094  0.28', Python 'I(ni/100)  1.0094  0.30'
- `options/vif/ls_year/sim=true`: `$beta$prop` element 1 R 0.998998998998999, Python 0.998; `$beta$sim` element 1152 R None, Python 1.0193929566782072
- `options/vif/ls_bcg/sim=true`: print line 6 R 'allocrandom      2.2723  0.50', Python 'allocrandom      2.2723  0.97'
- `options/vif/ls_year/reestimate=true`: print line 6 R '0.3083  0.8897', Python '0.3077  0.8898'
- `options/vif/ls_na/table=true`: print line 7 R 'intrcpt -10.4383 5.5982 -1.8646  <.1 -21.4105 0.5339     NA     NA', Python 'intrcpt -10.4383 5.5980 ...'
<!-- doc-counts: accept-end -->

Cause: not traced. Suspected (unconfirmed): the `sim` proportions and the `None` entries (a refit R kept and metafopy dropped, and the reverse) suggest the simulated refits fail or are dropped differently, as R's `nlminb` fails on the flat scale likelihoods accepted for location-scale fits on 2026-11-04; the `reestimate` and `table` rows differ in the fourth digit, as the accepted location-scale estimates do. Code: `src/metafopy/methods/ls_vif.py`. A documented difference is a lead for the `sim` cases: the docstring of `vif_rma_ls` (`src/metafopy/methods/ls_vif.py:257`) says that, unlike metafor, a model given by formulas has the columns of its model matrix permuted, not the underlying data variables, so the simulated distributions (and `prop`) of `ls_bcg`'s `alloc` dummies cannot match R's.

Fix direction: first decide whether `sim` should permute the data variables as metafor does (a change to a documented behaviour); then trace `options/vif/ls_bangert/sim=true` refit by refit against R with a fixed seed: count the refits each side drops and compare the draws they start from. Ledger what is a failure or stop point of R's optimiser under the operator's decision of 2026-11-04 on location-scale fits; fix what is a difference of metafopy's own (a draw, a dropped refit, a proportion's denominator: R's `$beta$prop` 0.998998998998999 is 998/999, metafopy's 0.998 is 998/1000).

Done: 2026-11-05 - `vif(sim=True)` of a location-scale fit given by formulas permutes the variables of the data as metafor's `.compvifsim` does, and without `seed` a serial run continues the global stream (`src/metafopy/methods/ls_vif.py`, by decision of the operator, 2026-11-05; test `test_ls_vif.py::test_sim_permutes_the_data_variables_as_r` against R on `dat.bangertdrowns2004`, `CHANGELOG.md`). That removed the `prop` differences of `ls_year` and the first draws of `ls_bangert`. What remains is accepted under the operator's decision of 2026-11-04 on location-scale fits: a refit R's `nlminb` fails (`ls_year`, iteration 153 after `set.seed(1234)`, "did not achieve convergence"; R's BFGS converges), a scale refit metafopy follows past R's stop to a NaN Hessian (`ls_bangert`), and the printed values of the accepted `ls_bcg`, `ls_year` and `ls_na` refits. Ledger entries in `src/audit/data/known.toml`, a paragraph in "Refits of a location-scale model that R's optimiser leaves short" in `docs/differences.md`; the slice `.audit/runs/20261105-221400` (local, `--only options/vif/ls_`, re-rendered) lists no new finding.

## test_large_smd_warning fails after the escalc parity tests

<!-- doc-counts: accept-start found on 2026-11-07 - a dated record, not a claim about the present -->
Found on 2026-11-07 while checking `989a03c`: `src/tests/test_escalc.py::test_large_smd_warning` fails ("DID NOT WARN") when the scoped test files run before it, and passes alone; it fails the same way on the parent commit `81df418` (changes stashed), so the fix of `989a03c` did not cause it. A watcher run (a pytest plugin checking the cache after each test) shows that `src/tests/test_escalc_parity.py::test_escalc_matches_metafor[smd_large_warn]` (the case `smd_large_warn` of `src/tests/r/generate_escalc.R:138`) computes the same `yi` from the same inputs first.
<!-- doc-counts: accept-end -->

Cause: `metafopy.effects.measures.YICHECKS` (`src/metafopy/effects/measures.py:304`, checked at `:319`) keeps, as metafor's `.chkyisize` does, the signatures of the `yi` vectors it has warned about for the whole session, and warns only once per vector. Only `test_audit8_refusals.py::test_unusually_large_smd_warns_once_per_yi_vector` clears it, so any test that expects the warning depends on no earlier test having seen the same `yi`.

Fix direction: clear `YICHECKS` before each test in an autouse fixture of `src/tests/conftest.py` (beside `wide_console`), so every test starts with R's fresh session; the clear in `test_audit8_refusals.py` then becomes redundant. Small; no spec.

Done: 2026-11-07 - the autouse fixture `fresh_yi_checks` in `src/tests/conftest.py` clears `YICHECKS` before each test, as each test starts a new R session; the clear in `test_audit8_refusals.py::test_unusually_large_smd_warns_once_per_yi_vector` is dropped. `test_escalc_matches_metafor[smd_large_warn]` followed by `test_large_smd_warning` passes, and so does the ordered run of the earlier test files, `test_escalc.py` and `test_audit8_refusals.py` (2194 passed, 6 skipped).

## Printed output differs from R in layout, row names and the printed call

<!-- doc-counts: accept-start found on 2026-11-02 - a dated record, not a claim about the present -->
Found on 2026-11-02 by the whole audit `.audit/runs/20261102-223017` at metafopy `ffd5ffe` (metafor 5.2-1). Some objects print differently from R, with no difference in their values: the call printed by `update`, row names from 0 where R starts at 1, the repr of a result where R prints its elements, and the column names of `predict`. The run's report is local and not in
git, so its cause lines are copied below as it printed them.

Cause: not yet traced. The findings point at the print methods of each result class (`src/metafopy/models/call.py` for the printed call).

Fix direction: fix them one class at a time, starting with the printed call of `update`, which affects every fitting function.

Causes, from the run's `wrong-or-missing-full.md`:

- line 2: R '1        11      1     1 1976 -0.180 0.118', Python '0         11       1      1  1976 -0.18  0.118' (2 cases; `identity`, `print`)
- line 1: R '$slab', Python "RegplotResult(ax=<Axes: xlabel='ablat', ylabel='Log Risk Ratio'>, xi=array([44.," (2 cases; `print`, `regplot`)
- line 1: R 'trial               author year tpos  tneg cpos  cneg ablat      alloc', Python 'trial                author  year  tpos  ...     (4 cases; `$<-`)
- R prints the elements under $names, Python prints the repr of a dict (1 cases; `rcalc`)
- line 2: R '1        11      1     1 1976 -0.180 0.118  1', Python '0         11       1      1  1976 -0.18  0.118   1' (1 cases; `$<-`)
- line 15: R 'X.factor.alloc.random X.factor.alloc.systematic', Python 'X.factor(alloc)random X.factor(alloc)systematic' (1 cases; `predict`)
- line 315: R '[34,] .           .           .            1e-03  6e-04  6e-04  6e-04  6e-04', Python '[34,] .           .           .          (1 cases; `vcalc`)
- line 1: R '(function (yi, vi, sei, weights, ai, bi, ci, di, n1i, n2i, x1i,', Python "rma_uni(yi='yi', vi='vi', data=<EscalcFrame>)" (12 cases; `update`)
- line 1: R '(function (yi, V, W, mods, data, slab, subset, random, struct = "CS",', Python "rma_mv(yi='yi', V='vi', data=<DataFrame>, random= (2 cases; `update`)
- line 1: R 'print failed: argument must be coercible to non-negative integer', Python 'estimate     se    zval   pval   ci.lb   ci.ub         (6 cases; `leave1out`)
- line 1: R 'selmodel.rma.uni(x = list(b = -0.714532348365101, beta = -0.714532348365101,', Python "selmodel(x=<RMAResult REML k=13 p=1>, type (1 cases; `update`)
- line 1: R '(function (ai, bi, ci, di, n1i, n2i, data, slab, subset, add = 1/2,', Python "rma_peto(ai='tpos', bi='tneg', ci='cpos', di='cneg' (1 cases; `update`)
- line 1: R '(function (ai, bi, ci, di, n1i, n2i, x1i, x2i, t1i, t2i, measure = "OR",', Python "rma_mh(ai='tpos', bi='tneg', ci='cpos', di='cn (1 cases; `update`)
- line 1: R '(function (ai, bi, ci, di, n1i, n2i, x1i, x2i, t1i, t2i, xi,', Python "rma_glmm(ai='tpos', bi='tneg', ci='cpos', di='cneg', measu (1 cases; `update`)
<!-- doc-counts: accept-end -->

Note 2026-11-03: the whole audit `.audit/runs/20261103-071849` on the pinned R 4.6.2 and lme4 2.1-0 (metafopy `f040b41`) lists every cause below again; none vanished and none appeared.

Note 2026-11-04: from the location-scale item (now in `DONE.md`): `predict()` of `ls_na` with a named `newscale` prints the row name `1` where R prints `year` (`options/predict/ls_na/newscale={"$named":{"ablat":30,"year":1960}}`, `.audit/runs/20261104-092750`, local).

Note 2026-11-04: a print defect found by the construct run `.audit/runs/20261104-193457` (local, metafopy `548759d`): a scale model with one coefficient other than the intercept (`scale = ~ 0 + ablat`, `~ 0 + I(1/ablat)`, on `uni_reml`, `uni_mods`, `uni_na`, `uni_mods_na`, `uni_mods_year`, `uni_factor`, `uni_counts`, `ls_bcg`, `ls_year` and `ls_na`) prints the row without a name in R (R '-0.0338  0.0167  -2.0262  0.0427  -0.0664  -0.0011  *', Python 'ablat   -0.0338  0.0167  ...'). R's `print.rma.uni` prints any one-row scale table as a vector (`if (nrow(res.table) == 1L)`); `src/metafopy/models/rma_ls_print.py` drops the name only for an intercept-only scale model (`res.Z_int_only`). Start here: one condition, then the printed call of `update`.

Note 2026-11-05: the one-row scale table now prints without a row name for any one-row scale model (`src/metafopy/models/rma_ls_print.py`, `test_rma_ls.py::test_print_one_row_scale_table_without_a_name`), as R's `print.rma.uni` does; the slice `.audit/runs/20261105-162814` (local, `--only scale= --only ls_`, steps construct, matrix and options, re-rendered) lists none of those row names. Its fourth-digit print of `uni_mods_year` with `scale = ~ 0 + I(1/ablat)`, which the row name hid, is the accepted value-diff of the `construct/uni_mods*/scale=*` entry and has a print entry beside it. The printed call of `update` and the `predict` row name of `ls_na` remain.

Note 2026-11-06: the printed call of `update(evaluate=FALSE)` (every `options/update/*/evaluate=false` case) is accepted as by design by decision of the operator (2026-11-05): metafopy's call prints in Python syntax, and R's side is a harness artefact (`src/audit/r/common.R`, `run_call`, builds each fit with `do.call()` on the function object, so R's call deparses as the function source). Ledger entry in `src/audit/data/known.toml`, section "update(evaluate=False) returns a Python call" in `docs/differences.md`; re-rendered, `.audit/runs/20261105-151105` and `20261105-162814` list none. The `predict` row name of `ls_na`, R's failed print of `leave1out` and the other causes above remain.

Note 2026-11-06: fixed the `predict` row name of `ls_na` (a named `newscale` of a model with one scale predictor names each prediction by its element, `src/metafopy/methods/ls_predict.py`, `test_rma_ls.py::test_predict_names_rows_by_a_named_newscale`) and the `predict` column names of `addx=True` (line 15, `X.factor.alloc.random`: the print applies R's `make.names` as `data.frame` does, `src/metafopy/methods/predict.py`, `test_audit4_predict.py::test_print_of_addx_uses_r_column_names`); the slice `.audit/runs/20261106-081449` (local, `--only predict/`, steps matrix and options) lists no new finding. R's failed print of `leave1out`, the row names from 0, `regplot`, `$<-`, `rcalc` and `vcalc` remain.

Note 2026-11-06: the fix direction's starting point, the printed call of `update`, is settled (accepted as by design, note above). Work the causes that remain in this order: R's failed print of `leave1out` under `na.action="na.fail"` (`uni_reml`, `uni_na`, `mh_bcg`, `peto_bcg`, `trimfill_bcg`, `uni_counts`), the `escalc` data-frame print of `$<-` (its header on `es_bcg`, `es_bcg_na`, `es_slab` and `es_include`, rows from 0 on `ks_dat`), the `regplot` result (`RegplotResult` in `src/metafopy/plot/regplot.py` has no print of its own), `rcalc(simplify=FALSE)`, and line 315 of `vcalc(sparse=TRUE)`. Each is a print method of its own.

Note 2026-11-06: R's failed print of `leave1out` under `na.action="na.fail"` is accepted as an error of metafor's own code (the precedent of `ranef(transf=transf.ilogit)`, decided by the operator 2026-11-05): `leave1out.rma.uni`, `.rma.mh` and `.rma.peto` set `slab` only under `na.omit`, `na.exclude` or `na.pass`, so `print.list.rma` stops in `seq_len(slab.pos - 1)`; the values agree. Ledger entry in `src/audit/data/known.toml`, section "leave1out() under options(na.action = "na.fail")" in `docs/differences.md`; the slice `.audit/runs/20261106-233214` (local, `--only leave1out`, options step) lists no new finding and the six cases as known. The `escalc` print of `$<-`, `regplot`, `rcalc` and `vcalc` remain.

Note 2026-11-07: fixed the `escalc` data-frame print of `$<-` and of `ks_dat` (the 2026-11-02 causes "line 1: R 'trial ...'" of `$<-` on `es_*`, and "line 2: R '1        11 ...'" of `identity`, `print` and `$<-` on `ks_dat`): a copy of an `EscalcFrame` kept no class and printed as a pandas frame, and `datasets.load()` gave the datasets metadat ships as `escalc` objects as plain frames. `EscalcFrame.copy()` now returns an `EscalcFrame` (`src/metafopy/core/labelled.py`), and `load()` returns one for those datasets, their `digits` by kind as a mapping (`src/metafopy/datasets/base.py`); tests `test_datasets.py::test_escalc_dataset_prints_as_r`, `::test_escalc_dataset_keeps_digits_by_kind` and `test_harness_pycall.py`. The slice `.audit/runs/20261107-071518` (local, `--only '$<-' --only ks_dat --only identity`, matrix step) lists no new finding. `regplot`, `rcalc` and `vcalc` remain.

Note 2026-11-07: the print of `regplot()`'s result (`matrix/print/regplot_mods`, `construct/regplot_mods`) is accepted as by design by decision of the operator (2026-11-07): metafor has no print method for a `regplot` object, so R's side is `print.default` of the list `regplot()` returns invisibly, and its `ids` and `order` are 1-based where metafopy's are 0-based; the values agree. Ledger entry in `src/audit/data/known.toml`, section "regplot() returns a RegplotResult" in `docs/differences.md`; the slice `.audit/runs/20261107-082805` (local, `--only regplot`, steps matrix and construct) lists no new finding and both cases as known. `rcalc` and `vcalc` remain.

Note 2026-11-07: fixed the print of `rcalc(simplify=FALSE)` (the 2026-11-02 cause "R prints the elements under $names, Python prints the repr of a dict"): an element that is itself one of R's lists prints under its own tag, as `print.default` does (`list_text` and the `RList` protocol in `src/metafopy/core/labelled.py`), `RCalcResult` prints as its list of `dat` and `V`, and `simplify=False` returns a `NamedList` (`src/metafopy/methods/rcalc.py`); test `test_vcalc.py::test_rcalc_without_simplify_prints_as_r_list` against R's lines. The slice `.audit/runs/20261107-084933` (local, `--only rcalc`, standalone step, 16 cases) lists no finding. Line 315 of `vcalc(sparse=TRUE)` remains.

Done: 2026-11-07 - every cause is fixed or accepted: the printed call of `update(evaluate=False)` accepted as by design (`35700fb`); the `predict` row and column names (`5ea8c81`); R's failed print of `leave1out` under `na.action="na.fail"` accepted as an error of metafor's own code (`81df418`); the `escalc` print of `$<-` and of `ks_dat` (`989a03c`); the `regplot` print accepted as by design (`6d97542`); `rcalc(simplify=FALSE)` (`a5dc72a`); and, in this commit, line 315 of `vcalc(sparse=TRUE)`: the sparse print takes R's scientific notation per column and Matrix's `formatSparseM` alignment (`src/metafopy/core/labelled.py`, test `test_vcalc.py::test_sparse_vcalc_prints_scientific_columns_as_r`); the print of the case now equals R's line for line. The slice `.audit/runs/20261107-091529` (local, `--only vcalc`, standalone step, 19 cases) lists no finding.

## rma_uni raises ZeroDivisionError for an equal-effects fit when every effect is identical

Found on 2026-11-12 by the property tests of the correctness-tests task list (Task 10, location and scale invariance).
`metafopy.rma_uni(yi=[0, 0, 0, 0], vi=[0.1, 0.2, 0.3, 0.4], method='EE')` stops with `ZeroDivisionError` at
`src/metafopy/models/rma_uni.py` in the heterogeneity block (`I2 = max(0.0, 100 * (QE - (k - p)) / QE)`), because `QE` is 0. The same holds for
`FE` and `CE`. R metafor evaluates the same line in floating point, where `(0 - (k - p)) / 0` is `-Inf` and `max(0, -Inf)` is 0, so `I2` is 0 there.

Fix direction: give `I2` the value 0 when `QE` is 0 (as R does), keep `H2 = QE / (k - p)`, and add a regression test with identical effects for each
of `EE`, `FE` and `CE`. Check the random-effects branch and `rma_mh`, `rma_peto` for the same division.

Spec: none (small item); tasks: `agents/tasks/rma-uni-zero-q/tasks-1.md`.

Done: 2026-11-14, agents/tasks/rma-uni-zero-q/tasks-1.md

## confint type "ht" of a REML fit centres on the fit's H2, not on H from Q

Found on 2026-11-12 by the correctness tests (case `confint.ht.reml.bcg.none` in `src/tests/correctness/cases/inference.toml`, strict expected failure);
the user answered *follow the reference* on 2026-11-12 (`agents/specs/correctness-tests/mismatches.md`, Answers).
Higgins and Thompson (2002, equations 24 and 25), and Borenstein et al. (2009, equations 16.14 to 16.19), build the interval on `ln H` with H from
`Q = (k - 1) H^2`. For `dat.bcg` log risk ratios the tau2 interval is 0.19972 to 0.47038. The `ht` branch of `src/metafopy/methods/confint.py` centres on
`H2` of the fit (12.856 under REML against `Q / (k - 1)` = 12.686), giving 0.20274 to 0.47703. R metafor 5.2-1 gives the same as metafopy
(`confint.rma.uni` centres on `log(x$H2)`), so with DL, where the two agree, there is no difference.

Fix direction: centre on `H = sqrt(Q / (k - 1))` for every method; flip the case to `status = "pass"` and drop its `reason`; mark the R parity
fixture value `ht_ci` in `src/tests/reference/extras/rma_uni_help.json` (read by `test_confint_types` in `src/tests/test_rma_uni_help.py`) as differing
for the reason; add a `src/audit/data/known.toml` entry so `bin/metafor-audit.sh` accepts the difference; add the section "Where metafor departs from its
reference" to `docs/differences.md` (the heading does not exist yet), naming this interval.

Spec: none (small item); tasks: `agents/tasks/confint-ht-centre/tasks-1.md`.

Done: 2026-11-14, agents/tasks/confint-ht-centre/tasks-1.md

## The correctness harness cannot check exp(beta), prediction intervals or test-based tau2 and I2 intervals

Found on 2026-11-12 by Task 14 of the correctness-tests task list (`agents/tasks/correctness-tests/tasks-1.md`), recorded in
`agents/specs/correctness-tests/mismatches.md` under "Harness limits left for later". `expect` in a case compares a value fetched from the result by
key (`fetch` and `check_case` in `src/tests/correctness/cases.py`), so a value a source prints on another scale or that no single result attribute holds
cannot be a case: the printed pooled ratios of Mantel and Haenszel (1959, R = 10.68) and Yusuf et al. (1985, pooled odds ratios) were left out, and so
were prediction intervals and the test-based tau2 and I2 intervals of Higgins and Thompson (2002) and Borenstein et al. (2009).

Fix direction: add `check` functions (the `"<test module>.<function>"` form `parse_case` already accepts) for a back-transformed estimate, for
`predict` intervals and for the `confint` I2 and H2 bounds, then write the published cases the supplied sources in `/Users/simonb/src/metafopy papers`
support.

Spec: none (small item); tasks: `agents/tasks/correctness-harness-checks/tasks-1.md`.

Done: 2026-11-14, agents/tasks/correctness-harness-checks/tasks-1.md

## QE and the moment tau2 estimators centre yi in models without an intercept

Found on 2026-11-12 while writing the location-scale correctness spec (`agents/specs/correctness-location-scale/spec.md`, Implementation step 3); the
user answered *file it and fix it in this order* on 2026-11-13 (`agents/reviews/order-correctness-follow-ups-specs.md`, D1). R metafor 5.2-1 centres
`yi` once in `rma.uni` (`ymci <- scale(yi, center = TRUE, scale = FALSE)`) and uses it for QE and for the residual sums of squares of the tau2
estimators. `y' P y` is unchanged by the centring only when the column space of X holds the constant, so the result is Cochran's Q only for a model
with an intercept. metafopy ports it: `ymc = yi - yi.mean()` in `src/metafopy/models/tau2.py` (`estimate_tau2`, then every `ymc @ P @ ymc`, the QE
root-finding and the likelihoods), in the heterogeneity block of `src/metafopy/models/rma_uni.py` and in `src/metafopy/models/rma_ls_fit.py`. Measured
on 2026-11-12 on `dat.bangertdrowns2004` with `mods = ni/100` and `intercept=False`: QE is 95.742 in metafopy and in metafor, against Cochran's `y' P y`
of 135.998; the DerSimonian-Laird tau2 is 0.0384 in metafopy, against 0.0701 from the same formula with Cochran's Q. The other estimators were not
measured.

Fix direction: use `yi` itself, not `ymc`, in each quadratic form and likelihood (exact with an intercept as well, so only `intercept=False` fits
change); add a derived correctness case for QE and each moment estimator on the model above, and a property case that QE with an intercept is unchanged;
mark the R parity fixtures that hold a no-intercept QE or tau2 as differing; add a `src/audit/data/known.toml` entry, and name the difference in
`docs/differences.md` under "Where metafor departs from its reference" (the section the `ht` item above adds).

Spec: none (small item); tasks: `agents/tasks/qe-no-intercept/tasks-1.md`.

Done: 2026-11-14, agents/tasks/qe-no-intercept/tasks-1.md

## Extend the correctness tests beyond the core models

Found on 2026-11-12 while reviewing `TODO.md`: the correctness-tests spec (`agents/specs/correctness-tests/spec.md`, introduction) covers `escalc`,
`rma_uni`, `rma_mh` and `rma_peto`, and says "Later specs extend the same harness to `rma_mv`, `rma_glmm`, `rma_ls`, the bias methods, `selmodel` and
`robust`." No such spec exists yet, so those functions are checked only against R metafor, not against their defining references.

Fix direction: one spec per area with `/specdev`, each listing its defining references, the sources to fetch or ask the user for, and its coverage items in
`src/tests/correctness/test_coverage.py`; do the harness item above first, since several of these areas report back-transformed or interval values.

Spec: `agents/specs/correctness-mv-robust/spec.md`; tasks: `agents/tasks/correctness-mv-robust/tasks-1.md`. Spec:
`agents/specs/correctness-glmm/spec.md`; tasks: `agents/tasks/correctness-glmm/tasks-1.md`. Spec: `agents/specs/correctness-location-scale/spec.md`;
tasks: `agents/tasks/correctness-location-scale/tasks-1.md`. Spec: `agents/specs/correctness-publication-bias/spec.md`; tasks:
`agents/tasks/correctness-publication-bias/tasks-1.md`.

Done: 2026-11-15, agents/specs/correctness-mv-robust/spec.md, agents/specs/correctness-glmm/spec.md, agents/specs/correctness-location-scale/spec.md and agents/specs/correctness-publication-bias/spec.md

## No audit entries record the no-intercept QE and tau2 difference

<!-- doc-counts: accept-start found on 2026-11-15 - a dated record, not a claim about the present -->
Found on 2026-11-15 by a TODO review. The item "QE and the moment tau2 estimators centre yi in models without an intercept" in `DONE.md` asked for a
`src/audit/data/known.toml` entry; Task 3 of `agents/tasks/qe-no-intercept/tasks-1.md` ran the audit on `construct/*/intercept=false` only and added
none. Task 14 of `agents/tasks/correctness-location-scale/tasks-1.md` then found that `vif(reestimate=True)` refits without an intercept, so its values
differ from R by design (recorded in `docs/differences.md`, "QE and tau2 of a model without an intercept"), and notes "No `known.toml` entry: R metafor
is not installed here, so the audit cases could not be run to name them". `known.toml` has no entry for the change; fits written as formulas with
`- 1` (the `"~ ablat - 1"` domain in `src/audit/data/domains.toml`) may differ too. Not yet confirmed by an audit run.
<!-- doc-counts: accept-end -->

Fix direction: run `bin/metafor-audit.sh` in a session with R metafor 5.2-1, and add a `known.toml` entry, citing the `docs/differences.md` section,
for each finding the no-intercept change explains (the `vif` reestimate options, no-intercept and `- 1` fits); fix any other finding as its own item.

Spec: none (small item); tasks: `agents/tasks/audit-no-intercept/tasks-1.md`.

Done: 2026-11-15, agents/tasks/audit-no-intercept/tasks-1.md

## The fail-safe N root search rounds up one too far on a step function

<!-- doc-counts: accept-start found on 2026-11-15 - a dated record, not a claim about the present -->
Found on 2026-11-15 by the cases `bias.fsn.egger2001.rosenthal.fisher` and `bias.fsn.egger2001.general.target` in `src/tests/correctness/cases/bias.toml`
(`agents/specs/correctness-publication-bias/mismatches.md`); the user answered *follow the reference* on 2026-11-15. Becker's Fisher criterion first
holds at N = 48 (p = 0.0541; at N = 47 p = 0.0493) and metafopy gives 47; the average effect of the General type first reaches the target at N = 116 and
metafopy gives 117. R metafor 5.2-1 gives metafopy's 47 and 117 (run by the operator session on 2026-11-15), so the difference is metafor's too.
<!-- doc-counts: accept-end -->

Cause: `fsn` finds the root of a function of N with `metafopy.core.zeroin.uniroot` (`src/metafopy/bias/fsn.py`, the `Rosenthal` and `General` branches),
treating N as a real number, but the statistic is a step function of `int(N)` (`fsn_fisher` takes `int(fsnum)`; the General refit uses floor(N) studies), so
the root search stops just above or below a step and the result is rounded up.

Fix direction: search the integers (`formulas.smallest_integer` in `src/tests/correctness/formulas.py` is the reference search), resolve the General
step before rounding, then set the two cases to `pass`. Mark the R parity fixtures that hold these values as differing, add the `src/audit/data/known.toml`
entries, and add the difference to `docs/differences.md` under "Where metafor departs from its reference". A change to `src/metafopy/` goes through a
spec first, or a small task list if the fix is local.

Spec: none (small item); tasks: `agents/tasks/fsn-integer-search/tasks-1.md`.

Done: 2026-11-15, agents/tasks/fsn-integer-search/tasks-1.md

## The truncest estimate stops at a local maximum of a step-function likelihood

<!-- doc-counts: accept-start found on 2026-11-15 - a dated record, not a claim about the present -->
Found on 2026-11-15 by the case `selmodel.truncest.bangertdrowns2004` in `src/tests/correctness/cases/selmodel.toml`
(`agents/specs/correctness-publication-bias/mismatches.md`); the user answered *follow the reference* on 2026-11-15. On `dat.bangertdrowns2004`
metafopy gives beta 0.26491, tau2 0.054216, delta 1.42227, truncation point 0.27073 and ll -17.7909; the maximum of the likelihood
(`formulas.truncation_loglik`) gives beta 0.27598, tau2 0.054737, delta 1.48969, truncation point 0.20001 and ll -17.7406. R metafor 5.2-1 gives
metafopy's values (operator session, 2026-11-15), so it stops at the same local maximum.
<!-- doc-counts: accept-end -->

Cause: the likelihood is a step function of the truncation point with a jump at each observed effect, so a gradient search stops inside one piece
(`type == 'truncest'` in `src/metafopy/models/selmodel.py`).

Fix direction: search each stretch between observed effects and keep the best, then set the case to `pass`. Mark the R parity fixture that holds a
`truncest` fit as differing, add the `src/audit/data/known.toml` entry, and add the difference to `docs/differences.md` under "Where metafor departs from
its reference". A change to `src/metafopy/` goes through a spec first, or a small task list if the fix is local.

Spec: none (small item); tasks: `agents/tasks/truncest-piecewise-search/tasks-1.md`.

Done: 2026-11-15, agents/tasks/truncest-piecewise-search/tasks-1.md

## The CM.EL information is taken by finite differences of the exact likelihood

Both findings below share one cause: for `rma_glmm(model='CM.EL')`, metafopy takes the Hessian of the exact conditional (non-central hypergeometric)
likelihood by finite differences, as R metafor does (`src/metafopy/models/glmm_fit.py`, `invert_hessian` and the `hesspack` options), while the
correctness formulas (`src/tests/correctness/glmm_formulas.py`) use its analytic information. The standard error of the pooled log odds ratio (first
finding) and the Wald statistic of the saturated model, `QE_Wld` (second finding), both come from that numerical Hessian. Consolidated on 2026-11-15 by a
TODO review.

Fix direction: compute the analytic information of the exact conditional likelihood once and use it for both the `FE` standard error and the saturated
model's `QE_Wld`; then settle the `ML` standard error as the first finding says. Each finding's own fix direction lists the cases, the R parity fixtures,
the `known.toml` entries and the `docs/differences.md` entry it needs. A change to `src/metafopy/` goes through a spec first.

### The CM.EL standard error of the log odds ratio differs from the observed information of the exact likelihood

<!-- doc-counts: accept-start found on 2026-11-14 - a dated record, not a claim about the present -->
Found on 2026-11-14 by the `rma_glmm` correctness cases (`agents/specs/correctness-glmm/mismatches.md`, decision D1); the user answered *follow the
reference* for the `FE` fits and *investigate* for the `ML` fits on 2026-11-14. The coefficients and `tau2` of `rma_glmm(model='CM.EL')` agree with the
formulas of `src/tests/correctness/glmm_formulas.py` (van Houwelingen et al. 1993); only the standard error disagrees.

### FE fits: follow the reference

Cases `glmm.fit.or.cm.el.fe.{nielweise2007,collins1985a,jackson2018.pneumonia}.se` in `src/tests/correctness/cases/glmm.toml`, tolerance 1e-6, each a
strict expected failure. metafopy / formulas / R metafor 5.2-1: `dat.nielweise2007` 0.22403812 / 0.22403482 / 0.22403498; `dat.collins1985a`
0.09940439 / 0.09955789 / 0.09952917; the pneumonia outcome of Jackson et al. (2018) 0.25175750 / 0.25175350 / 0.25174661. The `FE` information of the
exact conditional likelihood is analytic (the sum of the conditional variances), and metafopy is furthest from it, 1.5e-3 relative on
`dat.collins1985a`.

### ML fits: investigate

Cases `glmm.fit.or.cm.el.ml.{nielweise2007,collins1985a,jackson2018.pneumonia}.se`, tolerance 1e-5, `int_rel_tol` 1e-10, each a strict expected
failure. metafopy / formulas / R metafor: 0.35126655 / 0.35104033 / 0.35110612; 0.13635527 / 0.13638548 / 0.13648151; 0.88813349 / 0.88810230 /
0.88812403. The formulas use a finite-difference Hessian of the exact marginal likelihood, as does R metafor (`numDeriv`), and the three values disagree
with one another, so which is nearest the true observed information is not known.
<!-- doc-counts: accept-end -->

Fix direction: find the standard error code for `CM.EL` in `src/metafopy/models/glmm_fit.py`; make the `FE` standard error the analytic information of
the exact conditional likelihood, then set the three `FE` cases to `pass`. For `ML`, compare the Hessian with a step-size sweep and a higher-order
difference, decide which value is nearest, then either change metafopy or accept the difference with its reason. Mark the R parity fixtures that hold a
`CM.EL` standard error as differing, add the matching `src/audit/data/known.toml` entries, and add the difference to `docs/differences.md` under "Where
metafor departs from its reference". A change to `src/metafopy/` goes through a spec first, or a small task list if the fix is local.

### The CM.EL saturated-model Wald statistic QE_Wld is ill-conditioned

<!-- doc-counts: accept-start found on 2026-11-14 - a dated record, not a claim about the present -->
Found on 2026-11-14 by the case `glmm.heterogeneity.qe-wld.cm.el.fe.bcg` (`agents/specs/correctness-glmm/mismatches.md`, decision D2); the user
answered *follow the reference* on 2026-11-14. For `dat.bcg`, `OR`, `CM.EL`, `FE`, `QE_Wld` is 191.71241948 in metafopy, 163.08947856 in the formulas
(Wald statistic of the study coefficients of the saturated exact-likelihood fit with the analytic information of the non-central hypergeometric
likelihood; `saturated_fits` in `src/tests/correctness/glmm_formulas.py`) and 268.5989693 in R metafor 5.2-1. The same statistic agrees between the
formulas, metafopy and R metafor for `CM.AL` (147.906) and `UM.FS` (163.165), and `QE_LRT` of `CM.EL` is 176.8738393 in all three.
<!-- doc-counts: accept-end -->

Metafopy takes the Hessian of the saturated `CM.EL` model by finite differences of a noisy objective, as R does; the `src/audit/data/known.toml` entries
for `*/glmm_cm*` record it as a difference from R.

Fix direction: compute the information of the saturated `CM.EL` fit analytically, as the formulas do, and set the case to `pass`. Mark the R parity
fixtures that hold `QE_Wld` of `CM.EL` as differing, update the `known.toml` entries for `*/glmm_cm*` and add the difference to `docs/differences.md`
under "Where metafor departs from its reference".

Spec: `agents/specs/cm-el-information/spec.md`; tasks: `agents/tasks/cm-el-information/tasks-1.md`.

Done: 2026-11-15, agents/specs/cm-el-information/spec.md, agents/tasks/cm-el-information/tasks-1.md

## The location-scale identity-link fit stops about 1e-5 short of the maximum

<!-- doc-counts: accept-start found on 2026-11-15 - a dated record, not a claim about the present -->
Found on 2026-11-15 by the location-scale correctness cases (`agents/specs/correctness-location-scale/mismatches.md`, item `ls_identity_opt`); the user
answered *follow the reference* on 2026-11-15. The strict expected failures `ls.fit.{ML,REML}.identity.{bd,bcg}` and
`property.ls.fit.{ML,REML}.identity.{bd,bcg}` in `src/tests/correctness/cases/location_scale.toml`, and `property.ls.links.{ML,REML}.bd` (the
identity-link and log-link fits of one two-group scale model span the same variances), show that the identity-link `alpha` differs from the independent
reference (`formulas.ls_reference_fit`) by about 1e-5 relative (tolerance 1e-6) and the log-likelihood by 1e-8 to 2e-7 (tolerance 1e-9). On
`dat.bangertdrowns2004` with `imag` in both parts the ML log-likelihood is -17.058054743801 in metafopy against -17.058054672888 in the reference; on
`dat.bcg` with `ablat` in both parts, -7.139288984088 against -7.139288817730. The reference ends higher in all four fits and satisfies
`Z alpha >= 0`. The log-link fits agree to better than 1e-9. metafor's own identity-link values are not on record: no parity fixture in
`src/tests/reference/phase5/location_scale.json` fits these models.
<!-- doc-counts: accept-end -->

Suspected cause (not confirmed): `constr_optim` in `src/metafopy/models/rma_ls_opt.py` is a port of R's `constrOptim` (adaptive log barrier around
Nelder-Mead), which stops at its own convergence tolerance, and metafopy's identity-link path in `src/metafopy/models/rma_ls_fit.py` takes the result
without a final polish.

Fix direction: polish the identity-link optimum, for example by a final Newton or BFGS step on the analytic score inside the feasible region, then set
the ten cases to `pass`. Mark the R parity fixtures that hold an identity-link fit as differing at the 1e-4 level `src/tests/test_rma_ls.py` accepts,
add the matching `src/audit/data/known.toml` entries, and add the difference to `docs/differences.md` under "Where metafor departs from its
reference". A change to `src/metafopy/` goes through a spec first, or a small task list if the fix is local.

Spec: none (small item); tasks: `agents/tasks/ls-identity-polish/tasks-1.md`.

Done: 2026-11-16, agents/tasks/ls-identity-polish/tasks-1.md

## The location-scale profile-likelihood intervals of the scale coefficients are not crossings where the profile is flat

<!-- doc-counts: accept-start found on 2026-11-15 - a dated record, not a claim about the present -->
Found on 2026-11-15 by the location-scale correctness cases (`agents/specs/correctness-location-scale/mismatches.md`, items `ls_plci_bcg` and
`ls_plci_vl2022`); the user answered *follow the reference* for both on 2026-11-15. metafopy's profile-likelihood bounds for a scale coefficient
(`confint` of `rma_uni(..., scale=)`, `src/metafopy/methods/ls_profile.py` and `src/metafopy/methods/ls_confint.py`) differ from the independent
reference `formulas.ls_profile_bounds` (a root of `2 (ll_max - ll_j(a)) = chi2_{1, 0.95}`, the other alpha re-maximised at each `a`) and from the
printed values of Viechtbauer and Lopez-Lopez (2022), which were computed with metafor.
<!-- doc-counts: accept-end -->

### dat.bcg scale intercept, ML and REML

<!-- doc-counts: accept-start found on 2026-11-15 - a dated record, not a claim about the present -->
Cases `ls.confint.scale.ML.bcg` and `ls.confint.scale.REML.bcg` in `src/tests/correctness/cases/location_scale.toml`, strict expected failures (the
same check passes on `dat.bangertdrowns2004`). Log link, `ablat` in both parts, alpha.1 the intercept. ML lower bound: reference `nan` (not crossed
within 20 standard errors), metafopy -23.309450; ML upper 1.803009 against 1.022354; REML upper 3.402673 against 3.286219 (REML lower agrees,
-16.010862). At a = 1.0 the reference profile gives 3.04, below the 3.84 cut-off, so metafopy's ML upper bound lies where the profile has not crossed.
<!-- doc-counts: accept-end -->

### Viechtbauer and Lopez-Lopez (2022) Tables 1 and 2

<!-- doc-counts: accept-start found on 2026-11-15 - a dated record, not a claim about the present -->
Cases `published.vl2022.table1.plci.size` and `published.vl2022.table2.plci.soc`, strict expected failures; the bounds metafopy does reproduce are in
the passing `published.vl2022.table1.plci` and `published.vl2022.table2.plci`. Table 1 sample size lower bound: paper -7.159, metafopy -5.93003,
reference -7.159061 (so a metafopy defect, not a misprint). Table 1 social sciences vs. math: paper `< -10` and `> 10`, metafopy -3.61002 and 4.41224,
reference no crossing. Table 2 social sciences vs. math: upper bound paper 7.700, metafopy 5.72067; lower paper `< -10`, metafopy -4.68066. The
Table 2 reference fit does not converge, so no independent value was computed there.
<!-- doc-counts: accept-end -->

Suspected cause (not confirmed): where the profile is flat, the refit of the other coefficients at a fixed `a` ends at a lower log-likelihood than the
reference's (which starts from two points, one keeping the fitted line of `Z alpha`), so the root search stops before the true crossing. Read
`src/metafopy/methods/ls_profile.py` for the starting values and the bracket.

Fix direction: refit the profile as metafor and the reference do, starting from the fitted line and re-maximising from more than one start, then set the
four cases to `pass`. Check metafor's `confint` on the Table 2 model to read the bound the paper prints. Mark the R parity fixtures that hold a
location-scale profile interval as differing where they do, add the matching `src/audit/data/known.toml` entries, and add the difference to
`docs/differences.md` under "Where metafor departs from its reference". A change to `src/metafopy/` goes through a spec first, or a small task list
if the fix is local.

Spec: none (small item); tasks: `agents/tasks/ls-profile-crossings/tasks-1.md`.

Done: 2026-11-16, agents/tasks/ls-profile-crossings/tasks-1.md

## A precision measure on a step-function selection model makes the likelihood not a density

<!-- doc-counts: accept-start found on 2026-11-15 - a dated record, not a claim about the present -->
Found on 2026-11-15 by the cases `selmodel.prec.{sei,vi,ninv,sqrtninv}.bangertdrowns2004` in `src/tests/correctness/cases/selmodel.toml`
(`agents/specs/correctness-publication-bias/mismatches.md`); the user answered *investigate* on 2026-11-15. With `type='stepfun'` and `prec` set,
metafopy gives beta 0.13780 (`sei`), 0.16908 (`vi`), 0.16769 (`ninv`) and 0.13711 (`sqrtninv`); the maximum of the density with weights `delta[j] /
preci` gives beta 0.10569 and ll -17.4217 for each. R metafor 5.2-1 gives metafopy's values (operator session, 2026-11-15), and warns that the
combination is undocumented and experimental.
<!-- doc-counts: accept-end -->

Cause: metafopy, like metafor, normalises the first interval with weight 1 but weights the observed p-value by `delta[0] / preci`, so the likelihood is
not a density and its maximum moves with the precision measure. The consistent likelihood makes `prec` a no-op, so neither is the intended model.

Fix direction: decide whether `selmodel` rejects the combination with an `InputError`, or defines it from a source (none found for step functions). Then
set the four cases to `pass` or exempt them with the decision, mark the `hack_stepfun_sei` R parity fixture as differing if the behaviour changes, and
name the decision in `docs/differences.md` under "Where metafor departs from its reference". A change to `src/metafopy/` goes through a spec first.

Spec: `agents/specs/selmodel-prec-stepfun/spec.md`; tasks: `agents/tasks/selmodel-prec-stepfun/tasks-1.md`.

Done: 2026-11-16, agents/specs/selmodel-prec-stepfun/spec.md (option (a), reject with InputError, answered 2026-11-15 in agents/reviews/order-numerical-fixes-specs.md, D3), agents/tasks/selmodel-prec-stepfun/tasks-1.md

## Whether R metafor's SJIT converges on the scaled scale-invariance data was never checked

<!-- doc-counts: accept-start found on 2026-11-15 - a dated record, not a claim about the present -->
Found on 2026-11-15 by a TODO review. Task 13 of `agents/tasks/correctness-location-scale/tasks-1.md` asks to check whether metafor's
`rma(..., method="SJIT")` converges on the data that makes `test_scale_invariance[SJIT]` fail (`yi = [0, -0.5625, 0, 0.875, -0.7734375, 0]`,
`vi = [0.5, 0.625, 0.5, 0.5, 0.125, 1]`, scale 2.0, `threshold` 1e-13, `maxiter` 1000), and to file an item if it does. R metafor could not be run,
so it was not checked; `rma_uni` raises `EstimationError` there, and the property test now rejects scaled copies that do not converge.
<!-- doc-counts: accept-end -->

Fix direction: run the scaled data through R metafor 5.2-1 with the same control. If R converges, find why metafopy's iteration (the absolute stopping
rule on `tau2` in `src/metafopy/models/rma_uni.py`) does not, and fix it; if R does not converge either, close this item with the result.

Spec: none (small item); tasks: `agents/tasks/sjit-scaled-convergence/tasks-1.md`.

Done: 2026-11-16, agents/tasks/sjit-scaled-convergence/tasks-1.md; R metafor 5.2-1 does not converge on the scaled data either (maxiter 1000); test_scale_invariance keeps rejecting it

## A harness test runs Rscript with no skip where R is missing

<!-- doc-counts: accept-start found on 2026-11-16 - a dated record, not a claim about the present -->
Found on 2026-11-16 by a TODO review in CI run 43832306599 on `ff7eb2b` (2026-11-16 08:34). `test_r_takes_the_cluster_port_it_is_given`
(`src/tests/test_harness_engine.py`) fails on Linux and macOS with `FileNotFoundError: [Errno 2] No such file or directory: 'Rscript'`. The CI test
workflow installs no R (only `.github/workflows/r-fixtures.yml` does), and the test has no skip for a missing `Rscript`. CI on `main` has failed on every
completed run since 2026-11-01 20:57 (`2fc8c6d`); the last pass was run 41344495853 on `2abba09`.
<!-- doc-counts: accept-end -->

Fix direction: skip the test when `shutil.which('Rscript')` is `None`, with the reason, as the other R-backed tests do; check that it still runs locally.

Spec: none (small item); tasks: `agents/tasks/rscript-skip-guard/tasks-1.md`.

Done: 2026-11-16, agents/tasks/rscript-skip-guard/tasks-1.md; the cluster-port test is skipped, with the reason, where Rscript is not on the path

## Audit harness tests assume POSIX and fail on Windows

<!-- doc-counts: accept-start found on 2026-11-16 - a dated record, not a claim about the present -->
Found on 2026-11-16 by a TODO review in CI run 43832306599 on `ff7eb2b`, Windows job. In `src/tests/test_harness_engine.py`:
`test_an_r_shard_process_starts_on_this_platform` ("preexec_fn is not supported on Windows platforms"), `test_a_process_past_the_memory_limit_is_killed`
(`assert None == 'memory'`), `test_resident_bytes_of_this_process_is_positive_and_of_a_finished_one_none` (`assert None is not None`),
`test_a_python_shard_process_streams_a_start_line_before_each_result` (`audit.pyrun` exits with status 1) and
`test_run_cases_returns_a_result_for_every_case_when_a_python_process_dies` (exit status 1, not 3). In `src/tests/test_harness_scripts.py`:
`test_lost_script_gives_r_killed_at_the_dead_unit_and_one_not_run` ("module 'signal' has no attribute 'SIGALRM'"),
`test_stream_scripts_lines_read_back_and_sum_to_run_script` and `test_run_returns_every_script_when_the_python_process_dies`.
<!-- doc-counts: accept-end -->

Cause: not confirmed. The audit harness (`src/audit/`) uses `preexec_fn`, resource limits, resident-memory reads and `SIGALRM`, which Windows lacks; the
audit runs on macOS and Linux only (`src/audit/README.md`).

Fix direction: decide per test whether the harness supports Windows. Where it does not, skip the test on Windows with the reason and say so in
`src/audit/README.md`; where it should, fix the harness (the `audit.pyrun` exit status first, since its log names the error).

Spec: none (small item); tasks: `agents/tasks/audit-windows-tests/tasks-1.md`.

Done: 2026-11-16, agents/tasks/audit-windows-tests/tasks-1.md; the harness tests are skipped on Windows, which the audit does not support

## Numerical tests whose results or tolerances hold only on the development machine

<!-- doc-counts: accept-start found on 2026-11-16 - a dated record, not a claim about the present -->
Found on 2026-11-16 by a TODO review in CI run 43832306599 on `ff7eb2b` (Python 3.14.8; Linux `ubuntu-26.04`, macOS `macos-26`, Windows
`windows-2025-vs2026`), while the final checkpoint of `agents/tasks/order-numerical-fixes.md` passed on the development Mac the same day. Failures
beyond the two harness items above:

- `ls.*.bcg` correctness cases: on Windows the ML reference fit ends at another optimum (`ls.fitstats.ML.bcg` ll -7.5393 against -9.4736;
  `ls.predict.fitted.ML.z.bcg` "expected a nonnegative input, got -1.5653430049987447e+22"); on Linux every REML case says "the reference fit did not
  converge" (`ls_reference_fit`: "no start converged (log link, REML): Desired error not necessarily achieved due to precision loss.").
- `ls.fit.ML.identity.bcg` (Windows, Linux) and `ls.fit.REML.identity.bcg` (Linux): `alpha` off by 4e-8 to 3e-6 at tolerance 1e-6.
- `selmodel.decreasing.bangertdrowns2004` on all three: the reference beta is -4.537 (Linux), -2248.16 (macOS) or the optimiser stops with "Positive
  directional derivative for linesearch" (Windows); metafopy gives 0.10569.
- `glmm.fit.or.um.rs.ml.jackson2018.pneumonia` and `glmm.cor.um.rs.ml.bcg` (Windows, Linux): "UM.RS: the score at the optimum is 1.05e-06 to 3.02e-06,
  not below 1e-06".
- `test_nchg.py::test_ml_se_matches_spec_measurement_at_tight_optimum`: `pneumonia` (Windows, 0.8881022865 against 0.88810229648 at 8.9e-09) and
  `collins1985a` (Linux, 0.1363854789 against 0.13638547727 at 1.4e-09).
- `property.mv.reml-score.kon` (Linux): REML score 1.3354e-05, theory 0.
- `test_stepcon.py::test_inference[rau_stepcon_mods]` (Windows, Linux); `test_ls_vif.py::test_sim_permutes_the_data_variables_as_r` (all three);
  `test_audit4_numerics.py::test_permutest_ls_boundary_fits_match_r` (all three); `test_rma_ls.py::test_identity_fit_is_the_maximum[bcg_year_identity]`
  and `test_selmodel.py::test_print[hack_halfnorm_less]` (macOS).
<!-- doc-counts: accept-end -->

Cause: not confirmed. Suspected: the optimisers' stopping points and the floating-point results of the platforms' BLAS and libm builds differ, and the
tests compare against a reference fit or an absolute tolerance measured on one machine. Some tests were added in the numerical fixes order on
2026-11-15 and 2026-11-16 (the CM.EL tight-optimum check, the identity-link polish).

Fix direction: reproduce one failure of each group on Linux (a container, or CI's artifacts), then decide per group whether metafopy, the reference fit
or the tolerance is wrong: fix the code, make the reference fit robust (more starts, a tighter control), or set the tolerance from the measured spread
across platforms with the date. A change to `src/metafopy/` goes through a spec first.

Spec: `agents/specs/cross-platform-numerics/spec.md`; tasks: `agents/tasks/cross-platform-numerics/tasks-1.md`.

Done: 2026-11-17, agents/specs/cross-platform-numerics/spec.md, agents/tasks/cross-platform-numerics/tasks-1.md; CI run 44055240124 passed on all three platforms

## The Docs workflow fails on three docstring links to docs/differences.md

<!-- doc-counts: accept-start found on 2026-11-17 - a dated record, not a claim about the present -->
Found on 2026-11-17 while `/rro agents/tasks/order-ci-platform-failures.md` ran: the Docs workflow has failed on every completed run on `main` since its
last pass on `d58e1a3` (2026-11-14), and on draft pull request #74. `mkdocs build` runs in strict mode and stops with "Aborted with 3 warnings in strict
mode!": `reference/bias.md`, `reference/methods.md` and `reference/models.md` contain a link `../../../docs/differences.md#...` whose target
`../../docs/differences.md` "is not found among documentation files" (run of 2026-11-16 21:15 UTC on `77b7db7`).
<!-- doc-counts: accept-end -->

Cause: three docstrings link to `docs/differences.md` by a path relative to the source file, which mkdocstrings renders inside the reference pages:
`src/metafopy/methods/confint.py` (added in `045f672`, 2026-11-14), `src/metafopy/models/selmodel.py` (`feeb97e`, 2026-11-15) and
`src/metafopy/bias/fsn.py` (`24e2f96`, 2026-11-15). The docs site holds the page as `differences.md` (`mkdocs.yml`).

Fix direction: write the links as the docs site resolves them from a reference page (`../differences.md#...`), or as plain text naming the page,
check how the other docstrings link to docs pages, and run `mkdocs build --strict` locally before pushing.

Spec: none (small item); tasks: `agents/tasks/docs-strict-links/tasks-1.md`.

Done: 2026-11-17, agents/tasks/docs-strict-links/tasks-1.md; the three docstring links now resolve from the reference pages (../differences.md#...), mkdocs build --strict passes locally, and src/tests/test_docstring_links.py guards the form

## The rma_mv REML fit stops short of the optimum on Linux and Windows

<!-- doc-counts: accept-start found on 2026-11-17 - a dated record, not a claim about the present -->
Found on 2026-11-17 by Task 8 of `agents/tasks/cross-platform-numerics/tasks-1.md` (probe run 44002318304 of commit `f57ab45`; figures in
`agents/specs/cross-platform-numerics/measurements.md`, "The rma_mv REML score"). The REML score of `sigma2` in `property.mv.reml-score.kon`, relative to
its scale `tr(P Z Z')`, is 1e-11 on the development Mac and the containers, 1.3e-07 and 3.8e-08 on CI Linux, and up to 1.1e-06 on CI Windows; the BFGS
gradient is 1.3e-10 (Mac), 6.0e-07 (Linux) and 1.8e-05 (Windows). The stop also varies from run to run on one platform.
<!-- doc-counts: accept-end -->

Cause: `scipy.optimize.minimize` BFGS ends on "precision loss" with `success` false on every platform, and `mv_opt.maximise` accepts the stop because the
gradient is under `SLACK_GRADIENT` (1e-4). Where the line search loses precision early, the fit is accepted up to 4 to 7 orders of magnitude from the
optimum. The test asserts the measured range (2e-6 of the scale) meanwhile.

Fix direction: tighten the stop in `src/metafopy` through a spec (for example a Newton polish on the analytic score after BFGS), then narrow the test's
`tolerance` in `src/tests/correctness/cases/properties.toml` and the entry in `docs/differences-notes.md` ("Optimisers and flat likelihoods").

Spec: `agents/specs/rma-mv-reml-stop/spec.md`; tasks: `agents/tasks/rma-mv-reml-stop/tasks-1.md`.

Done: 2026-11-17, agents/tasks/rma-mv-reml-stop/tasks-1.md; a capped Newton polish on the score follows the BFGS stop of rma_mv, property.mv.reml-score.kon asserts 1e-10 of its scale; CI on Linux, macOS and Windows is checked by the operator after the merge

## A fixed delta[0] other than 1 on a step-function selection model makes the likelihood a constant multiple

<!-- doc-counts: accept-start found on 2026-11-16 - a dated record, not a claim about the present -->
Found on 2026-11-16 while closing `agents/specs/selmodel-prec-stepfun/spec.md`. `selmodel(type='stepfun', steps=[0.025, 0.5, 1], delta=[0.5, nan,
nan])` on an ML fit of `dat.bangertdrowns2004` gives the estimates of `delta=[1, nan, nan]` (beta 0.10569, delta 0.40141 and 0.27643) and an ll of
-27.1257 against -17.4217, in metafopy and in R metafor 5.2-1 alike (`R_LIBS=/Users/simonb/src/metafopy/.audit/Rlib LC_ALL=C.UTF-8 Rscript`). The
ll differs by `n1 * log(0.5)`, with `n1` the number of observed p-values in the first interval.
<!-- doc-counts: accept-end -->

Cause: the first interval's weight is hard-coded to 1 in the normalising constant, but the numerator uses the user's `delta[0]`, so a fixed `delta[0]`
only adds `n1 * log(delta[0])` to the ll and never moves the estimates. See `.selmodel.ll.stepfun` (`R/misc.func.hidden.selmodel.r`) and
`ll_stepfun` (`src/metafopy/models/sel_lik.py`).

Fix direction: decide whether `selmodel` rejects a `delta[0]` other than 1 on a step-function model, or normalises with the user's `delta[0]` (which
departs from metafor). Name the decision in `docs/differences.md` under "Where metafor departs from its reference". A change to `src/metafopy/` goes
through a spec first.

Spec: `agents/specs/selmodel-fixed-delta0/spec.md`; tasks: `agents/tasks/selmodel-fixed-delta0/tasks-1.md`.

Done: 2026-11-18, agents/tasks/selmodel-fixed-delta0/tasks-1.md; option (a), a first delta other than 1 or nan on every step form raises InputError (agents/specs/selmodel-fixed-delta0/spec.md, D1 answered 2026-11-17 in agents/reviews/order-todo-items-1-10-specs.md)

## Simmonds and Higgins (2016) Fig 1 one-stage random effects differs from metafopy and R metafor

<!-- doc-counts: accept-start found on 2026-11-14 - a dated record, not a claim about the present -->
Found on 2026-11-14 by the case `glmm.published.simmonds2016.hrt.random.mismatch` (`agents/specs/correctness-glmm/mismatches.md`); the user answered
*investigate* on 2026-11-14. The paper prints OR 1.74 (0.59, 5.17) for the one-stage random-effects model (`glmer`); metafopy and R metafor 5.2-1 give
1.79068 (0.54155, 5.92107) for `UM.FS`, `ML` on the same data, with `tau2` 0.21307. The paper's random-effects result equals its fixed-effect result
(1.74), which metafopy and R reproduce for `FE` (1.74126), so the paper's fit may have a `tau2` of zero.
<!-- doc-counts: accept-end -->

Fix direction: compare the marginal likelihood at `tau2 = 0` and at 0.213 with the formulas of `src/tests/correctness/glmm_formulas.py`; if the
likelihood is higher at 0.213, record the printed value as a source difference (a `glmer` that stopped at `tau2 = 0`); otherwise fix metafopy.

Spec: none (small item); tasks: `agents/tasks/simmonds2016-fig1/tasks-1.md`.

Done: 2026-11-18, agents/tasks/simmonds2016-fig1/tasks-1.md; source difference: the paper's glmer model is coding = 1 (tau2 0, OR 1.74), and the coding = 0.5 likelihood is higher at tau2 0.213; case reason updated and a passing coding = 1 case added

## Stijnen et al. (2010) Table VII treated arm, PN, differs from metafopy and R metafor

<!-- doc-counts: accept-start found on 2026-11-14 - a dated record, not a claim about the present -->
Found on 2026-11-14 by the case `glmm.published.stijnen2010.table7.pn.treated.mismatch` (`agents/specs/correctness-glmm/mismatches.md`); the user
answered *investigate* on 2026-11-14. The printed values are log rate 0.850, standard error 0.330 and `tau2` 0.654; metafopy and R metafor 5.2-1 both
give 0.81997, 0.31962 and 0.59899 (0.59898 in R) for `measure='IRLN'`, `method='ML'` on the treated data of Table VI. The control arm agrees to one unit
of the last digit, so the difference is larger than rounding.
<!-- doc-counts: accept-end -->

Fix direction: check the transcription of the treated rows of Table VI against the paper, then the likelihood (SAS Proc NLMIXED against a Poisson
log-normal model with an offset) with the formulas of `src/tests/correctness/glmm_formulas.py`; either correct the data, record the source difference
with its reason, or fix metafopy.

Spec: none (small item); tasks: `agents/tasks/stijnen2010-pn/tasks-1.md`.

Done: 2026-11-18, agents/tasks/stijnen2010-pn/tasks-1.md; Table VI misprints the treated catheter-days; on dat.nielweise2008's the printed SE and tau2 pass, and the log rate (printed 0.850, metafopy 0.84940) is recorded as a source difference

## The audit lists the exact permutest of uni_mods as an R kill and has no entry for it

<!-- doc-counts: accept-start found on 2026-11-15 - a dated record, not a claim about the present -->
Found on 2026-11-15 by the full audit `.audit/runs/20261115-160207` (`findings.json`, `new` list): the case `options/permutest/uni_mods/exact=true` has kind
`r-killed`, detail "R passed the memory limit of 4 GiB (killed)". `src/audit/data/known.toml` accepts the same kind for
`options/permutest/ls_bcg/exact=true` only.
<!-- doc-counts: accept-end -->

Cause: `permutest(exact = TRUE)` enumerates every permutation of the covariate in R, which passes the harness's 4 GiB limit, so R gives nothing to compare
with (the same cause as the `ls_bcg` entry). Not yet checked that metafopy refuses or finishes on this fixture.

Fix direction: run the case by hand in metafopy; if it refuses with R's "Number of iterations requested too large." or finishes, add the case to the
`r-killed` entry of `options/permutest/ls_bcg/exact=true` in `src/audit/data/known.toml` with the measurement and date.

Spec: none (small item); tasks: `agents/tasks/audit-ledger-gaps/tasks-1.md`.

Done: 2026-11-18, agents/tasks/audit-ledger-gaps/tasks-1.md; the case is not added to the ls_bcg `r-killed` entry because metafopy neither refuses nor finishes (still running after about 29 minutes); the guard gap is filed as its own item

## The audit lists a selmodel logistic Hessian element that is zero in both R and metafopy

<!-- doc-counts: accept-start found on 2026-11-15 - a dated record, not a claim about the present -->
Found on 2026-11-15 by the full audit `.audit/runs/20261115-160207` (`findings.json`, `new` list): `options/selmodel/uni_factor/type="logistic"` and
`type="logistic1"` have a `value-diff` on `$hessian`, element 11: R -1.15258004719678e-08, Python 2.69121241741294e-15 (relative 1). Every other element
of the matrix agrees.
<!-- doc-counts: accept-end -->

Cause: both values are zero to rounding, so the relative difference is 1. The ledger entry for `options/selmodel/*` `$hessian` covers differences with detail
`*(relative 0.00*` only. Not yet checked that the other elements agree to that level on both cases.

Fix direction: check the two cases in R and Python, then widen the `detail` of that entry or add an entry for these two cases, with the values and date.

Spec: none (small item); tasks: `agents/tasks/audit-ledger-gaps/tasks-1.md`.

Done: 2026-11-18, agents/tasks/audit-ledger-gaps/tasks-1.md; new `$hessian` entry in known.toml for the two logistic cases (element 11, relative 1; other elements agree to 1.5e-5)

## The audit lists printed fits of flat location-scale models that differ in the last digit

<!-- doc-counts: accept-start found on 2026-11-15 - a dated record, not a claim about the present -->
Found on 2026-11-15 by the full audit `.audit/runs/20261115-160207` (`findings.json`, `new` list), four `print-diff` findings: `options/vif/ls_na/table=true`
line 7 (`5.5982` against `5.5980`); `options/permutest/ls_bangert/digits=2` and `digits=[2,{"$na":true},1]` line 12 (permutation p-value `0.90` against
`0.88`); `construct/uni_mods_year/scale={"$formula":"~ 0 + I(1|ablat)"}` line 13 (`-73.4722` against `-73.4724`).
<!-- doc-counts: accept-end -->

Cause: suspected, not confirmed: the stop points of R's `nlminb` and metafopy's optimiser on a flat scale likelihood, which `known.toml` already accepts for
other printed fits of `ls_na`, `ls_bangert` and `uni_*` (`docs/differences.md`, "Refits of a location-scale model that R's optimiser leaves short"); the
entries do not match these rows or options.

Fix direction: compare the log-likelihoods of R and metafopy for each case; where they agree to 1e-6 add the case to the existing entry with the values
and date, and file any that does not as a defect.

Spec: none (small item); tasks: `agents/tasks/audit-ledger-gaps/tasks-1.md`.

Done: 2026-11-18, agents/tasks/audit-ledger-gaps/tasks-1.md; accepted the four cases (REML log-likelihoods agree to 1e-9), reasons extended in known.toml; no case filed as a defect

## The audit has no entry for ls_na with an interaction formula that R refuses

<!-- doc-counts: accept-start found on 2026-11-15 - a dated record, not a claim about the present -->
Found on 2026-11-15 by the full audit `.audit/runs/20261115-160207` (`findings.json`, `new` list): `construct/ls_na/mods={"$formula":"~ ablat * alloc"}` has
kind `accepts-where-R-refuses`; R stops with "No missing values allowed in 'alpha.init'." and metafopy returns a fit.
<!-- doc-counts: accept-end -->

Cause: suspected, not confirmed: the starting values of the scale model are computed from a location fit that has NA coefficients (`alloc` is collinear
with `ablat` on the rows of `ls_na` that remain), which R refuses and metafopy handles (`start_alpha` in `src/metafopy/models/rma_ls_fit.py`).

Fix direction: reproduce the R message with `rma(..., mods = ~ ablat * alloc, scale = ...)` on the `ls_na` data, read why `alpha.init` has NA, then either
make metafopy refuse with the same error or accept the difference in `src/audit/data/known.toml` and `docs/differences.md`. A change to `src/metafopy/`
goes through a spec first, or a small task list if the fix is local.

Spec: none (small item); tasks: `agents/tasks/audit-ledger-gaps/tasks-1.md`.

Done: 2026-11-18, agents/tasks/audit-ledger-gaps/tasks-1.md; accepted by D2 (a); known.toml and docs/differences.md entries

## ls.confint.scale.ML.bcg stays an expected failure with no decision

<!-- doc-counts: accept-start found on 2026-11-16 - a dated record, not a claim about the present -->
Found on 2026-11-16 by a TODO review. Task list `agents/tasks/ls-profile-crossings/tasks-1.md` (its closing notes) left the case
`ls.confint.scale.ML.bcg` in `src/tests/correctness/cases/location_scale.toml` as `status = "mismatch"`: for the upper bound of `alpha.2`,
`formulas.ls_profile_ll` refits from two starts and ends on the `tau2 = 0` branch at a = 1.3169166758 (2 (ll_max - ll) 3.8686, above the cut-off
3.8415), where metafopy keeps the continuous branch (3.6850) and returns the interval end 1.3598 with a `>` sign. Every other mismatch case is accepted as
a source difference or has an item; this one has neither.
<!-- doc-counts: accept-end -->

Fix direction: find which branch is the profile likelihood's maximum at a = 1.3169 (refit over a grid of starts, compare both log-likelihoods). If the
`tau2 = 0` branch is higher, metafopy's profile misses it and is a defect to fix; if the continuous branch is, the reference refit is wrong, so fix
`formulas.ls_profile_ll` and set the case to `pass`.

Spec: none (small item); tasks: `agents/tasks/ls-confint-scale-branch/tasks-1.md`.

Done: 2026-11-18, agents/tasks/ls-confint-scale-branch/tasks-1.md; the continuous branch was the maximum, so the reference refit was fixed; the case stays a mismatch (metafopy jumps to the plateau, filed as a new item)

## metafopy's profile of the ls scale coefficient leaves the highest branch before the crossing

<!-- doc-counts: accept-start found on 2026-11-18 - a dated record, not a claim about the present -->
Found on 2026-11-18 by `agents/tasks/ls-confint-scale-branch/tasks-1.md` (Tasks 1 and 2) on `ls.confint.scale.ML.bcg` in
`src/tests/correctness/cases/location_scale.toml`: the profile of `alpha.2` (the `ablat` coefficient of the scale model) has a continuous branch and a
`tau2 = 0` plateau (3.868641), and the continuous branch is the maximum until it crosses the cut-off at 1.38120753375 (the fixed reference and R's best
refits agree). metafopy's own profile jumps to the plateau earlier: 3.789459 at a = 1.36 and the plateau 3.868641 from 1.37, so `confint` gives the
upper bound 1.3598 with no `>` sign, a jump in the profile and not the crossing 1.3812.
<!-- doc-counts: accept-end -->

Cause: `profile_starts` and `profile_fit` in `src/metafopy/methods/ls_profile.py` refit from too few starts, so the refit falls onto the plateau while a
higher continuous branch exists (the reference had the same fault before Task 2 widened its starts).

Fix direction: a spec is needed first, since the fix changes metafopy's `confint` and `profile` output and every `ls.confint.scale.*` case uses the same
starts. Then `ls.confint.scale.ML.bcg` moves to `pass`.

Spec: none yet.

Spec: `agents/specs/ls-profile-starts/spec.md`; tasks: `agents/tasks/ls-profile-starts/tasks-1.md`.

Done: 2026-11-18, agents/tasks/ls-profile-starts/tasks-1.md; LINE_WEIGHTS gains 1.5 and 2.0, the upper bound of alpha.2 is the crossing 1.3812 and ls.confint.scale.ML.bcg passes (agents/specs/ls-profile-starts/spec.md)

## The exact permutest of uni_mods neither refuses nor finishes in metafopy

<!-- doc-counts: accept-start measured on 2026-11-18 - a dated record, not a claim about the present -->
Measured on 2026-11-18 by Task 2 of `agents/tasks/audit-ledger-gaps/tasks-1.md` (metafopy `dd58553`; full audit run
`.audit/runs/20261118-042436`, case `options/permutest/uni_mods/exact=true`, kind `r-killed`, "R passed the memory limit of 4 GiB (killed)"): for
`rma(yi, vi, mods = ~ ablat, data = es_bcg)`, `permutest(fit, exact='i')` reports 389188800 iterations and 15567552000 bytes of arrays, just under
`MAX_PERMUTATION_BYTES` (17179869184) in `src/metafopy/methods/permutest.py`, so metafopy does not refuse. `permutest(fit, exact=True)` was still running
after about 29 minutes (cut off by the background limit) at about 275 MB resident at 20 minutes.
<!-- doc-counts: accept-end -->

Cause: the guard bounds the size of the arrays, not the run time, so a case R cannot hold in 4 GiB passes the guard and runs for a very long time. The
case stays listed as an R kill in the audit report because no entry can say what metafopy does.

Fix direction: decide whether metafopy should refuse an exact permutest whose iteration count R cannot hold (a limit on iterations, as R's "Number of
iterations requested too large." is), or finish it faster; then add the case to the `r-killed` entry of `options/permutest/ls_bcg/exact=true` in
`src/audit/data/known.toml`. Needs a spec if the guard changes.

Spec: none yet.

Spec: `agents/specs/permutest-exact-limit/spec.md`; tasks: `agents/tasks/permutest-exact-limit/tasks-1.md`.

Done: 2026-11-18, agents/tasks/permutest-exact-limit/tasks-1.md; option (a), the byte guard counts R's matrix of every permutation, so the exact tests of uni_mods and ls_bcg raise InputError (agents/specs/permutest-exact-limit/spec.md, D1 answered 2026-11-18 in agents/reviews/order-todo-items-1-5-specs.md)

## The rma_mv funnel test still skips when rstandard is missing

<!-- doc-counts: accept-start found on 2026-11-15 - a dated record, not a claim about the present -->
Found on 2026-11-15 by a TODO review. `test_funnel_matches_metafor` in `src/tests/test_fits.py` skips the `mvm` case when `has_mv_residuals` finds no
`rstandard` for `rma_mv` fits ("rstandard() of rma_mv fits is not available yet"), but `rstandard_rma_mv` now exists in
`src/metafopy/methods/mv_diagnostics.py`, so the skip guards a gap that has closed.
<!-- doc-counts: accept-end -->

Fix direction: confirm the `mvm` case runs, then remove `has_mv_residuals` and the skip.

Spec: none (small item); tasks: `agents/tasks/mv-funnel-skip/tasks-1.md`.

Done: 2026-11-18, agents/tasks/mv-funnel-skip/tasks-1.md; skip and has_mv_residuals removed; funnel_mvm matches R

## Find the data behind Table 5 of Bagos and Nikolopoulos (2009)

<!-- doc-counts: accept-start found on 2026-11-14 - a dated record, not a claim about the present -->
Found on 2026-11-14 by Tasks 9 and 11 of `agents/tasks/correctness-glmm/tasks-1.md` (`agents/specs/correctness-glmm/mismatches.md`, decision D3); the
user answered *investigate* on 2026-11-14. Bagos and Nikolopoulos (2009) Table 5 prints random-study-effects incidence rate ratios (Hooper 0.746 (0.592,
0.940), school absences 0.721 (0.579, 0.897), ER visits 0.525 (0.361, 0.764)) but no per-study counts or person-times, so no Poisson case could be
written. The Table 1 trial rows of Hooper et al. (2001) give an IRR of 0.859 (`UM.FS`) against the printed 0.819, and Wolf et al. (2003) prints means
and standard deviations, not counts.
<!-- doc-counts: accept-end -->

Fix direction: find the original per-trial counts and person-times that reproduce Table 5 (the authors' supplementary data, or the primary trial
reports), then write the published cases in `src/tests/correctness/cases/glmm_published.toml`.

Spec: none (small item); tasks: `agents/tasks/bagos2009-table5/tasks-1.md`.

Done: 2026-11-18, agents/tasks/bagos2009-table5/tasks-1.md; ER-visit and school-absence rows of Table 5 have published cases (data from
Appendix III and Guevara et al. 2004 Table 1); the school random-study-effects CI bounds are a recorded mismatch; Hooper narrowed to a new item

## Six ledger entries of known.toml match nothing in the audit

<!-- doc-counts: accept-start found on 2026-11-18 - a dated record, not a claim about the present -->
Found on 2026-11-18 by the full audit `.audit/runs/20261118-042436` (`wrong-or-missing.md`, "Not covered", "Stale ledger entries"), and already listed by
`.audit/runs/20261115-160207`: the entries of `src/audit/data/known.toml` matching `scripts/misc_selmodel/*` (`*sav <- selmodel(res, type = "beta")*`),
`scripts/misc_coef_se/*` (`*sel <- selmodel(res, type = "beta")*`), `scripts/misc_selmodel/test/41` (`*[[]out <- capture.output(print(sav))[]]*`),
`options/predict/ls_na/newscale=*`, the `ls_year`/`permutest_ls*` print-diff `*QM(df = 2) = 15.610[45]*` and the `print/sel_bcg` print entry
`98.1051`. None shows metafopy's output wrong (a ledger entry that matches nothing hides nothing).
<!-- doc-counts: accept-end -->

Cause: the difference each entry accepted no longer occurs in the pinned R 4.6.2 with metafor 5.2-1 (the same kind of cause as the stale `delta.1`
entry removed on 2026-11-03), or metafopy's output moved; not traced entry by entry.

Fix direction: for each entry, run its case in R and metafopy; remove the entry where the two now agree, narrow its `detail` where they differ in
another way, and rerun `bin/metafor-audit.sh` to see the report list no stale entry.

Spec: none (small item).

Spec: none (small item); tasks: `agents/tasks/audit-stale-entries/tasks-1.md`.

Done: 2026-11-18, agents/tasks/audit-stale-entries/tasks-1.md; removed all six entries (E1 to E6: R and metafopy now agree on each case; none was narrowed); full run 20261118-220424 lists no stale entry, recall check 176 of 176 reproduced

## Add the printed Baskerville estimates of Citkowicz and Vevea (2017) as published cases

<!-- doc-counts: accept-start found on 2026-11-19 - a dated record, not a claim about the present -->
Found on 2026-11-19, when the user added the article to the papers folder (`/Users/simonb/src/metafopy papers/A Parsimonious Weight Function for
Modeling Publication Bias paper.pdf`; Citkowicz M, Vevea JL (2017), Psychological Methods 22(1):28-41, doi:10.1037/met0000119). It was marked dropped
on 2026-11-15 (`agents/specs/correctness-publication-bias/mismatches.md`, sources table) because it needed APA access, so the two
`published.citkowicz2017.baskerville2012.*` cases in `src/tests/correctness/cases/selmodel_published.toml` check the authors' supplementary R code on
the supplement's 19 effects. The article's example (section "Example", Figure 3) uses all 23 effects of Baskerville et al. (2012), the rows of the
bundled `dat.baskerville2012` (`vi = se**2`). Fitted on 2026-11-19 with ML, metafopy and R metafor 5.2-1 agree to 4 decimals:

| Model | Printed | metafopy and R |
| --- | --- | --- |
| mean only, unadjusted: mean, se, tau2 | 0.555, 0.069, 0.016 | 0.5552, 0.0633, 0.0162 |
| mean only, `type='beta'`: a, b, LRT, tau2, mean (se) | 0.473, 4.459, 7.847, 0.0, 0.115 (0.166) | 0.4731, 4.4613, 7.8469, 0.0000, 0.1147 (0.1664) |
| `blind` moderator, unadjusted: not blinded (se), blinded (se), tau2 | 0.574 (0.098), 0.538 (0.090), 0.017 | 0.5731 (0.0925), 0.5397 (0.0868), 0.0163 |
| `blind` moderator, `type='beta'`: a, b, LRT, tau2 | 0.420, 5.097, 9.045, 0.0 | 0.4201, 5.0960, 9.0432 (9.0443 with `~ blind` coding), 0.0000 |
| `blind` moderator, `type='beta'`: not blinded (se), blinded (se) | 0.134 (0.171), -0.002 (0.199) | 0.1342 (0.1708), -0.0021 (0.1991) |

Every adjusted mean and standard error, a, tau2 and the mean-only LRT match; b, the moderator LRT, the unadjusted standard errors and the whole
unadjusted moderator model do not. The probe scripts were in the session scratchpad, not kept.
<!-- doc-counts: accept-end -->

Cause of the misses: not traced. Suspected: the article's own `nlminb` fit (tolerance 1e-4 in the supplement code) and its Hessian standard errors;
the beta-model misses are in the last digit, where the likelihood is flat (`docs/differences.md`).

Fix direction: write the matching values as published cases on `dat.baskerville2012` in `selmodel_published.toml` (locator: the "Example" section);
record each miss as a strict expected failure marked "not yet reviewed" in `agents/specs/correctness-publication-bias/mismatches.md` for the user to
judge. Keep the supplement cases, and say in their locator that the supplement's data are 19 of the article's 23 effects. This reverses the
2026-11-15 "dropped" entry for the article: update it in `mismatches.md`, the note on line 124 of `agents/specs/correctness-publication-bias/spec.md`,
the header comment of `selmodel_published.toml` ("the 2017 article itself was not available") and the Citkowicz entry of `NOTES.md`.

Spec: none (small item); tasks: `agents/tasks/citkowicz2017-cases/tasks-1.md`.

Done: 2026-11-19, agents/tasks/citkowicz2017-cases/tasks-1.md; the article's Baskerville values have published cases on the 23 bundled effects; the misses are recorded mismatch cases, not yet reviewed

## The reference ls_profile_ll cannot fit the identity link at some feasible values

<!-- doc-counts: accept-start found on 2026-11-18 - a dated record, not a claim about the present -->
Found on 2026-11-18 by `agents/specs/ls-profile-starts/spec.md` ("Not in scope") and `agents/tasks/ls-profile-starts/tasks-1.md`:
`formulas.ls_profile_ll` in `src/tests/correctness/formulas.py` gives -1e10 at `alpha.2 = -0.00615` of the ML identity-link `dat.bcg` fit
(`ls.fit.ML.identity.bcg` in `src/tests/correctness/cases/location_scale.toml`), where the brute-force profile is -8.045852. No
`ls.confint.scale.*` case uses the identity link, so no case is affected.
<!-- doc-counts: accept-end -->

Cause: the SLSQP starts of `ls_profile_ll` (`start[free]`, the adjusted start and the line between them) are infeasible there (`Z alpha < 0`), so no
refit runs.

Fix direction: give `ls_profile_ll` a feasible start for the identity link (for example the starts of `profile_starts`, filtered as it filters them),
then add an identity-link `ls.confint.scale.*` case checked against the brute-force profile.

Spec: none (small item); tasks: `agents/tasks/ls-profile-identity-start/tasks-1.md`.

Done: 2026-11-19, agents/tasks/ls-profile-identity-start/tasks-1.md; ls_profile_ll keeps only feasible identity-link starts and adds its own; case ls.confint.scale.ML.identity.bcg added

## metafopy's profile CI misses the identity-link lower bound of the ls scale intercept

<!-- doc-counts: accept-start found on 2026-11-19 - a dated record, not a claim about the present -->
Found on 2026-11-19 by `agents/tasks/ls-profile-identity-start/tasks-1.md` (Task 2): on the ML identity-link `dat.bcg` fit
(`ls.fit.ML.identity.bcg`, `mods = scale = ~ ablat`, `escalc` RR), `confint(result, alpha=0, tol=1e-12)` gives `nan` for the lower bound of alpha.1
(the scale intercept), with the warnings "Error when trying to invert the Hessian" and "Cannot obtain lower bound of profile likelihood CI due to
convergence problems". R metafor 5.2-1 also gives `NA` with the same two warnings. The reference `ls_profile_bounds` gives -0.214322988803, checked
against a brute-force profile (-9.060018239 on a 40001-point grid, crossing level -9.060018228). The upper bound of alpha.1 is not found in any of
the three (metafopy `>0.2399`, R `>0.2401`, reference `nan`); alpha.2 is metafopy (-0.0136, 0.0165), reference (-0.013563, 0.016486), R `<-0.0082`,
`>0.0082`. The mismatch case is `ls.confint.scale.ML.identity.bcg.alpha1_lb` in `src/tests/correctness/cases/location_scale.toml`.
<!-- doc-counts: accept-end -->

Cause: not traced; the refits below the estimate fail ("Cannot obtain lower bound ... convergence problems"), as in R metafor.

Fix direction: a spec (an output change, `claude/rules/metafopy.md`) for refits that find the crossing, then the mismatch case becomes a passing case.

Spec: `agents/specs/ls-profile-feasible-start/spec.md`; tasks: `agents/tasks/ls-profile-feasible-start/tasks-1.md`.

Done: 2026-11-19, agents/specs/ls-profile-feasible-start/spec.md and agents/tasks/ls-profile-feasible-start/tasks-1.md; profile_starts adds feasible_start when only the default start is left, and the lower bound is -0.2143

## Judge the published-value mismatches recorded "not yet reviewed"

<!-- doc-counts: accept-start found on 2026-11-19 - a dated record, not a claim about the present -->
Found on 2026-11-19 by a TODO review: strict expected-failure cases where metafopy and R metafor 5.2-1 agree with each other but not with the printed
value are recorded "not yet reviewed", and no review or item covers them. In `agents/specs/correctness-publication-bias/mismatches.md` (written
2026-11-19 by `agents/tasks/citkowicz2017-cases/tasks-1.md`): `published.citkowicz2017.baskerville2012.article.unadjusted.se`, `.article.beta.b`,
`.article.blind.unadjusted` and `.article.blind.beta.b_lrt`. In `agents/specs/correctness-glmm/mismatches.md` (recorded 2026-11-18):
`glmm.published.bagos2009.table5.school.rs.mismatch`. The last review of such cases was `agents/reviews/correctness-harness-checks-mismatches.md`.
<!-- doc-counts: accept-end -->

Cause: not a known defect; both implementations agree, so each difference is suspected to lie in the source's own fit or rounding.

Fix direction: a review page with one item per case (accept as a source difference, or investigate), its answers copied into the review document and
into each `mismatches.md` entry with the date; an "investigate" answer becomes its own item.

Done: 2026-11-19 - all five accepted as source differences on the review page of `agents/reviews/published-mismatches-2026-11-19.md`; the case reasons and both `mismatches.md` files record it.

## Find the Hooper data behind Table 5 of Bagos and Nikolopoulos (2009)

<!-- doc-counts: accept-start probed on 2026-11-18 - a dated record, not a claim about the present -->
Narrowed on 2026-11-18 from "Find the data behind Table 5 of Bagos and Nikolopoulos (2009)" (`agents/tasks/bagos2009-table5/tasks-1.md`; decision
D2 (a) of `agents/reviews/order-todo-items-1-5-specs.md`, answered 2026-11-18): the ER-visit and school-absence columns now have cases; the
Hooper column (dietary fat and combined cardiovascular events) does not. Probed on 2026-11-18: the ten trials of Table 1 of Hooper et al. (2001,
BMJ 322:757) match Bagos and Nikolopoulos's person-years but carry 567 intervention and 638 control events against their 553 and 653, and a
fixed-effects Poisson fit gives an IRR of 0.858 against the printed 0.819; no swap of arms or rounding of the London corn/olive control events
reproduces it.
<!-- doc-counts: accept-end -->

Fix direction: find the full Cochrane review, Hooper L et al. (2001), Dietary fat intake and prevention of cardiovascular disease, Cochrane
Database Syst Rev CD002137, DOI 10.1002/14651858.CD002137 (the 2001 issue), and its per-trial events and person-years; repository copies at UEA
ePrints and LSHTM Research Online were not checked. If they reproduce Table 5's Hooper column, write its cases in
`src/tests/correctness/cases/glmm_published.toml` beside the `glmm.published.bagos2009.table5.*` cases.

<!-- doc-counts: accept-start checked on 2026-11-19 - a dated record, not a claim about the present -->
Note 2026-11-19: the 2012 update, "Reduced or modified dietary fat for preventing cardiovascular disease" (Cochrane Database Syst Rev 2012,
Issue 5, DOI 10.1002/14651858.CD002137.pub3, in the papers folder), cannot reproduce the column: its history says the 2011 update re-ran every
analysis "as relative risks (rather than as rate ratios)", Analysis 1.3 (combined cardiovascular events) gives events and participants with no
person-years, and it pools 23 comparisons (2020 and 2867 events, WHI 2006 included) where the first version had 27 studies and 30901 person-years.
Only the 2001 issue (DOI 10.1002/14651858.CD002137, no `.pub` suffix; the Cochrane Library's "Other versions" of the review) will do.
<!-- doc-counts: accept-end -->

<!-- doc-counts: accept-start checked on 2026-11-19 - a dated record, not a claim about the present -->
Note 2026-11-19 (later): the premise above is corrected, not rewritten. Bagos and Nikolopoulos's reference "Hooper et al. (2001)" is the BMJ
article (BMJ 322(7289):757-763), not the Cochrane review, and the first Cochrane version (2000, Issue 2, DOI 10.1002/14651858.CD002137; reprints of
2009 and 2010 in the papers folder) carries the same per-trial data with person-years to one more decimal (all-trials totals 643 control and 573
intervention combined events). Their printed totals are intervention 6636 people, 10649 person-years, 553 events, control 6631, 10426, 653. A search
over every trial of that Table 1, each left out, as printed or with its arms swapped, matches the participants but misses the events by 10 or more
and the person-years by about 9; 653 control events exceed every total the data allow. The 2011 (Issue 7) and 2012 updates have relative risks
only. The authors' `metapoisson.do` (Google Drive folder linked from <https://sites.google.com/compgen.org/lab/tools/poisson-meta-analysis>) holds
only the Wolf et al. ER-visit data, and the article's Stata appendix the Collins et al. ibuprofen data. Leads left: the BMJ article's web-extra
trial table (doi:10.1136/bmj.322.7289.757), and asking the authors (Pantelis Bagos, <pbagos@compgen.org>) for the data behind the Hooper column.
<!-- doc-counts: accept-end -->

<!-- doc-counts: accept-start found on 2026-11-19 - a dated record, not a claim about the present -->
Note 2026-11-19 (found): the BMJ article's data supplement, Table A, gives each trial's numbers, and with them the data are rebuilt: ten studies
(London corn/olive split into two, each with the shared control of 26) match every printed total, and the corn and olive events of Table 1 read with
the arms reversed (5.5 rounded to 6) give 553 and 653 events; the fixed-effects Poisson row then reproduces in R metafor 5.2-1. The data and the
probe are in the task list below.
<!-- doc-counts: accept-end -->

Tasks: `agents/tasks/bagos2009-hooper/tasks-1.md`.

Done: 2026-11-19, agents/tasks/bagos2009-hooper/tasks-1.md; the data are the BMJ article's Table 1 for the trials its data supplement Table A gives, with the corn and olive events reversed; three rows of the Hooper column are published cases and the random-study-effects CI bounds a recorded mismatch

## No correctness case covers the rma_uni diagnostics

<!-- doc-counts: accept-start found on 2026-11-19 - a dated record, not a claim about the present -->
Found on 2026-11-19 while writing `agents/specs/correctness-mv-diagnostics/spec.md`: no case in `src/tests/correctness` names the `rma_uni`
diagnostics `cooks_distance`, `dfbetas`, `rstudent` or `ranef`, so only the R parity fixtures check them. Viechtbauer and Cheung (2010, Res Synth
Methods 1:112-125, doi:10.1002/jrsm.11) define them directly. Decision D1 of `agents/reviews/correctness-mv-diagnostics-spec.md` (answered
2026-11-19) keeps them out of the rma_mv spec and files them here.
<!-- doc-counts: accept-end -->

Fix direction: a spec with `/specdev`, modelled on `agents/specs/correctness-mv-diagnostics/spec.md` (brute-force leave-one-out references in
`formulas.py`, coverage items in `src/tests/correctness/test_coverage.py`), its definitions checked against Viechtbauer and Cheung (2010).

Spec: `agents/specs/correctness-uni-diagnostics/spec.md`; tasks: `agents/tasks/correctness-uni-diagnostics/tasks-1.md`.

Done: 2026-11-20 - agents/specs/correctness-uni-diagnostics/spec.md, agents/tasks/correctness-uni-diagnostics/tasks-1.md.

## A property test still excludes identical effects for a fixed bug

<!-- doc-counts: accept-start found on 2026-11-20 - a dated record, not a claim about the present -->
Found on 2026-11-20 by a TODO review: `meta_data` in `src/tests/correctness/test_properties.py:79-80` skips every draw whose effects are identical
(`hypothesis.assume(numpy.ptp(effects) > 0.01)`), with the comment that identical effects make Q zero, "which the library does not handle for an
equal-effects fit (see TODO.md)". No open item covers that: "rma_uni raises ZeroDivisionError for an equal-effects fit when every effect is
identical" has been in `DONE.md` since 2026-11-14 (fixed in `src/metafopy/models/rma_uni.py`, case `property.i2-zero-q.identical`). Not yet
checked whether every property that uses `meta_data` holds for identical effects.
<!-- doc-counts: accept-end -->

Fix direction: remove the `assume` and its comment, run `pytest src/tests/correctness/test_properties.py`; if a property fails for identical
effects, keep a narrower exclusion with a comment naming why, or file the failure as a defect.

Done: 2026-11-20 - the `assume` and its comment are removed from `meta_data` in `src/tests/correctness/test_properties.py`; `test_location_invariance` and `test_scale_invariance` gain an identical-effects `hypothesis.example`, and both properties hold on it for every estimator.

## Correctness coverage the extension specs left for later

<!-- doc-counts: accept-start found on 2026-11-15 - a dated record, not a claim about the present -->
Found on 2026-11-15 by a TODO review. `agents/specs/correctness-location-scale/spec.md` (out of scope) leaves for a later spec `profile` beyond the
property, `vif`, `blup`, `ranef`, `rstandard`, `weighted=False`, fixed `alpha` and `beta`, and `alpha_min` and `alpha_max`;
`agents/specs/correctness-location-scale/mismatches.md` adds REML with `optbeta=True`, the deviance and `vb` of `optbeta` fits.
`agents/specs/correctness-mv-robust/spec.md` says a later spec can add the `rma_mv` diagnostics `cooks_distance`, `dfbetas`, `rstudent` and `ranef`.
No spec, task list or item covers them; they are checked against R metafor only.
<!-- doc-counts: accept-end -->

Fix direction: deferred. When taken up, one spec per area with `/specdev`, listing the defining references and the coverage items in
`src/tests/correctness/test_coverage.py`.

Spec: `agents/specs/correctness-mv-diagnostics/spec.md` (the rma_mv part); tasks: `agents/tasks/correctness-mv-diagnostics/tasks-1.md`.

Note 2026-11-20: the rma_mv diagnostics part is done (`agents/specs/correctness-mv-diagnostics/spec.md`,
`agents/tasks/correctness-mv-diagnostics/tasks-1.md`); the location-scale part remains.

Spec: `agents/specs/correctness-ls-extensions/spec.md` (the location-scale part); tasks: `agents/tasks/correctness-ls-extensions/tasks-1.md`.

Done: 2026-11-20 - agents/specs/correctness-mv-diagnostics/spec.md (the rma_mv part) and agents/specs/correctness-ls-extensions/spec.md (the location-scale part), agents/tasks/correctness-ls-extensions/tasks-1.md.

## A location-scale fit with a start on the alpha_max bound returns a non-maximum

<!-- doc-counts: accept-start found on 2026-11-20 - a dated record, not a claim about the present -->
Found on 2026-11-20 by the case `ls.alpha.bounds.ML.bcg.wide` in `src/tests/correctness/cases/location_scale.toml` (review answered 2026-11-20, D1 of
`agents/specs/correctness-ls-extensions/mismatches.md`, *follow the reference*). `rma_uni` on `dat.bcg` (RR, `mods = ~ ablat`, `scale = ~ ablat`, ML,
log link) with `alpha_min = [-10, -1.2]` and `alpha_max = [0, 1.2]` returns alpha [0, -0.0795806] (log-likelihood -8.6762) with only the "(almost)
equal to their bound" warning; the maximum inside the box is alpha [-4.95749, 0.03859] (log-likelihood -7.5393). The start is clipped onto the upper
bound, where the logistic map used for the box sends it to infinity. R metafor 5.2-1 stops with "Optimizer (nlminb) did not achieve convergence".
<!-- doc-counts: accept-end -->

Fix direction: move the start strictly inside the box, flip the case to a passing one (remove `status = "mismatch"` and its `reason`), mark the R
parity fixtures if any exist for it, add a `src/audit/data/known.toml` entry for the case metafor cannot fit, and add a section to
`docs/differences.md` (metafor errors here, metafopy returns the maximum). Run `pytest src/tests/correctness -m 'not slow'` and the whole test suite.

Done: 2026-11-20 - `clip_into_box` in `src/metafopy/models/rma_ls_fit.py` keeps a clipped start `BOX_START_MARGIN` (1e-4 of the width) inside the box; the case `ls.alpha.bounds.ML.bcg.wide` passes; `docs/differences.md` "A location-scale fit whose start lies on an alpha_max bound". No `known.toml` entry: no audit case fits this box, so an entry would be stale; the R parity case `bd_alpha_bounds` is unchanged.

## A location-scale fit accepts optbeta=True with user weights

<!-- doc-counts: accept-start found on 2026-11-20 - a dated record, not a claim about the present -->
Found on 2026-11-20 at `0cc8edc` while writing `agents/specs/correctness-ls-weights/spec.md` (decision D2 of
`agents/reviews/correctness-ls-weights-spec.md`, answered 2026-11-20: file it here). `rma_uni(yi, vi, weights="tpos", mods="~ ablat",
scale="~ ablat", optbeta=True)` on `dat.bcg` (RR) returns a fit (`beta` (0.33244, -0.02878)), where R metafor 5.2-1 stops with "Cannot use custom
weights when 'optbeta=TRUE'." (`rma.uni`, the check after "Extracting custom weights"). Cause: `fit_rma_ls` in
`src/metafopy/models/rma_ls_fit.py:405` checks `optbeta` against `weighted` only; the custom-weights check exists in
`src/metafopy/models/rma_mv.py:698`, not in the location-scale fit.
<!-- doc-counts: accept-end -->

Fix direction: small, no spec. Raise `metafopy.errors.InputError("Cannot use custom weights when 'optbeta=True'.")` in `fit_rma_ls` when the user
gives `weights` with `optbeta=True`, with a regression test in `src/tests/test_rma_ls.py` (failing first); check whether an R parity fixture or a
`src/audit/data/known.toml` entry records the old behaviour.

Done: 2026-11-20 - `fit_rma_ls` in `src/metafopy/models/rma_ls_fit.py` raises `InputError("Cannot use custom weights when 'optbeta=True'.")` when user weights come with `optbeta=True`; regression test `test_optbeta_with_weights_errors` in `src/tests/test_rma_ls.py` (failed before the fix). No R parity fixture or `known.toml` entry recorded the old behaviour.

## No correctness case covers user weights with a scale model

<!-- doc-counts: accept-start found on 2026-11-20 - a dated record, not a claim about the present -->
Found on 2026-11-20 while writing `agents/specs/correctness-ls-extensions/spec.md`: `rma_uni(..., weights=..., scale=...)` runs in metafopy, and no
case in `src/tests/correctness` passes user `weights` with `scale`, so only R parity checks it. Decision D2 of
`agents/reviews/correctness-ls-extensions-spec.md` (answered 2026-11-20) files it here rather than in that spec. Whether a publication defines
user weights for location-scale models is not yet checked.
<!-- doc-counts: accept-end -->

Fix direction: a spec with `/specdev`, after the location-scale extensions list: find the defining source (or, under the rule of 2026-11-13, metafor's
documentation, or an exemption if only its code defines it) and add the coverage items in `src/tests/correctness/test_coverage.py`.

Spec: `agents/specs/correctness-ls-weights/spec.md`; tasks: `agents/tasks/correctness-ls-weights/tasks-1.md`.

Done: 2026-11-20 - agents/specs/correctness-ls-weights/spec.md, agents/tasks/correctness-ls-weights/tasks-1.md.

## `RRandom.walker` draws differently from R's `sample.int` with `prob` and more than 200 weights

Found on 2026-11-22 while writing the caller tests of Task 6 of `agents/tasks/direct-tests-for-metafopy-helpers/tasks-1.md`. Base R 4.6.2
(`Rscript`, no metafor needed) gives, after `set.seed(42)`:

- `sample.int(300, 5, TRUE, prob = rep(1, 300))` is `49 153 228 122 128`, and `metafopy.core.rng.set_seed(42).sample_int(300, 5, True, prob=numpy.ones(300))`
  (through `RRandom.walker`, `src/metafopy/core/rng.py`) gives `275 282 86 250 193`;
- `sample.int(300, 6, TRUE, prob = (1:300)/sum(1:300))` is `276 153 228 122 128 289`, and metafopy gives `275 282 258 250 193 156`.

The cases with at most 200 weights (`prob_sample_replace`, `prob_sample_no_replace`) and `sample_int` without `prob` agree with R, so the
difference is in the Walker alias branch.

Cause: not found. R's first two draws, 49 and 153, equal the first two of `set.seed(42); sample.int(300, 3, TRUE)`, but its third (228) does
not, so the alias branch is not a plain rejection-sampler draw either. metafopy's walker draws `unif_rand() * n`. Compare with R's
`src/main/random.c` for the reference version before changing it.

Fix direction: fix `RRandom.walker` to draw as R does, then add the two cases above as tests. `RRandom.sample_int` in `gosh`
(`src/metafopy/methods/gosh.py`) passes `prob` and `replace=True` and may reach the branch for large `k`; not checked.

Done: 2026-11-22 - agents/tasks/direct-tests-for-metafopy-helpers/tasks-1.md Task 6 (f01a470): `RRandom.walker` draws as R does; src/tests/test_rng.py checks the two R cases. Line added by the TODO review of 2026-11-25.

## Public metafopy helpers with branches have no direct test

<!-- doc-counts: accept-start found on 2026-11-21 - a dated record, not a claim about the present -->
Found on 2026-11-21 by the first auditme audit (`agents/audit-reviews/review-1.md`, question T1, at `31d809f`): 162 functions under
`src/metafopy` that branch have no test calling them directly (under the T1 rulings that review records). Most are public helpers that the
tests reach only through a higher-level function. The per-function list is in `agents/audit-reviews/ledger/T1.jsonl`: run
`python3 ~/.claude/skills/auditme/checks/phaseb.py report . --question T1`. Decision D4 of that review (answered 2026-11-21) files the
catch-up here, one item per package.
<!-- doc-counts: accept-end -->

Cause: tests were written per feature against the public entry points (`rma_uni`, `escalc`, `selmodel`, ...), so a helper is tested only
through its caller, which T1 does not count for a public function.

Fix direction: a spec with `/specdev` first. It chooses which helpers deserve a direct test (the branchy numerics and formatters first), and
which should become private, or stay covered through their callers with a ledger dismissal giving the reason. Then a task list.

Spec: `agents/specs/direct-tests-for-metafopy-helpers/spec.md`; tasks: `agents/tasks/direct-tests-for-metafopy-helpers/tasks-1.md`.

Done: 2026-11-22 - agents/specs/direct-tests-for-metafopy-helpers/spec.md, agents/tasks/direct-tests-for-metafopy-helpers/tasks-1.md.

## Numerical cores have no property-based tests

<!-- doc-counts: accept-start found on 2026-11-21 - a dated record, not a claim about the present -->
Found on 2026-11-21 by the first auditme audit (`agents/audit-reviews/review-1.md`, question T2, at `31d809f`): 144 pure functions with
well-defined domains have no hypothesis test. 132 of them are under `src/metafopy`, and the rest under `src/audit` and `bin`. The only
property tests (`src/tests/correctness/test_properties.py`) work on whole fits. Each finding in `agents/audit-reviews/ledger/T2.jsonl` states
the property to test. Decision D5 of that review (answered 2026-11-21) files it here as one item.
<!-- doc-counts: accept-end -->

Cause: the functions were checked against R fixtures at fixed points, never over their domains.

Fix direction: a spec with `/specdev`, starting with the numerical cores, where a property catches a real bug. These are `core/bvn.py`,
`core/dbinom.py`, `core/farebrother.py`, `core/tukey.py`, `core/nchg.py`, the distribution functions in `methods/emm_adjust.py`, the weight
functions in `models/sel_spec.py`, and `models/sel_lik.py::map_delta`/`map_inverse`. Then the formatting helpers, then the harness.

Spec: `agents/specs/property-tests-for-metafopy-helpers/spec.md`; tasks: `agents/tasks/property-tests-for-metafopy-helpers/tasks-1.md`.

Note 2026-11-22: the T2 findings under `src/audit` and `bin` move to the item "Audit-harness and bin helpers with branches have no
direct test" (decision D2 of `agents/reviews/property-tests-for-metafopy-helpers-spec.md`); this item now covers `src/metafopy` only.

Done: 2026-11-22 - agents/specs/property-tests-for-metafopy-helpers/spec.md,
agents/tasks/property-tests-for-metafopy-helpers/tasks-1.md; the src/audit and bin findings moved to the harness item (D2).

## `qtukey` raises ZeroDivisionError where R returns NaN

<!-- doc-counts: accept-start found on 2026-11-22 - a dated record, not a claim about the present -->
Found on 2026-11-22 by the property test of `qtukey` (Task 3 of `agents/tasks/property-tests-for-metafopy-helpers/tasks-1.md`), at `f1bad68`.
`metafopy.core.tukey.qtukey(0.25, 17, math.inf)` raises `ZeroDivisionError: division by zero` (`src/metafopy/core/tukey.py:194`). So do
`(0.01, 30, 100)`, `(0.1, 17, 100)` and `(0.05, 50, 5)`: a scan of p in {0.01, 0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.99}, nmeans in
{2, 3, 5, 10, 17, 30, 50} and df in {2, 3, 5, 10, 30, 100, 1000, 1e6, inf} raised for 53 of the 504 combinations, all with 17 or more means.
R 5.2-1's base `qtukey(0.25, 17, Inf)` and `qtukey(0.25, 17, 1e6)` return `NaN` with the warnings "convergence failed in 'qtukey'" and "NaNs
produced" (`LC_ALL=C.UTF-8 Rscript`, R library `/Users/simonb/src/metafopy/.audit/Rlib`).
<!-- doc-counts: accept-end -->

Cause: for a small p and many means `ptukey` is flat at 0 around the start value, so `valx1 - valx0` is 0 in the secant step
(`src/metafopy/core/tukey.py:194`). C and R divide to a non-finite number and carry on; Python raises. The callers
`src/metafopy/methods/emm_adjust.py:125` and `:231` (Tukey adjustment of a family of 17 or more means) have no handler. Whether the port's
`return ans` after 50 iterations also differs from R's NaN on non-convergence is not checked.

Fix direction: return `NaN` with R's warning as R does; this changes an output, so it needs the operator's confirmation first. The test
`src/tests/test_tukey.py` narrows `nmeans` to 2 to 10 with a comment; widen it to 2 to 50 when this is fixed.

Spec: none (small item); tasks: `agents/tasks/qtukey-nan/tasks-1.md`.

Done: 2026-11-22 - agents/tasks/qtukey-nan/tasks-1.md Task 1 (4625d10); approved in agents/reviews/order-r-parity-fixes-from-property-tests-specs.md item 1.

## `weibull_shape_start` stops at its start value for large shapes

<!-- doc-counts: accept-start found on 2026-11-22 - a dated record, not a claim about the present -->
Found on 2026-11-22 by the property test of `weibull_shape_start` (Task 3 of `agents/tasks/property-tests-for-metafopy-helpers/tasks-1.md`),
at `f1bad68`. For mean 1 and sd 0.14836888830451764 (the coefficient of variation of a Weibull shape of 8),
`weibull_shape_start(1.0, 0.14836888830451764)` returns 7.94188553535, its start value `(mean/sd)^1.086` = 7.94185 to five digits. R's
`nlminb(start, objective, lower = 1e-3, upper = Inf)` with the same start and objective returns 8 (to ten digits). The coefficient of variation
of the returned shape is off by 0.7% at a shape of 8 and 2.3% at 20; at shapes of 0.5 to 4 it is within 1e-5.
<!-- doc-counts: accept-end -->

Cause: suspected, not confirmed: the L-BFGS-B call `lbfgsb` in `src/metafopy/effects/fivenum_estimators.py` (`ftol` 1e7 times epsilon, `gtol`
0) stops once the squared-error objective, already near 1e-6, changes by less than `ftol`; `nlminb` uses a relative tolerance of 1e-10. The
only caller is `src/metafopy/effects/fivenum_estimators.py:348`, which uses the shape as a start for a later fit, so the effect on a final
estimate is not measured.

Fix direction: make the optimiser reach R's stop for this one-parameter problem (a root find on the coefficient of variation would do);
this changes an output, so it needs the operator's confirmation first. Then remove the `xfail` marker of
`src/tests/test_conv_fivenum_methods.py::test_weibull_shape_start_property_reproduces_the_coefficient_of_variation` (strict, so it fails once
fixed).

Spec: none (small item); tasks: `agents/tasks/weibull-shape-start/tasks-1.md`.

Done: 2026-11-22 - agents/tasks/weibull-shape-start/tasks-1.md Task 1 (d8ee4d8); approved in agents/reviews/order-r-parity-fixes-from-property-tests-specs.md item 2.

## `make_unique` renames a label that occurs once when it collides with a generated one

<!-- doc-counts: accept-start found on 2026-11-22 - a dated record, not a claim about the present -->
Found on 2026-11-22 by the property test of `make_unique` (Task 8 of `agents/tasks/property-tests-for-metafopy-helpers/tasks-1.md`).
`metafopy.metadata.make_unique(['a', 'a', 'a.1'])` returns `('a', 'a.1', 'a.1.1')`: the label `a.1` that the caller supplied is renamed
to `a.1.1`. R's `make.unique(c("a", "a", "a.1"))` returns `"a" "a.2" "a.1"`, the case `?make.unique` documents (`LC_ALL=C.UTF-8 Rscript`,
metafor 5.2-1). The hypothesis shrunk example is `['a', 'a', 'a.1']`.
<!-- doc-counts: accept-end -->

Cause: `make_unique` in `src/metafopy/metadata.py` (lines 31 to 50) checks a candidate only against the labels it has already emitted
(`seen`), so a later input label that equals a generated one is treated as a duplicate. R's `make.unique` keeps every first occurrence and
generates a suffix that avoids every input label. The caller at `src/metafopy/metadata.py:359` makes the study labels (`slab`) shown in
output. `metafopy.effects.datatools.make_names` with `unique=True` calls it too; whether that path shows the same fault is not checked.

Fix direction: seed `seen` with the set of all input labels before generating suffixes; this changes an output, so it needs the operator's
confirmation first. Then remove the strict `xfail` marker of
`src/tests/test_name_matching_properties.py::test_make_unique_keeps_first_occurrences`.

Spec: none (small item); tasks: `agents/tasks/make-unique-first-occurrences/tasks-1.md`.

Done: 2026-11-22 - agents/tasks/make-unique-first-occurrences/tasks-1.md Task 1 (31f6e7d); approved in agents/reviews/order-r-parity-fixes-from-property-tests-specs.md item 3.

## `make_names(unique=True)` keeps the input order where R puts the changed names last

<!-- doc-counts: accept-start found on 2026-11-22 - a dated record, not a claim about the present -->
Found on 2026-11-22 while fixing `make_unique` (`agents/tasks/make-unique-first-occurrences/tasks-1.md`, Task 1).
`metafopy.effects.datatools.make_names(['a b', 'a b', 'a.b'], unique=True)` returns `['a.b', 'a.b.1', 'a.b.2']`. R's
`make.names(c("a b", "a b", "a.b"), unique = TRUE)` returns `"a.b.1" "a.b.2" "a.b"` (`LC_ALL=C.UTF-8 Rscript`, metafor 5.2-1).
<!-- doc-counts: accept-end -->

Cause: R's `make.names` body is `o <- order(names != names2); names2[o] <- make.unique(names2[o])` (read with `print(body(make.names))`
in `Rscript` on 2026-11-22), so names that `make.names` left unchanged come first and keep their label, and the changed ones are made unique
after them. `make_names` in `src/metafopy/effects/datatools.py` calls `metafopy.metadata.make_unique` on the names in input order.

Fix direction: order the names as R does before calling `make_unique`, then put them back in input order. This changes an output, so it needs
the operator's confirmation first (on 2026-11-22 the operator chose to leave it as it is for the `make_unique` fix). Then remove the strict
`xfail` marker of `src/tests/test_name_matching_properties.py::test_make_names_unique_orders_changed_names_last`.

Spec: none (small item); tasks: none yet.

Done: 2026-11-22 - branch fix/make-names-unique-order: make_names orders names as R before make_unique; test_make_names_unique_orders_changed_names_last no longer xfail (operator approved the output change 2026-11-22).

## Audit-harness and bin helpers with branches have no direct test

<!-- doc-counts: accept-start found on 2026-11-21 - a dated record, not a claim about the present -->
Found on 2026-11-21 by the first auditme audit (`agents/audit-reviews/review-1.md`, question T1, at `31d809f`): 108 functions under
`src/audit` (most in `rlib.py`, `transpile.py`, `pycall.py`, `generate.py` and `apidiff.py`), and 9 in `bin/logo.py`,
`bin/metafor-audit.py` and `bin/platform-probe.py`, branch and have no direct test. The list is in
`agents/audit-reviews/ledger/T1.jsonl`. Decision D4 of that review (answered 2026-11-21) files it here.
<!-- doc-counts: accept-end -->

Cause: the harness is exercised end to end by `bin/metafor-audit.sh --recall` and by a few step tests, not function by function.

Fix direction: a spec with `/specdev`. It decides which harness functions need direct tests (the R-library shims in `rlib.py` and the
transpiler first), and dismisses the rest in the ledger with the reason that the recall check covers them.

Note 2026-11-22: this item also takes the T2 (property test) findings under `src/audit` and `bin`, moved from the item "Numerical cores
have no property-based tests" (decision D2 of `agents/reviews/property-tests-for-metafopy-helpers-spec.md`). The list is in
`agents/audit-reviews/ledger/T2.jsonl`.

Spec: `agents/specs/direct-tests-for-the-audit-harness/spec.md`; tasks: `agents/tasks/direct-tests-for-the-audit-harness/tasks-1.md`.

Done: 2026-11-22 - agents/specs/direct-tests-for-the-audit-harness/spec.md, agents/tasks/direct-tests-for-the-audit-harness/tasks-1.md; group D and bin/logo.py dismissed in the ledger (D1, D4).

## Recall check due after the `ast()` move

<!-- doc-counts: accept-start found on 2026-11-23 - a dated record, not a claim about the present -->
Found on 2026-11-23 by `/todo-review`: Task 3 of `agents/tasks/direct-tests-for-the-audit-harness/tasks-1.md` moved R's `ast()` unchanged from
`src/audit/r/runscripts.R` into `src/audit/r/common.R` (merged in `8a042d7`), and that list's Task 10 Notes say `bin/metafor-audit.sh
--recall` is due after the move and that the operator starts it. No run since the merge is recorded.
<!-- doc-counts: accept-end -->

Cause: the recall check runs only when the operator starts it; neither CI nor a hook runs it, since it needs the pinned R library.

Fix direction: run `bin/metafor-audit.sh --recall` from the main checkout. If it reproduces every earlier audit's findings, move this item to
`DONE.md` naming the run; if it misses one, fix the harness in `src/audit/data/` as `AGENTS.md` says, and file what it found with `/todo-add`.

Done: 2026-11-23 - `bin/metafor-audit.sh --recall` at `f6d82a8` (run `.audit/runs/recall-20261123-061000/recall.md`, 05:09-05:32 UTC): 176 of 176 items of audits 4, 5 and 6 reproduced; `a6-glmm-um-rs` listed apart as oracle moved (recorded 2026-11-02).

## R-library shims disagree with R

Found on 2026-11-22 by the direct tests of the audit harness (`src/tests/test_harness_rlib.py`, strict `xfail` cases in `DISAGREE`), against R
values recorded in `src/tests/reference/audit/snippets.json`:

- `audit.rlib.r_as_dataframe` of an unnamed matrix has no `V1`, `V2` column names (snippet `as_dataframe_matrix`);
- `audit.rlib.r_as_numeric` of a single string fails with "iteration over a 0-d array" (`as_numeric_text`);
- `audit.rlib.r_cbind` with named arguments gives no column names (`cbind_named`);
- `audit.rlib.r_class` gives `float` for a number where R gives `numeric`, and one name for a matrix where R gives `matrix` and `array`
  (`class_numeric`, `class_matrix`);
- `audit.rlib.r_inherits` of a number against `numeric` is false (`inherits_number`);
- `audit.rlib.r_isna` of a data frame gives a frame with other column names (`isna_data_frame`);
- `audit.rlib.r_length` of `NULL` is 1 where R gives 0 (`length_null`);
- `audit.rlib.r_list` loses a positional argument that comes beside a named one (`list_mixed`);
- `audit.rlib.r_matrix` drops `dimnames` (`matrix_dimnames`);
- `audit.rlib.recycled` leaves two arrays of different length to numpy, which raises where R recycles (`recycled_operands`);
- `audit.rlib.r_seq` with `length.out` and `to` counts up from 1 where R counts back from `to` (`seq_length_out_with_to`);
- `audit.rlib.r_tail` of a dict is not indexed by position and fails (`tail_list`).

Cause: each shim was written for the calls the audited scripts make, not for R's full behaviour.

Fix direction: change the harness shim to R's behaviour (or document the narrower contract in its docstring and drop the case), then run
`bin/metafor-audit.sh --recall`, since a harness change can change what an audit reports. Remove the matching `DISAGREE` entry in the same change.

Spec: `agents/specs/r-library-shims-follow-r/spec.md`; tasks: `agents/tasks/r-library-shims-follow-r/tasks-1.md`.

Done: 2026-11-23 - agents/specs/r-library-shims-follow-r/spec.md, agents/tasks/r-library-shims-follow-r/tasks-1.md; recall .audit/runs/recall-20261123-092117/recall.md: 176 of 176 items of audits 4, 5 and 6 reproduced, `a6-glmm-um-rs` apart as oracle moved; list_mixed refused (D1).

## Ten `src/metafopy` functions newly flagged as having no direct test

<!-- doc-counts: accept-start found on 2026-11-22 - a dated record, not a claim about the present -->
Found on 2026-11-22 by the T1 re-judge (a branching function has no direct test, brief version 6) in Task 2 of
`agents/tasks/direct-tests-for-the-audit-harness/tasks-1.md` (commit `0425563`), which recorded them in
`agents/specs/direct-tests-for-the-audit-harness/open-after-rejudge.md` under "Outside this list" and did not test them. Still open in
`phaseb.py report . --question T1` on 2026-11-23 at `58c7418`:

- `src/metafopy/bias/fsn.py::FsnResult.summary`, `bias/hc.py::HcResult.summary`, `bias/regtest.py::RegtestResult.summary`,
  `bias/tes.py::TesResult.summary`, `bias/trimfill.py::TrimfillResult.summary` (with `showfit=True`): tests reach each only through `str()`;
- `src/metafopy/core/labelled.py::RFrame.text` and `SparseVCovMat.text`: reached only through `__str__`;
- `src/metafopy/core/numderiv.py::hessian_calculus`: reached only through `hessian_by_package`;
- `src/metafopy/models/mv_result.py::RMAMVResult.R` (with a mapping given and with none) and `formula_text` (through
  `RMAMVResult.formulas`, with and without a random term).
<!-- doc-counts: accept-end -->

Cause (from the verdicts' reasons; the brief versions were not compared): brief version 6 does not count a one-line wrapper's caller (`str()`, `__str__`, a delegating function) as a direct test of a public
candidate, so these verdicts turned open on re-judging.

Fix direction: a direct test for each, asserting the value its R counterpart prints or returns (the existing `str()` tests already compare
with R, so their expected text can be reused); no metafopy output changes. Then re-judge T1 for these files (`phaseb.py plan/check/merge`)
and check `phaseb.py report . --question T1` lists none of them.

Done: 2026-11-23 - branch test/direct-tests-ten-metafopy: a direct test for each of the ten in src/tests/test_bias.py, test_labelled_print.py, test_audit5_numerics.py and test_rma_mv.py, checked against R reference text, R runs of 2026-11-23 or an analytic Hessian. The ledger was not re-judged: the T1 brief moved to version 7 on 2026-11-23, so `phaseb.py plan` re-plans every candidate; the next audit refreshes these verdicts (operator choice, 2026-11-23). The test of `RMAMVResult.R` found the defect filed as "`RMAMVResult.R` returns a known correlation matrix as given, not cut and scaled as R stores it".

## `RMAMVResult.R` returns a known correlation matrix as given, not cut and scaled as R stores it

<!-- doc-counts: accept-start found on 2026-11-23 - a dated record, not a claim about the present -->
Found on 2026-11-23 by the direct test of `RMAMVResult.R`
(`src/tests/test_rma_mv.py::test_known_correlation_matrix_is_cut_to_the_levels_with_data`, strict `xfail`): for a fit with
`R={'species': <8 x 8 matrix>}` on data with six species, R metafor 5.2-1 gives `res$R$species` as the 6 x 6 matrix of the levels with
data, sorted (`sp1 sp3 sp4 sp6 sp7 sp8`) and scaled by `Rscale` (`all.equal(res$R$species, Rsp[lev, lev])`); metafopy returns all eight
levels as given.
<!-- doc-counts: accept-end -->

Cause: `rma.mv` replaces each given matrix by `R[[j]][s.levels[[j]], s.levels[[j]]]` and then applies `Rscale`
(`.audit/source/metafor/R/rma.mv.R:1484-1510`) before storing it; `RMAMVResult.R` in `src/metafopy/models/mv_result.py:334` returns
`self.spec['R']` unchanged. Whether the fit itself uses the cut and scaled matrix (so only the stored attribute differs) is not checked.

Fix direction: return the matrix the fit used, cut to the levels with data and scaled as `Rscale` says; this changes an output, so it needs
the operator's confirmation first. Then remove the strict `xfail` marker of that test.

Done: 2026-11-23 - branch fix/rma-mv-stored-r: rma_mv keeps the matrices the fit already used (cut to the levels with data and scaled by `Rscale`, `src/metafopy/models/rma_mv.py` near line 911) as `RMAMVResult.R_used`, and `RMAMVResult.R` returns them; the fit was unchanged, since it already used them. `test_known_correlation_matrix_is_cut_to_the_levels_with_data` no longer xfail (operator approved the output change 2026-11-23).

## CI fails three numerical tests that pass on a local macOS run

<!-- doc-counts: accept-start found on 2026-11-24 - a dated record, not a claim about the present -->
Found on 2026-11-24 in CI run 45270718992 (commit `93fea02`, Python 3.14.8, numpy 2.5.4, scipy 1.18.1 on every runner, as on the local
`.venv`), the first run whose test jobs got past `uv sync --locked`: every earlier run since at least `58c7418` (2026-11-23) stopped there,
until `93fea02` declared `exclude-newer` in `pyproject.toml`. Failing on ubuntu-26.04, macos-26 and windows-2025-vs2026:

- `src/tests/correctness/test_derived.py::test_derived[ls.vif.reestimate.ML.bcg2]`: `numpy.linalg.LinAlgError: Singular matrix`;
- `src/tests/test_docs_examples.py::test_page_examples_run[differences.md]`: `differences.md line 1442: InputError: No missing values
  allowed in 'alpha_init'.`

Failing on ubuntu-26.04 only: `test_derived[ls.vif.REML.bcg2]`, location vif `4.723135238933293` against the reference
`4.723144269851787` (tolerance `1e-06`).

On 2026-11-24, on macOS arm64 at `93fea02`, all three pass run alone, and the four `ls.vif` cases of `test_derived.py` pass run together.
<!-- doc-counts: accept-end -->

Cause: unconfirmed. Library versions match, and the macos-26 runner is arm64 like the local run, so a BLAS or CPU difference is not the
first suspect. CI runs the whole suite in one process with `uv run pytest --mpl --cov --cov-report=term-missing`; state left by an earlier
test, or the coverage tracer, are the suspects. All three cases fit a location-scale model on `dat.bcg`. The `differences.md` example
(around line 1442) is the one where R stops with "No missing values allowed in 'alpha.init'" on
`rma(yi, vi, mods = ~ablat * alloc, scale = ~ablat)` and metafopy is documented to fit; on CI metafopy raises R's error, so its
computed `alpha` start is NaN there. A NaN or ill-conditioned start is the suspected common symptom.

Fix direction: reproduce first - run `uv run pytest --mpl --cov` over the whole suite locally, then bisect by module; then fix the cause in
`src/metafopy/`, or record a platform difference in `docs/differences.md` and `src/audit/data/known.toml` if it is one. Until then the
`test` jobs of CI stay red, which hides any new failure.

Note 2026-11-24: causes found from CI run 45335133105 (commit `00f7fda`); test order and coverage are not them (`test_coverage.py` then
the `ls.vif` cases, and the whole of `test_derived.py`, pass locally with `--mpl --cov`, and the local `.venv` matches `uv sync --locked
--group interactive`). Four cases, all ill-conditioned location-scale fits on `dat.bcg`:

- `differences.md` line 1442: with the three NA studies dropped (k = 10, five location columns) one study has leverage 1, so its HE residual
  in `start_alpha` (`src/metafopy/models/rma_ls_fit.py:312-321`) is zero in exact arithmetic; locally it is `2.3e-14` and the fit goes on,
  on CI the start is NaN and metafopy raises R's own error. The documented difference is a local round-off artefact.
- `ls.vif.reestimate.ML.bcg2`: the singular matrix is in the test's reference fit (`ls_reference_fit`,
  `src/tests/correctness/formulas.py:3111`, `numpy.linalg.inv` of the information), with `year` uncentred in both parts.
- `ls.vif.REML.bcg2`: metafopy's location vif is `4.723135` (ubuntu) and `4.723162` (windows) against the reference `4.723144` on every
  runner, so metafopy's optimiser end point moves with the platform.
- `ls.permutest.location.exact.ML.z.bcglat` (windows only): p `0.61694` against a reference upper bound `0.61616`, a difference of
  exactly 1/1287, one permutation on the other side of a near-tie.

Spec: `agents/specs/location-scale-fits-stable-across-platforms/spec.md`; tasks: `agents/tasks/location-scale-fits-stable-across-platforms/tasks-1.md`.

Note 2026-11-24: the task list is done and the branch passes the full local run on macOS arm64 (log in the main checkout's `ralpher-logs/location-scale-fits-stable-across-platforms/tasks-1/final-tests.log`). This item moves to `DONE.md` once the CI run of the merge commit is green on every runner; check with `gh run list --branch main --limit 3` and `gh run view <id> --log-failed`.

Done: 2026-11-24 - agents/specs/location-scale-fits-stable-across-platforms/spec.md, agents/tasks/location-scale-fits-stable-across-platforms/tasks-1.md (merged 611b1d2), and the identity-polish fix a90e402 for the Windows failure that merge exposed; CI run 45483912859 at 6f6e536 green on ubuntu, macOS and Windows. ls.permutest.location.exact.ML.z.bcglat stays a strict-xfail mismatch, pending the item "Location-scale fits can stop at a lower local maximum than the test reference".

## Location-scale fits can stop at a lower local maximum than the test reference

<!-- doc-counts: accept-start found on 2026-11-24 - a dated record, not a claim about the present -->
Found on 2026-11-24 while measuring `ls.permutest.location.exact.ML.z.bcglat` on macOS arm64 at `282a6b9`
(`agents/specs/location-scale-fits-stable-across-platforms/measurements.md`). On 8 of the 1210 regular permutations (indices 68, 264, 433, 651,
805, 979, 1110, 1278 in `distinct_label_orders` order) metafopy's `z` differs from the test reference's by more than 1e-4. On permutation 68
metafopy and R both stop at log-likelihood `-12.58248229` (alpha `[-0.778, -0.951]`); the test's reference fit reaches the higher
`-12.57323737` (alpha `[-3.042, 2.526]`). Permutations 264 and 433 likewise.
<!-- doc-counts: accept-end -->

Cause: unconfirmed. The likelihood has at least two local maxima on these permutations; metafopy and R share the lower one, the reference
fit, which starts elsewhere, reaches the higher.

Fix direction: decide which maximum metafopy should report (the higher one is the better fit, but R's is the lower), compare R's behaviour on
the eight permutations, and if metafopy should search more starts, write a spec first. Filed apart from
`agents/specs/location-scale-fits-stable-across-platforms/spec.md`, whose decision D3 checks the exact permutation cases against widened
bounds only.

Note 2026-11-24: permutation 433 alone puts metafopy one over the reference bound of `ls.permutest.location.exact.ML.z.bcglat`, now a
strict-xfail mismatch naming this item; remove its `status = "mismatch"` once this item is fixed.

Note 2026-11-25: at `9bb0947` the reference fit agrees with metafopy on six of the eight permutations and reaches the higher maximum only on 433
and 1278; on all eight a second, higher interior maximum exists (a 15-start sweep). The operator chose that metafopy reports the higher maximum.

Spec: agents/specs/location-scale-fits-reach-the-higher-maximum/spec.md (approved 2026-11-25); tasks:
agents/tasks/location-scale-fits-reach-the-higher-maximum/tasks-1.md.

Done: 2026-11-25 - agents/specs/location-scale-fits-reach-the-higher-maximum/spec.md, agents/tasks/location-scale-fits-reach-the-higher-maximum/tasks-1.md.

## Identity-link location-scale fits can stop below a higher maximum on the face `tau2 = 0`

<!-- doc-counts: accept-start found on 2026-11-25 - a dated record, not a claim about the present -->
Found on 2026-11-25 at `9bb0947` while prototyping `agents/specs/location-scale-fits-reach-the-higher-maximum/spec.md` (macOS arm64): on the data of
`ls.permutest.location.exact.ML.z.bcglat` fitted with `link='identity'`, 83 of the 1287 permutations of the location model have a higher maximum
than metafopy's single-start fit reaches, most of them on the face `tau2 = 0` of one `lat` group (a valid boundary estimate under this link). No
start kind tried (slope reflection, a start just inside that face, a start mapped from the log-link fit) recovered more than 12 of the 83.
<!-- doc-counts: accept-end -->

Cause: the identity-link fit (`fit_rma_ls` in `src/metafopy/models/rma_ls_fit.py`, then `rma_ls_opt.polish_identity`) starts once, from
`start_alpha`, as metafor does; the log-link restarts of the spec above leave this link out (approved choice, 2026-11-25).

Fix direction: design starts for the identity link (one per group with that group's `tau2` near zero is untested) and a guard on the active face
(the information on the face, as `formulas.ls_face_basis` in `src/tests/correctness/formulas.py` builds it); measure before writing a spec. Do after
the log-link spec ships, so its `restarts` setting and tests are in place.

Note 2026-11-25: the log-link restarts in `fit_rma_ls` and `control['restarts']` are in place (spec `agents/specs/location-scale-fits-reach-the-higher-maximum/spec.md`); this item's identity-link fix can now build on them.

Spec: agents/specs/identity-link-location-scale-fits-reach-the-higher-maximum/spec.md; tasks: agents/tasks/identity-link-location-scale-fits-reach-the-higher-maximum/tasks-1.md.

Done: 2026-11-26 - agents/specs/identity-link-location-scale-fits-reach-the-higher-maximum/spec.md, agents/tasks/identity-link-location-scale-fits-reach-the-higher-maximum/tasks-1.md.

## Auditor rev 133ca2c reports unaccepted hits under three new rules

<!-- doc-counts: accept-start found on 2026-11-24 - a dated record, not a claim about the present -->
Found on 2026-11-24 when the auditor hooks' `rev` in `.pre-commit-config.yaml` was moved from `3e232368c42ae4147aa8607ac73570adfc3f786f` to
`133ca2c819d32fbc369ff921c1eba491ab36e222` (commit `d35c7a7`): the pre-push hook `auditme-all` refused the push of `main` with 29 unaccepted hits,
all under rules the earlier rev does not have. The bump was reverted so the CI fix could be pushed (operator choice, 2026-11-24).

- `discarded-tuple-return` (a returned tuple is thrown away): `src/metafopy/plot/gosh.py:280`, `:282`, `:295`, `src/metafopy/plot/infl.py:111`,
  `:266`, `src/metafopy/plot/llplot.py:278`, `src/metafopy/plot/profile.py:83`, `src/metafopy/plot/radial.py:194`, `src/metafopy/plot/rma.py:77`,
  `:90`, `src/metafopy/plot/selmodel.py:230` (each discards `metafopy.plot.plain.plain_plot`'s tuple), `src/tests/correctness/test_derived.py:343`,
  `src/tests/test_glmm_extras.py:141`;
- `assert-never-missing` (an `if/elif` chain on a string ends in a fall-through `else`, not `typing.assert_never`): `src/audit/pycall.py:88`,
  `src/metafopy/bias/fsn.py:96`, `src/metafopy/core/padjust.py:69`, `src/metafopy/effects/measures.py:1999`, `src/metafopy/methods/anova.py:195`,
  `src/metafopy/methods/emm_adjust.py:223`, `:308`, `src/metafopy/methods/emm_contrasts.py:221`, `src/metafopy/models/mv_structs.py:538`,
  `src/metafopy/models/tau2.py:353`, `src/metafopy/plot/forest.py:1238`, `src/metafopy/plot/labbe.py:356`, `src/metafopy/plot/rutils.py:339`;
- `pure-name-has-side-effect` (a query-like name with a side effect): `src/audit/steps.py:98`, `src/metafopy/core/rng.py:267`,
  `src/tests/auditsnippets.py:44`.
<!-- doc-counts: accept-end -->

Cause: the new rules are stricter than the code was written to; each hit is either a real cleanup or a site to accept with a reason.

Fix direction: move the rev to `133ca2c` again on a branch, then fix or accept each hit (`# auditme: accept[<rule>] <reason>`); an
`assert-never-missing` fix that changes which input raises changes behaviour, so check each chain's `else` before replacing it. Push only when
`pre-commit run auditme-all --hook-stage manual --all-files` passes.

Done: 2026-11-26 - branch chore/auditor-2107437: the auditor hooks moved to rev `2107437` (0.3.0), with `language_version: python3.14` on both hooks (the rev runs them as `language: python`) and CI fetching the public rules repository `bnomis/auditor-rules` at `f0ccb9a` into `AUDITOR_RULES_PATH`. At that rev 28 hits remained (`src/tests/correctness/test_derived.py:343` no longer fired): each `discarded-tuple-return` names its discard with `_ =`; each `assert-never-missing` chain is accepted with a scoped reason, since every subject is a plain `str` and each trailing `else` is a real arm or the domain error for unknown input; `check_versions` in `src/tests/auditsnippets.py` became `require_pinned_versions`, and `check_r` and `get_rng` are accepted.

## `rma_mv` prints some coefficient labels unlike R, and the print tests skip them for a partly stale reason

<!-- doc-counts: accept-start found on 2026-11-26 - a dated record, not a claim about the present -->
Found on 2026-11-26 at `900698c` (macOS arm64) during a `TODO.md` review, by comparing metafopy's summaries with the R fixtures of the cases the
print tests skip with "coefficient labels follow the formula engine" (`src/tests/test_rma_mv.py:185`, `NAMES_DIFFER`, and
`src/tests/test_robust.py:159`, both since `88dbd52`, 2026-10-13):

- `ass_mods`, `ass_mods_t`: R prints `factor(deltype)general`, `factor(deltype)overt`; metafopy prints `deltypegeneral`, `deltypeovert`;
- `ber_un_mods`: R prints `outcomeAL:I(year - 1985)`; metafopy orders the interaction the other way, `I(year - 1985):outcomeAL`; its `QM` also
  prints `76.7085` against R's `76.7084`;
- `uni_cs_btt`: the label now matches R (`^`); the summary differs only in wrapping, since metafopy breaks the 81-character coefficient table at
  `ci.ub` where R prints it on one line;
- `kon_btt`: both summaries are identical, so its skip is stale.

`docs/differences.md` records none of these.
<!-- doc-counts: accept-end -->

Cause: unconfirmed. `metafopy.formula` names a `factor(x)` term's columns and orders an interaction's factors the formulaic way, not as R's
`model.matrix` does; the wrapping difference is in `metafopy.printing.fmt_wrapped_table` or in the width the coefficient table is measured at.

Fix direction: make the column names and interaction order follow R's `model.matrix` (check the other formula users, such as `rma_uni` and `rma_ls`,
on the same terms), find why R keeps the 81-character table on one line, then drop the skips that pass and record any difference that remains in
`docs/differences.md`. Check the `QM` digit against R before treating it as a tolerance.

Spec: agents/specs/coefficient-names-and-print-tests-follow-r/spec.md; tasks: agents/tasks/coefficient-names-and-print-tests-follow-r/tasks-1.md.

Done: 2026-11-27 - agents/specs/coefficient-names-and-print-tests-follow-r/spec.md, agents/tasks/coefficient-names-and-print-tests-follow-r/tasks-1.md.

## A two-factor interaction with neither main effect gets other columns than in R

<!-- doc-counts: accept-start found on 2026-11-27 - a dated record, not a claim about the present -->
Found on 2026-11-27 at `e9a5f1d` (macOS arm64, R 4.6.2) while writing `agents/specs/coefficient-names-and-print-tests-follow-r/spec.md`, which
leaves it out of scope (its review item S6, approved 2026-11-27): on a small data frame with `deltype` (three levels) and `outcome` (two),
`model.matrix(~ deltype:outcome)` gives seven columns (`(Intercept)`, then `deltypecovert:outcomeAL` to `deltypeovert:outcomePD`, both factors
coded in full), while `metafopy.formula.design_matrix('~ deltype:outcome')` gives six (`intrcpt`, `outcomePD`, then the four `deltypegeneral` and
`deltypeovert` products), coding the second factor by contrasts.
<!-- doc-counts: accept-end -->

Cause: unconfirmed. formulaic and R choose differently which factors of a term without its marginal terms are coded in full; R's rule is in
`stats::model.matrix` (the term's factors that are not contained in an earlier term are given full indicator coding).

Fix direction: check what metafor then does with R's rank-deficient seven columns (it drops redundant columns with a note) and match the columns
and names it ends with; measure before deciding whether it needs a spec. Do after the spec above ships, since both change `design_matrix`.

Note 2026-11-27: the coefficient-names spec it waited for shipped in `e2438a2`; nothing blocks it now.
Spec: `agents/specs/factor-coding-follows-r-model-matrix/spec.md`; tasks: `agents/tasks/factor-coding-follows-r-model-matrix/tasks-1.md`.

Done: 2026-11-27 - agents/specs/factor-coding-follows-r-model-matrix/spec.md, agents/tasks/factor-coding-follows-r-model-matrix/tasks-1.md.

## Published `rma_mv` cases for van Houwelingen et al. (2002) and Gleser and Olkin (2009) were never written

Found on 2026-11-26 at `900698c` during a `TODO.md` review: `src/tests/correctness/cases/published.toml:1465` (added in `b0d0bb6`, 2026-11-14) says
both sources "reproduce, but need inline arm-level data or chapter tables; left for Task 13". Task 13 of
`agents/tasks/correctness-mv-robust/tasks-1.md` is done but only files review answers and the predict interval cases; no case id names either source.
Both are seed sources of `agents/specs/correctness-mv-robust/spec.md` (the bivariate UN example on `dat.colditz1994` arm-level log odds, and the FE
example with known V from chapter 19 of the Handbook of Research Synthesis and Meta-Analysis, 2nd ed.).

Cause: the deferral named a task that did not carry the work.

Fix direction: write `published` cases for both, with the arm-level data and the chapter's tables inline as the spec allows; record any value that
does not reproduce as a mismatch with its reason; update the comment at `published.toml:1465`.

Done: 2026-11-27 - `published.vanhouwelingen2002.bivariate.ml.un`, `published.gleser2009.proportions.fe` and `published.gleser2009.logodds.fe` in
`src/tests/correctness/cases/published.toml`; `vblocks` now lets a study with fewer effects read the first columns (`build_v` in
`src/tests/correctness/cases.py`, amended in `agents/specs/correctness-mv-robust/spec.md`).
