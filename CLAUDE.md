# CLAUDE.md
## nc-splice: Non-Canonical Splice Junction Discovery — Implementation Guide

This file instructs Claude Code during implementation. Read it in full before taking any action.

---

## Biological Purpose

This project detects and characterizes non-canonical splice junctions (dinucleotide pairs other than GT-AG, GC-AG, or AT-AC) in the human transcriptome. The analysis pipeline:

1. Identifies non-canonical splice sites in the MANE Select annotation (GENCODE v37/v42)
2. Validates them against RNA-seq data from 17 Geuvadis samples aligned with HISAT2
3. Assesses evolutionary conservation in chimpanzee and mouse using BLASTN

The scientific conclusion — that non-canonical splice sites show strong chimpanzee conservation but poor mouse conservation — depends on the integrity of every filtering threshold, coordinate extraction step, and alignment mode in this pipeline. **Nothing about the biology may be changed without explicit discussion.**

---

## Non-Negotiable Scientific Constraints

**Never silently change any of the following. Before proposing a change, explain the biological rationale and wait for approval.**

| Parameter | Current value | Location | What it controls |
|-----------|-------------|----------|-----------------|
| Minimum junction read support | 100 reads | `sample_analysis.py:extract_pair_seqs()` | Filters alignment noise |
| Flanking window for conservation | 50 bp | `flank_conserved_junction.py` | Size of BLASTN query sequences |
| BLASTN e-value threshold | 1e-5 | `conserved_junction_analysis.sh` | Sensitivity of conservation calls |
| Strong conservation threshold | 1e-40 | `plot_conservation.py` | Interpretation cutoff in figures |
| Moderate conservation threshold | 1e-10 | `plot_conservation.py` | Manual inspection zone |
| Canonical pairs excluded from non-canonical analysis | GT-AG, GC-AG, AT-AC | `mane_validated_junction.py`, `mane_non_canonical_type_distribution.py` | Defines what counts as non-canonical |
| Geuvadis sample IDs | ERR1880{23,25,28,30,31,33,34,35,36,37,40,42,44,57,60,66,78} | `alignment.sh` / `config.yaml` | Which samples are included |
| TieBrush edge-matching flag (`-E`) | enabled for edge-matching mode | `extract_junctions.sh` | Preserves non-canonical junctions at read edges |

These parameters must also be moved into `config/config.yaml` during refactor — **but their values must not change.**

---

## Repository Architecture

```
nc-splice/
├── config/
│   └── config.yaml               # all paths, parameters, sample list
├── workflow/
│   └── Snakefile
├── scripts/                      # Python analysis scripts
├── shell/                        # shell orchestration scripts
├── envs/
│   └── nc-splice.yaml
├── data/
│   └── test/
├── results/                      # pipeline outputs (gitignored content)
├── logs/
├── figures/                      # plots (gitignored content)
├── run_pipeline.sh
├── README.md
├── DEVELOPMENT_PLAN.md
└── CLAUDE.md                     # this file
```

See `DEVELOPMENT_PLAN.md` §2 for the full rationale and directory layout.

---

## Coding Conventions

- **Python:** No global mutable state. All file paths passed as function arguments or CLI flags. Use `argparse` for all scripts. Use `logging` (not `print`) for status messages. No `plt.show()` — save figures and return.
- **Shell:** Every script begins with `set -euo pipefail`. Quote all variable expansions. No inline hard-coded paths — all paths from config or arguments.
- **Git:** All changes committed to the `dev` branch in small, focused commits. One logical change per commit. Merge to `main` only at phase completion after validation. Commit message format: `<type>: <short description>` (e.g., `refactor: add argparse to sample_analysis.py`, `fix: correct junction filename typo`).
- **No overengineering:** No classes where a function works. No abstraction layers that are not called from more than one place. No new dependencies not already in the stack.

---

## Configuration Conventions

- `config/config.yaml` is the single source of truth for all paths and biological parameters
- Shell scripts source config via a small helper; Python scripts receive values as CLI arguments
- Do not add logic to config parsing — it must remain a flat key-value YAML file
- All biological thresholds must appear as named keys in config (see Non-Negotiable Scientific Constraints above)

---

## Input/Output Conventions

- All outputs go under `results/<step>/` or `figures/`
- Log files go under `logs/<step>.log`
- Every script creates its own output directory with `mkdir -p` before writing
- Intermediate files that are inputs to the next step must have stable, predictable names
- No script writes to its own source directory

---

## Rules for Modifying Existing Scripts

1. **Read the script in full before editing.** Understand what it does and why.
2. **Preserve existing logic** unless a change is technically necessary (e.g., removing a hard-coded path, fixing a named bug). Do not improve, simplify, or restructure scientific code beyond what is required by the current task.
3. **Fix only one category of issue per commit.** Do not mix path refactoring with bug fixes.
4. **Known bugs to fix (approved):**
   - `flank_conserved_junction.py`: typo `conserved_jucntions.bed` → `conserved_junctions.bed` (consistent rename in both this script and `conserved_junction_analysis.sh`)
   - `sample_analysis.py` `read_analysis_result()`: `default_result` reads from `em_dir` instead of `default_dir` — fix the one line; do not restructure the function
5. **Do not refactor helpers.py** unless specifically tasked. It is shared and stable.
6. **Do not change plot aesthetics** (colors, fonts, scale, axes labels) — the figures are documented in the paper.

---

## Preference for Small Incremental Changes

- Work on one task from `DEVELOPMENT_PLAN.md` at a time
- Show planned changes before any edit that touches more than 20 lines
- If a task touches multiple files, edit and commit them one file at a time where possible
- Do not batch unrelated changes into one commit

---

## Validation Requirements

After each meaningful change:
- Shell: run the modified script with `bash -n` (syntax check) and on test data if available
- Python: run `python -m py_compile <script>` and invoke with `--help` to confirm argparse works
- After Phase 1 complete: run full test-data pipeline with `bash run_pipeline.sh all`
- After Phase 2 complete: run `snakemake --dry-run` and then `snakemake --cores 2 --use-conda` on test data
- After Phase 3 complete: verify all figures are produced and match reference outputs

---

## Things to Avoid

- Do not introduce Airflow, Kubernetes, AWS Batch, ECS, Terraform, or any database
- Do not add a Python package manager (Poetry, PDM) — conda + pip is sufficient
- Do not add type annotations to existing scripts unless specifically tasked
- Do not add unit tests beyond simple smoke tests unless specifically tasked
- Do not add a Docker container unless specifically requested
- Do not use `subprocess` to call external tools from Python — keep shell and Python logic separate
- Do not claim a feature works until it has been tested on real or test data

---

## Maintenance of DEVELOPMENT_PLAN.md

After completing each task in `DEVELOPMENT_PLAN.md`:
- Mark it complete with `[x]` in the checkbox
- Add a one-line note with the commit hash if something unexpected was found
- Commit the updated `DEVELOPMENT_PLAN.md` in the same commit as the task it closes

If a task reveals a new issue not in the plan, add it as a new line item before addressing it.

---

## Implementation Workflow

Follow this sequence for every development session:

1. **Inspect before editing.** Read the relevant scripts and the current state of `DEVELOPMENT_PLAN.md`. Never edit a file you have not read in this session.

2. **Work on one task at a time.** Pick the next unchecked item from Phase 1, then Phase 2, then Phase 3. Do not jump ahead.

3. **Show planned changes before large edits.** If a proposed change touches more than ~20 lines or multiple files, state what you plan to do and why before making any edit.

4. **Run validation after each meaningful change.** Use `bash -n`, `python -m py_compile`, or a test-data run as appropriate. Report the result before moving on.

5. **Update DEVELOPMENT_PLAN.md when a task is complete.** Mark the checkbox `[x]` and commit the updated plan in the same commit.

6. **Stop and report blockers.** If you cannot complete a task without changing biological behavior, introducing a non-trivial dependency, or making an irreversible change — stop. Explain what the blocker is and what options exist. Do not invent a workaround that alters scientific logic.

7. **Commit to `dev` after each task.** Small, focused commits. Do not accumulate changes across multiple tasks before committing.
