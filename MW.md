MW Snakemake layout and conventions

Purpose

This document describes the conventions and organization used for Snakemake "mw-*" metaworkflows in this workspace so future agents and humans can find and modify workflow components reliably.

Overview

- Each workflow lives under an mw-<name> directory. Many projects include a local mw-lib/ and there is a shared top-level mw-lib/ used as the canonical metaworkflow entry point.
- The canonical Snakemake entry points are Snakefile files (often at mw-lib/Snakefile or mw-<name>/.../Snakefile) that include smaller .smk/.rules/.snake fragments under src/snakemake.

Typical layout (per project)

mw-<name>/
  src/snakemake/
    rules/           # .smk or .rules rule fragments included by the top-level Snakefile
    functions/       # python/.snake helpers to map files/wildcards
    imports.py       # python imports used by Snakefiles
    variables.py     # lists of ids, parameters, sometimes variables.snake
    tables/          # TSVs (e.g. *ids.tsv) used to populate mwconf['ids']
    hooks/
      onstart/
      onsuccess/
      onerror/
    envs/            # conda/env YAMLs (R/Python) referenced by rules
    scripts/         # helper scripts called by rules (R/Python/SH)
  mw-lib/            # per-project library (optional)
  out/               # produced outputs (reports, aggregates) - workflow targets live here
  inp/ or data/      # (convention) input/raw data may be referenced here or provided via -data repo

Shared metaworkflow (mw-lib/Snakefile)

- The top-level Snakefile uses glob() to include components from ../mw*/src/snakemake: imports.py, wildcard_constraints.smk, variables.{py,snake}, functions/*, rules/*.smk, and tables/*ids.tsv.
- It constructs an mwconf dict (mwconf['ids'], mwconf['targets']) used by rules and scripts; this avoids passing huge config objects into script: blocks.
- Hooks (onstart/onsuccess/onerror) are discovered by glob and executed by the top-level Snakefile.
- The top-level Snakefile assumes workflows and data are organized as sibling mw-* directories so relative globs (../mw*/...) resolve consistently.
- Included Python (imports.py, variables.py, functions/*.py) is loaded into **every** mw-* run, regardless of which project is invoked. It must never read files with cwd-relative paths (`WDIR`, `os.getcwd()`): resolve the project root from the file's own location with `workflow.current_basedir` instead (e.g. `os.path.dirname(os.path.dirname(str(workflow.current_basedir)))` for files in `src/snakemake/`). Reference implementation: mw-nanopore-rna/src/snakemake/imports.py.

inp / out folders: principle and usage

- Principle: separate raw inputs from generated outputs.
  - inp/ (or data/) contains raw inputs, imports, symlinks to data repos, or small reference files. It should not contain derived files.
  - out/ contains all generated outputs: intermediate files, final reports, aggregated tables, and rendered HTML (examples seen: out/aggregate_coverage_ratio/..., out/quarto/render/...).
- Rules and the top-level rule all frequently reference out/... as final targets. Keeping outputs under out/ makes it easy to clean, snapshot, or publish results.
- Recommended practice: do not write raw inputs into inp/ from workflows. Keep inp/ immutable for reproducibility; write everything generated to out/.
- Many Snakefiles and rules assume these conventions; search for "out/" targets when adding or debugging rules.

Public mw-lib vs per-project mw-lib

- Public/shared mw-lib (repository-root mw-lib or top-level mw-lib/Snakefile) acts as the canonical metaworkflow driver that collects rule fragments and helper modules from all sibling mw-* projects. It is the usual entry point for running multi-project analyses.
- Per-project mw-lib (mw-<name>/mw-lib/) holds reusable rules, scripts, and envs specific to that project. This allows project-level customization while keeping shared behavior centralized.
- Logic: shared mw-lib holds the orchestration and includes fragments from per-project src/snakemake directories. Per-project modules expose rules, variables, and functions that the shared mw-lib can include via relative globs.

Data repos (mw-<name>-data) and symlink organization

- Common pattern: separate code and large data into sibling repositories/directories.
  - Code: mw-<name>
  - Data: mw-<name>-data
- This separation keeps code repos small and avoids committing large binary/FASTQ/BAM files.

Symlink conventions and how they make workflows seamless

- To make the metaworkflow and per-project Snakefiles find data transparently, create sibling directories and symlinks so expected relative paths resolve. Typical setups:
  - Workspace contains: mw-foo/ and mw-foo-data/ as siblings. Inside mw-foo, create a symlink named inp or data pointing to ../mw-foo-data (e.g. mw-foo/inp -> ../mw-foo-data).
  - Alternatively, create explicit symlinks for specific subfolders (e.g. mw-foo/src/snakemake/tables -> ../mw-foo-data/tables).
- Because the top-level Snakefile uses relative globs like ../mw*/src/snakemake, having mw-foo and mw-foo-data as siblings ensures includes and table-loading work without modifications.
- ID mapping tables (src/snakemake/tables/*ids.tsv) commonly contain absolute or repository-relative paths that point into the -data repo. Keeping these paths consistent (or using symlinks) ensures mwconf['ids'] resolves correctly.

Practical recommendations

- Keep raw data in mw-<name>-data and commit only small index files or path tables (tables/*ids.tsv) into the code repo. Use tables/*ids.tsv to map logical ids to file paths in the data repo.
- Create a simple script or README describing the symlink setup required for each code repo; e.g.: ln -s ../mw-foo-data mw-foo/inp
- Ensure the working directory when running the top-level Snakefile matches expected relative paths (often repository root or mw-lib/ depending on invocation). Document the recommended run location in project README.
- Use out/ for all generated files so downstream report consumers always know where to look and cleaning is straightforward: rm -rf out/

- Prefer running Snakemake from within the conda environment defined at ../mw-lib/src/snakemake/envs/snakemake.yml. Create or update the environment and activate it (example):
  conda env create -f ../mw-lib/src/snakemake/envs/snakemake.yml -n mw-snakemake
  conda activate mw-snakemake
  Then run snakemake from the activated environment (or use conda run -n mw-snakemake snakemake ...). This ensures consistent tool versions and reproducible runs.

Delivering reader editions (Kobo Forma) via Google Drive

- Some projects build e-reader editions of their Quarto reports in out/quarto/kobo/ (example: mw-nanopore/src/qmd/build_kobo.py produces one Forma-sized PDF + one EPUB, from the frozen website render, no code execution). A second model renders pages individually as landscape Forma PDFs from the website sources themselves, via a harness that injects Kobo front-matter into a transient copy (mw-nanopore/koarto/render_koarto.py; the full spec — single-source doctrine, Forma page geometry, the budgeted greyscale-safe palette, measured table/figure vertical budgets and typst traps — is the koarto repo AGENTS.md, sibling repo ../koarto).
- Delivery goes through the Google account linked to the reader's Google Drive integration; the device only reads the Drive folder named "Rakuten Kobo", which the integration creates on first link. Never create a second folder with that name by hand.
- Helper tool: ~/bin/push_kobo.py [--dry-run] FILE... (uses the `gog` CLI). It resolves the correct folder (root listing + full-text search; disambiguates by content: our files first, then the Kobo helper PDF; refuses to guess), replaces existing same-named files in place (gog drive upload --replace, so links and the reader library keep pointing at the fresh copy), and caches the folder id in ~/.config/push_kobo/state.json (override path with $PUSH_KOBO_STATE, account with $KOBO_DRIVE_ACCOUNT).
- One-time prerequisites (verified 2026-10-29 with account gc.bioinfo.asnafi@gmail.com): the Drive API must be enabled in the gog OAuth client's Google Cloud project (otherwise 403 accessNotConfigured), and the stored token must include the drive scope — re-run gog auth add <email> --services calendar,tasks,drive --remote (step 1 prints the consent URL, step 2 exchanges the pasted redirect URL).
- On the reader: Google Drive > Rakuten Kobo > download. Large books (100+ MB PDFs) upload fine but download over Wi-Fi slowly.

Troubleshooting

- If includes fail, check the relative glob patterns in mw-lib/Snakefile and confirm sibling mw-* directories exist and are accessible.
- If an id in mwconf['ids'] points to a non-existing path, check tables/*ids.tsv and the symlink structure to the -data repo.
- If rules try to write into inp/ or the -data repo, rework the rule to write into out/ instead to preserve immutability of inputs.

If anything in this structure changes, update this MW.md so agents can continue to rely on these conventions.
