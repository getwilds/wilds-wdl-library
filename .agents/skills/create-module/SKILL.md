---
name: create-module
description: Create a new WILDS WDL module for a bioinformatics tool following project conventions
argument-hint: <tool-name>
allowed-tools: Bash, Edit, Read, Write, Glob, Grep, WebSearch, WebFetch
---

# Create a New WILDS WDL Module

Create a new module called `ww-$ARGUMENTS` in `modules/ww-$ARGUMENTS/`.

## Steps

### 1. Research the Tool

Before writing any code, research `$ARGUMENTS` to understand:
- What it does and its primary use cases in bioinformatics
- Its command-line interface and key subcommands
- What Docker image exists at `getwilds/$ARGUMENTS` (check Docker Hub or the [wilds-docker-library](https://github.com/getwilds/wilds-docker-library)) and which version tag to pin
- What inputs/outputs are typical

If no `getwilds/` Docker image exists, flag this to the user — one will need to be created first.

If the task would benefit greatly from having an additional tool in the Docker image (e.g., `samtools` for BAM conversion after alignment), stop and let the user know. They can add it to the image in the [wilds-docker-library](https://github.com/getwilds/wilds-docker-library) repo before proceeding.

### 2. Study the Template

Read the canonical template files to match their exact format:
- `modules/ww-template/ww-template.wdl`
- `modules/ww-template/testrun.wdl`
- `modules/ww-template/README.md`
- `modules/ww-template/module.json`

Also review `modules/ww-testdata/ww-testdata.wdl` to see what test data is available (FASTQ, BAM, CRAM, VCF, reference genome, etc.) and pick appropriate test data for this tool.

### 3. Create the Module Files

Create four files in `modules/ww-$ARGUMENTS/`:

#### `ww-$ARGUMENTS.wdl`
- Start with `version 1.0`
- Add a header comment block describing the module
- Define task(s) with the tool's core functionality
- Every task MUST have:
  - `meta` block with: author, email, description, url, outputs, and ontology-related fields
    - Use `author: "WILDS Team"` and `email: "wilds@fredhutch.org"` as placeholders — the actual contributor will replace these in review
    - Ontology-related fields: read the "Ontology metadata" section of [.github/CONTRIBUTING.md](../../../.github/CONTRIBUTING.md) for the full field definitions and conventions (e.g. using `"any"` for non-specific tasks, or `|` to separate multiple formats for one parameter). Fill in these fields on the task's `meta` block:
      - `topic`
      - `species`
      - `operation`
      - `input_sample_required`
      - `input_sample_optional`
      - `input_reference_required`
      - `input_reference_optional`
      - `output_sample`
      - `output_reference`
  - `parameter_meta` block describing every input
  - `input` block with typed parameters; include `cpu_cores` (Int, default sensible), `memory_gb` (Int, default sensible), and `String docker_image = "getwilds/$ARGUMENTS:<version>"` (pinned, never `latest`)
  - `command <<<` block starting with `set -eo pipefail`, using `~{var}` interpolation
  - `output` block with typed outputs
  - `runtime` block with `docker: docker_image`, `cpu: cpu_cores`, `memory: "~{memory_gb} GB"`

#### `testrun.wdl`
- `version 1.0`
- Import the module using a **relative file path**: `import "ww-$ARGUMENTS.wdl" as ww_$ARGUMENTS_UNDERSCORE`
- Import testdata using a **relative file path**: `import "../ww-testdata/ww-testdata.wdl" as ww_testdata`
- **IMPORTANT**: Always use relative imports in `testrun.wdl`. This ensures that linting and test runs (both locally and in CI/CD) use the local version of the WDL being developed, not a stale copy on a remote branch.
- Workflow name: `$ARGUMENTS_example` (with hyphens converted to underscores)
- Must run with zero configuration (no input files needed)
- Use appropriate `ww_testdata` tasks to provision test data
- Scatter over samples when applicable
- Define a struct if grouping inputs makes sense

#### `README.md`
- Follow the exact format of `modules/ww-template/README.md`
- Include: badges, overview, module structure, available tasks (with inputs/outputs), usage examples, testing instructions, Docker container info, citations, parameters/resources

#### `module.json`
- Copy `modules/ww-template/module.json` rather than writing one from scratch (see `modules/ww-bwa/module.json` for a filled-in example), and list the module's `testrun*.wdl` files in `exclude`. Field definitions come from the upstream spec linked in `.github/CONTRIBUTING.md`; don't rely on your own summary of that spec, since it has changed before.
- `name` is the module directory name, `license` is `"MIT"` (this repo's own license, not the wrapped tool's)
- Omit the top-level `version` field entirely
- Add one `tools[]` entry for the wrapped tool: `name`, `version` (matching the pinned Docker tag), and `license` (current SPDX identifier, e.g. `GPL-3.0-only`). Use `url` for the tool's homepage/repo and `ids` for identifiers as CURIE strings (e.g. `["doi:10.1093/bioinformatics/btp324"]`) if you have a real one; don't fabricate one. Never use `homepage` or `doi` fields directly on a `tools[]` entry.
- If the tool has a nonstandard license, use an SPDX `LicenseRef-` placeholder (e.g. `"LicenseRef-VarScan-NonCommercial"`) and call it out in the summary at the end of this skill.
- If the module doesn't wrap one clear external tool (e.g. a data-download utility or a custom script), omit `tools[]` entirely.
- Run `make lint_module_json NAME=ww-$ARGUMENTS` to validate structure.
- Do NOT create a `module.sig` file. CI signs it automatically once the module is merged to `main`.

### 4. Lint the Module

Run linting and fix any issues. The Makefile requires three tools to be in PATH:
- **sprocket**: `/Users/tfirman/.cargo/bin/sprocket`
- **uv** (used to run miniwdl): `/opt/homebrew/bin/uv`
- **java** (used for WOMtool): `/usr/bin/java`

Always include all three in PATH when running make targets:

```bash
PATH="/Users/tfirman/.cargo/bin:/opt/homebrew/bin:/opt/miniconda3/bin:$PATH" make lint NAME=ww-$ARGUMENTS
```

Fix any lint errors and re-run until clean.

### 5. Test Run (if possible)

Attempt a test run:
```bash
PATH="/Users/tfirman/.cargo/bin:/opt/homebrew/bin:/opt/miniconda3/bin:$PATH" make run_sprocket NAME=ww-$ARGUMENTS
```

If the test run fails due to missing test data or Docker images, note what's needed for the user.

### 6. Important: Do NOT Commit

Do NOT create any git commits or push to GitHub. The user will handle all git operations themselves.

### 7. Summary

Report to the user:
- What files were created
- What Docker image and version was used
- What test data tasks are used
- Any nonstandard tool license used in `module.json` (`LicenseRef-*` placeholder) that needs reviewer sign-off
- Any issues that need follow-up (missing Docker image, missing test data in ww-testdata, lint warnings, etc.)
