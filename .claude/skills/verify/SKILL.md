---
name: verify
description: Run fast static ASTRA spec checks, link checks, and tool unit tests for unions-bmodes-mystra.
---

# Verify unions-bmodes-mystra

Run the fast static verification suite (safe on login nodes; triggers no Slurm or heavy numerical compute):

```bash
./scripts/check.sh
```

When editing `astra.yaml` or `index.md` on a host with `astra-tools` and `myst` installed, also run:

```bash
uvx --from astra-tools astra validate
myst build && uv run --no-project python tools/check_report_build.py
```

For prose-only spec edits, confirm no structural fields changed:

```bash
uv run --no-project --with pyyaml python tools/check_prose_only.py <base-rev>
```
