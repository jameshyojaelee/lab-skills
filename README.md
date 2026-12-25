# lab-skills

Scripts and instructions for analyzing gels, qPCR, TapeStation runs and Countess counts. Run them yourself, or let Claude Code, Codex or Gemini run them for you.

| Skill | What it does |
| --- | --- |
| [`gel-quant`](skills/gel-quant/SKILL.md) | Gel band areas, ligation efficiency, relative amounts, and pmol from standards |
| [`qpcr-quant`](skills/qpcr-quant/SKILL.md) | Standard curve, Ct to copies, melt QC, and copies per bead |
| [`tapestation-qc`](skills/tapestation-qc/SKILL.md) | Peak and region sizes, molarity, dimer fraction, and labelled gel images |
| [`library-quant`](skills/library-quant/SKILL.md) | qPCR library quantification (KAPA-style) with size correction |
| [`cell-count`](skills/cell-count/SKILL.md) | Countess 3 / 3 FL concentration, viability, fluorescent %, and seeding volumes |
| [`lab-notebook-entry`](skills/lab-notebook-entry/SKILL.md) | Short electronic notebook entries |
| [`slack-update`](skills/slack-update/SKILL.md) | Team updates from notebook entries, posted only after you approve them |

Each `SKILL.md` lists the inputs, steps and QC checks. The analysis skills also have worked examples and notes on past mistakes.

## Setup

```bash
pip install -r requirements.txt
python3 tests/test_skills.py        # or: python3 -m pytest -q tests
```

## Quick start

Copy a config template next to your data, edit it, and run the script:

```bash
cp skills/gel-quant/configs/template.yaml /path/to/gel/config.yaml   # edit lanes, bands, metrics
python3 skills/gel-quant/scripts/gel_quant.py /path/to/gel/config.yaml

cp skills/qpcr-quant/configs/template.yaml /path/to/run/config.yaml  # edit plate layout
python3 skills/qpcr-quant/scripts/qpcr_quant.py /path/to/run/config.yaml --export run.xls
```

## Use with an AI assistant

```bash
scripts/link_skills.sh            # links into ~/.claude/skills, ~/.codex/skills, ~/.agents/skills
```

For assistants without skill folders, point them at [`AGENTS.md`](AGENTS.md). Notebook and chat destinations go in a private config file outside this repository; see [`config/README.md`](config/README.md).

## Contributing

After a new experiment, add what you learned to the skill's `references/lessons.md`, add a worked example under `examples/` with its expected output, and extend `tests/`. Use generic or synthetic data, and keep your own experiment's values in a config outside the repository. Follow the shared [reporting](_shared/CONVENTIONS.md) and [figure](_shared/FIGURES.md) rules.
