# Security Policy

## Supported Versions

Security fixes are provided for the latest release line of `lab-skills`.

| Version | Supported |
| :--- | :--- |
| `0.1.x` (latest) | Yes |

## Reporting a Vulnerability

Please report suspected security vulnerabilities privately rather than opening a public GitHub issue.

1. **Preferred channel:** Submit a private report through GitHub Security Advisories at:
   `https://github.com/jameshyojaelee/lab-skills/security/advisories/new`
2. **Direct maintainer contact:** If you cannot use GitHub Security Advisories, contact the repository maintainer via the GitHub profile `https://github.com/jameshyojaelee` with the subject prefix `[lab-skills Security]`.

Please include:
- A clear description of the vulnerability and its potential impact.
- Minimal steps to reproduce (or a sanitized synthetic input file and command).
- Python version, operating system, and `lab-skills` commit or version.

## Scope

In-scope components include:
- Instrument parsers and CLI scripts (`gel-quant`, `qpcr-quant`, `tapestation-qc`, `library-quant`, `cell-count`).
- Shared OSI run record, reproducibility manifest, batch QC summary, and `osi-handoff-v2` exporter/verifier (`_shared/osi_run.py`, `_shared/repro_manifest.py`, `_shared/batch_qc_summary.py`, `_shared/osi_handoff.py`).
- Filesystem confinement (`O_NOFOLLOW | O_NONBLOCK`, symlink/FIFO refusal, atomic `0600`/`0700` writes), YAML/JSON strict parsing, CSV formula neutralization, PNG metadata stripping, and privacy/path redaction.

Out of scope:
- Vulnerabilities requiring prior local code execution or compromise of the host operating system outside `lab-skills`'s security boundary.

## Response Targets

- **Acknowledgment:** Within 72 hours of receiving a report.
- **Initial triage and severity assessment:** Within 7 days.
- **Remediation and coordinated disclosure:** Target 30 to 90 days depending on severity and complexity.
