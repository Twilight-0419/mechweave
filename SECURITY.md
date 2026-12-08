# Security policy

## Supported versions and disclosure

Security maintenance applies to the current `main` branch (v1.0.2). Historical snapshots, tags, and evaluation branches are kept for reproducibility.

Please report vulnerabilities through [GitHub private vulnerability reporting](https://github.com/Twilight-0419/mechweave/security/advisories/new). Include the commit or package version, affected tool, a minimal non-sensitive example, and the expected behavior. Use placeholders for keys, credentials, private documents, and local account details.

## Operating boundary

- The toolkit exposes local Python, CLI, and MCP stdio. MCP accepts inline structures or content IDs, with no operator path, network URL, shell command, or credential argument.
- Use an operator-owned session directory for each user or trust context. Sessions, journals, candidate reports and exported artifacts are local files. IDs validate content and identify records, and possession of an ID is not authentication. Avoid serving the same runtime across mutually untrusted users.
- The CLI can read regular files explicitly selected by the operator. Set `ORGSYN_DS_SESSION_DIR` and `ORGSYN_DS_CONFIG` only through trusted local configuration. Store the directory on a filesystem that supports atomic hard-link creation and enforce access with OS permissions.
- Keep `DEEPSEEK_API_KEY` in the host's environment. The Toolkit has no provider client and the shipped tools make no network or model requests. Harness and installation are separate and may access their configured package or model services. The optional pinned chemistry differential package runs in process.
- MCP does not write per-call audit files. CLI/Python default to metadata and hashes. `ORGSYN_DS_LOG_PAYLOADS=1` is a local debugging option that writes full inputs and outputs for CLI/Python. Disable it for sensitive work and keep its output private.
- Deterministic replay verifies the effects of the supplied electronic moves under the implemented constraints. Additional findings and uncertainties are shown separately. A passed replay alone does not establish the mechanism's overall chemical correctness.

The implementation review identifies residual transport, filesystem and parser risks. [Security audit](docs/security-audit.md) · [Tool annotations](docs/tools.md#security-annotations)
