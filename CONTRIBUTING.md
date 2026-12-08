# Contributing

Work from a fresh virtual environment. Python 3.11 and 3.13 are CI targets. The baseline ships with Python >=3.11. The optional differential checker requires Python >=3.12.

```sh
python -m pip install '.[mcp]'
python -m pip install build coverage ruff bandit pip-audit
python -m unittest discover -s tests -v
python -m ruff check --select E9,F63,F7,F82 src tests examples
python -m build --wheel
```

Use small original fixtures that assert the chemistry or security outcome. Keep held-out questions, reference answers, private sessions, credentials and machine-specific paths out of commits. An MCP change should document its inputs and storage effects and assert the annotations in `tools/list`. Keep historical benchmark and frozen code changes separate from implementation work.

Use private reporting for security-sensitive issues. The project currently has no repository-level license grant. Confirm rights to publish any contributions and keep third-party attribution intact. [Disclosure](SECURITY.md) · [Third-party terms](THIRD_PARTY_NOTICES.md)
