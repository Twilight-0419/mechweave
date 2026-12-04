# OrgSyn-DS v1.0

OrgSyn-DS helps answer undergraduate organic mechanism problems in DeepSeek Harness. DeepSeek delivers the mechanism in text, including intermediates, concerted electron flow, and unresolved chemical judgments. The local MCP tools can map atoms, enforce reagent stages and replay a submitted mechanism.

Use Python 3.13, Node.js 24.9 or later, and a DeepSeek API key. Install from the repository root with `python -m pip install '.[mcp]'` in a virtual environment named `.venv`. Set `DEEPSEEK_API_KEY` in your launch shell and run this command from the repository root.

```sh
npx --yes @deepseek-ai/dsh@0.2.2-rc.5 --profile headless --patch ./configs/deepseek-harness.patch.yml 'Use orgsyn-deepseek. Explain the mechanism of CCCBr>C[S-]>CCCSC, including the paired arrows and whether an intermediate forms.'
```

The OrgSyn CLI exposes the individual tools. Harness runs the end-to-end task. The project focuses on teaching mechanisms and reports unresolved chemistry and replay boundaries. [Chinese README](README.md) · [Installation](INSTALL.md) · [Third-party notices](THIRD_PARTY_NOTICES.md)
