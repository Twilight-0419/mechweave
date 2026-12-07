# Install MechWeave

Use the repository root as the working directory. The pinned Headless Harness version requires Node.js 24.9 or later. Python 3.13 is the recommended environment. The existing package and CLI names are retained.

```sh
git clone https://github.com/Twilight-0419/mechweave.git
cd mechweave
```

## Windows

```powershell
py -3.13 -m venv .venv
.\.venv\Scripts\python.exe -m pip install '.[mcp]'
$env:DEEPSEEK_API_KEY = '<your DeepSeek API key>'
```

## Linux and macOS

```sh
python3.13 -m venv .venv
./.venv/bin/python -m pip install '.[mcp]'
export DEEPSEEK_API_KEY='<your DeepSeek API key>'
```

## Run a problem

```sh
npx --yes @deepseek-ai/dsh@0.2.2-rc.5 --profile headless --patch ./configs/deepseek-harness.patch.yml 'Use orgsyn-deepseek. Explain CCCBr>C[S-]>CCCSC and show the paired electron movements.'
```

Use a natural-language prompt, reaction SMILES, or both. State the ordered reagent stages and the workup, if given. Identify any supplied product or ask for a predicted product explicitly. The patch starts local stdio MCP with the interpreter in `.venv`. Harness discovers the project Skill and handles model requests. Keep the API key in the current shell's environment. [Harness CLI](https://github.com/deepseek-ai/deepseek-harness/tree/master/apps/cli/reference) · [MCP configuration](https://github.com/deepseek-ai/deepseek-harness/tree/master/packages/mcp/mcp-client)

The local tools can be used without an API key. Activate the environment or call its executables directly.

```sh
orgsyn-ds parse --smiles 'CCCBr>C[S-]>CCCSC'
orgsyn-ds schema replay-mechanism
```

For ChemDraw structure input use `orgsyn-ds parse --cdxml question.cdxml`. Binary CDX support depends on the RDKit build. The local CLI parses or checks the data provided to an individual tool. Harness performs the full task. Python callers can use `from orgsyn_ds import ToolRuntime`. The default state location is `~/.orgsyn-ds`. Override it with `ORGSYN_DS_SESSION_DIR`.

Install `.[mcp,codex-chem]` for the optional pinned differential checker using Python 3.12 or later. [Tool table](docs/tools.md) · [Compatibility mapping](docs/development.md#versions-and-interfaces)

## Build and verify local drawings

For offline drawing use `python -m pip install .` in the virtual environment. Use `python -m pip install '.[mcp]'` when the host also uses MCP. CDXML export needs an RDKit build for which `python -c "from rdkit import Chem; print(Chem.HasChemDrawCDXSupport())"` reports `True`. SVG output uses RDKit's independent 2D drawer.

```sh
python examples/render_demo.py --out outputs/rendering-examples
python -m unittest discover -s tests -v
orgsyn-ds schema export-cdxml
```

For your own problem, ask Harness for an SVG or CDXML after the written mechanism, or pass the saved replay's `state.session_id` to the CLI or MCP. Recheck the local CDXML through its returned `artifact_id`. [Rendering inputs, examples and errors](docs/rendering.md)
