# MechWeave third-party notices / 第三方归属与许可

| 组件 | 来源和许可 |
| --- | --- |
| RDKit | [RDKit 源码和 BSD-3-Clause 许可](https://github.com/rdkit/rdkit/blob/master/license.txt) |
| NumPy | [NumPy 及打包组件许可](https://github.com/numpy/numpy/blob/main/LICENSE.txt) |
| Pydantic | [Pydantic MIT 许可](https://github.com/pydantic/pydantic/blob/main/LICENSE) |
| defusedxml | [defusedxml PSF-2.0 许可](https://github.com/tiran/defusedxml/blob/main/LICENSE) |
| MCP Python SDK | [MCP SDK MIT 许可](https://github.com/modelcontextprotocol/python-sdk/blob/main/LICENSE) |
| DeepSeek Harness | MIT，通过 npm 单独安装并运行。 [上游 MIT 许可](https://github.com/deepseek-ai/deepseek-harness/blob/master/LICENSE) |
| Codex Organic Chem | 可选的外部差分检查组件，固定提交 `2e525a70173c580be4213ba43ba70e92d110f051`。 [上游固定源码](https://github.com/LaoZhong-Mihari/codex-organic-chem/tree/2e525a70173c580be4213ba43ba70e92d110f051) · [随附 MIT 声明](licenses/Codex-Organic-Chem-MIT.txt) |

Dependencies are obtained through their respective package managers. The upstream license notices apply to the named components. The project copyright holder has yet to select a license for the original MechWeave code. [Research attribution](docs/research.md)

The renderer reuses original OrgSyn Python code and calls the installed RDKit APIs. Native CDXML writing requires an RDKit build with ChemDraw CDX/CDXML support. No ChemDraw binaries, runtime or ChemDoodle resources are included here. Codex Organic Chem's layout and audit code was consulted for the design. Its pinned Python package remains an optional dependency for differential validation. [Render design and fixed source](docs/rendering.md)

随附声明适用于所列第三方组件。MechWeave 自有源码的项目级许可证尚未选定。

CI uses development tools including [Ruff (MIT)](https://github.com/astral-sh/ruff/blob/main/LICENSE), [Bandit (Apache-2.0)](https://github.com/PyCQA/bandit/blob/main/LICENSE), [pip-audit (Apache-2.0)](https://github.com/pypa/pip-audit/blob/main/LICENSE), and [coverage.py (Apache-2.0)](https://github.com/nedbat/coveragepy/blob/master/LICENSE.txt). Their code is installed separately for verification.
