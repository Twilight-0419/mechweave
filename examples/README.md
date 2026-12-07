# 原创绘图示例 / Original rendering examples

| 文件 | 题面和内容 |
| --- | --- |
| [molecule.svg](figures/molecule.svg) | 有同位素、手性和显示编号的单分子。 / A mapped display of one chiral isotopic molecule. |
| [mechanism-step.svg](figures/mechanism-step.svg) | 伯醇与三溴化磷反应的第一步，并列显示相应中间体。 / The first step and its resulting intermediate. |
| [mechanism.svg](figures/mechanism.svg) | 完整两步机理，保持底物原有四面体与双键立体信息。 / The two-step reaction retaining the substrate stereochemistry. |
| [mechanism.cdxml](figures/mechanism.cdxml) | 原生原子、键、弯箭头及文字，包含两个步骤和四支弯箭头。 / Native CDXML atoms, bonds, labels, two steps and four curved arrows. |

题面为给定 `OC[13CH2][C@H](F)/C=C/c1ccccc1` 与 PBr₃，写出生成 `BrC[13CH2][C@H](F)/C=C/c1ccccc1` 的机理。脚本提交手写的结构化动作，回放先由醇氧进攻磷、P–Br 键移向溴，再由溴离子进攻伯碳、C–O 键移向氧。电子流按每一步成组执行。

在仓库根目录安装核心包后运行。 / Install the core package, then run from the repository root.

```sh
python examples/render_demo.py --out outputs/rendering-examples
python -m unittest discover -s tests -v
```

示例不需要 DeepSeek、数据集或历史答卷。正式导出先经过当前执行器和家族校验，CDXML 交付前另做对象回读。 / The examples use hand-authored actions, replay, and readback without model calls or benchmark data.
