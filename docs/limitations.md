# Capability boundaries and roadmap

## Current boundaries

- The executor is designed for supported organic electron-pushing representations. Radical steps, extended coordination, spin, and conformational or stereochemical reasoning have incomplete or family-specific coverage.
- A state transition or matching product records what a submitted arrow sequence did under the implemented rules. Chemical plausibility, selectivity and global pathway choice also require conditions and chemical reasoning.
- Local candidate rules cover selected patterns. No controlled result from the latest DeepSeek experiments establishes their separate end-to-end contribution.
- Tool calls add time and context on some problems. The historical completion and correctness results vary by difficulty and configuration.
- The v1.0.0 tag delivers text. The default branch adds optional SVG and native CDXML, with programmatic readback. The two-step sample opens in ChemDraw 22.2. A curved arrow was edited and saved as a separate CDXML. ChemDraw added step and reagent-label records during Save As. [Drawing coverage](rendering.md)
- Historical evaluations used ChatGPT grading and a previously used set. They offer preliminary evidence about those runs. [Benchmark details](benchmark.md)

## Research roadmap

Preserve answer completion while recovering intermediate-level accuracy. Improve diagnostics and directed revision, reduce redundant tool queries, extend selected rules and stereochemical checks, and evaluate structural binding for optional drawings. Use new holdouts and controlled ablations to measure the contribution of individual components. RAG, SFT, LoRA, multi-agent expert routing and legacy web workflows remain archived or disabled in this research direction.
