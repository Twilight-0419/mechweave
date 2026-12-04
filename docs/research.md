# Research foundations

The released chemistry core implements its own typed operations, state transitions, checks and bounded candidate search. Its source includes work extracted from the original OrgSyn workspace. The literature below supplies context and ideas. The listed external research models and weights are outside the release. [Engine provenance](ENGINE_PROVENANCE.json)

| Work | Relevant idea | Primary publication and source |
| --- | --- | --- |
| DeepMech | Templates of mechanistic operations and stepwise candidate search | Das et al., 2026. [Chemical Science](https://doi.org/10.1039/d6sc02809h) · [Source, MIT](https://github.com/alhqlearn/DeepMech) |
| FlowER | Electron redistribution and conserved state changes | Joung et al., 2025. [Nature](https://doi.org/10.1038/s41586-025-09426-9) · [Source, MIT](https://github.com/FongMunHong/FlowER) |
| MEGAN | Reactions represented as sequences of graph edits | Sacha et al., 2021. [Journal of Chemical Information and Modeling](https://doi.org/10.1021/acs.jcim.1c00537) · [Source, MIT](https://github.com/molecule-one/megan) |
| RXNMapper | Atom-to-atom correspondence in reactions | Schwaller et al., 2021. [Science Advances](https://doi.org/10.1126/sciadv.abe4166) · [Source, MIT](https://github.com/rxn4chemistry/rxnmapper) |
| EZSolver | Constrained mechanistic search and consistency for polar enzymatic steps | Kuo et al., 2026. [Journal of the American Chemical Society](https://doi.org/10.1021/jacs.6c14064) · [Source, MIT](https://github.com/fhalab/EZSolver) |
| AiZynthFinder | Bounded exploration, candidate filtering and search management in retrosynthesis | Genheden et al., 2020. [Journal of Cheminformatics](https://doi.org/10.1186/s13321-020-00472-1) · [Source, MIT](https://github.com/MolecularAI/aizynthfinder) |

Codex Organic Chem is a separately installed optional differential checker for electronic-flow graph results. The adapter selects version 1.2.0 at the pinned source revision. Its MIT notice is provided with MechWeave. [Pinned source](https://github.com/LaoZhong-Mihari/codex-organic-chem/tree/2e525a70173c580be4213ba43ba70e92d110f051) · [Notice](../licenses/Codex-Organic-Chem-MIT.txt)

RDKit supports molecular graph representation and structural operations. DeepSeek Harness provides the external host runtime. [Dependency notices](../THIRD_PARTY_NOTICES.md)
