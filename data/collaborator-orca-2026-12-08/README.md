# Collaborator ORCA transition-state calculations

This archive documents static DFT calculations supplied by a project collaborator on 8 December 2026. The outputs record `~/syw_project` as their working directory. The calculations used CPCM water and are supplementary to the interfacial trajectory reproductions in this repository.

- [Download the 47 original ORCA files](collaborator-orca-calculations.zip)
- [Job summary with composition, charge, multiplicity, basis set, frequencies and electronic energies](JOB_SUMMARY.tsv)
- [File checksums](SHA256SUMS), which can be checked with `shasum -a 256 -c SHA256SUMS` from the extracted directory after placing the checksum file there

## Transition-state optimization and frequency checks

All five ORCA 6.1.1 `OptTS + Freq` jobs report successful optimization, normal termination and one imaginary frequency. Each input references the corresponding starting Hessian included in the archive.

- `5-TSopt` · −928.87 cm⁻¹
- `9-2TSopt` · −177.59 cm⁻¹
- `HMS-TSopt` · −1001.17 cm⁻¹
- `MeOH-TSopt` · −945.56 cm⁻¹
- `SAradical-TSopt` · −1595.06 cm⁻¹

The jobs used B3LYP-D3(BJ), RIJCOSX with def2/J and CPCM(water). Four used ma-def2-TZVPP. `MeOH-TSopt` used def2-TZVPP. The frequency check identifies candidate first-order saddle points. The supplied files include no IRC runs. Reaction assignments require checking the imaginary-mode displacements and connected endpoints, with visual screening and human review pending for this intake. The frequency checks provide no evidence of interfacial C–S formation or of an interfacial free-energy barrier.

## Accompanying optimized species

The source folder named “Single point energy” supplied 16 in-scope `Opt + Freq` jobs. All 16 report a converged optimization, normal termination and zero imaginary modes. The archive stores them under `optimized-species/`. `10` and `MeO-radical` used def2-TZVPP. The job summary lists final electronic energies in hartree. Comparing energies requires matched composition, charge, multiplicity and method.

## File provenance

The source archive contained 59 files. The published ZIP contains 21 input/output pairs and five starting Hessians. All 21 outputs match the existing `syw_project` inventory by SHA-256. The input and Hessian files match the local `syw_project` mirror byte for byte except `SA-radical.inp`, whose supplied copy places the closing coordinate delimiter on a separate line. The ZIP preserves the supplied bytes. Six input/output pairs (`1`, `2`, `5`, `9`, `H2O` and `MeOH`) were omitted because their outputs identify an excluded source directory.

Published ZIP SHA-256

```text
eb7c59e1e749395223c4bd5402d86f144fdc8661533d62561790e9fa7d8588ab
```
