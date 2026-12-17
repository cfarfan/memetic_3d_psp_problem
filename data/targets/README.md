# Target structures

Experimental structures the search is measured against, kept in the repository so that a run, a
benchmark or a test does not depend on a download.

| file | entry | residues | what it is | fetched |
|---|---|---|---|---|
| `1L2Y.cif.gz` | [1L2Y](https://www.rcsb.org/structure/1L2Y) | 20 | Trp-cage miniprotein TC5b, solution NMR | 2026-12-17 |
| `2EVQ.cif.gz` | [2EVQ](https://www.rcsb.org/structure/2EVQ) | 12 | beta hairpin | 2026-12-17 |
| `1K43.cif.gz` | [1K43](https://www.rcsb.org/structure/1K43) | 14 | beta hairpin | 2026-12-17 |
| `1DEP.cif.gz` | [1DEP](https://www.rcsb.org/structure/1DEP) | 15 | helical peptide | 2026-12-17 |
| `1E0Q.cif.gz` | [1E0Q](https://www.rcsb.org/structure/1E0Q) | 17 | beta sheet | 2026-12-17 |
| `1RPV.cif.gz` | [1RPV](https://www.rcsb.org/structure/1RPV) | 17 | helical peptide | 2026-12-17 |
| `1DV0.cif.gz` | [1DV0](https://www.rcsb.org/structure/1DV0) | 45 | three helices; the only target large enough to test scaling | 2026-12-17 |

These are the thesis's test proteins (chapter 4, table 4.1), with one discrepancy worth recording:
the table names **1DV0** at 45 residues, and 1DV0 does have 45 residues, but every result in
chapter 5 is reported for **1RPV**, which has 17. The intro names 1RPV too. It looks as though
1DV0 was planned and 1RPV actually run, with the table never updated. Both are kept here: 1RPV
because the thesis results use it, 1DV0 because at 45 residues it is the only one of them that
tests whether anything found on a 20-residue peptide still holds on something larger.

Files are the mmCIF entries exactly as served by `https://files.rcsb.org/download/<ID>.cif.gz`,
unmodified. The code reads the first model.

Checksums are in `sha256sums.txt` beside these files.

Data files in the PDB archive are in the public domain under
[CC0 1.0](https://www.rcsb.org/pages/usage-policy); the MIT licence of this repository covers the
code, not these files. Cite each entry by its own primary reference; 1L2Y is Neidigh, Fesinmeyer and Andersen,
*Nat. Struct. Biol.* 9, 425-430 (2002).

Use one as a target with:

    memetic-psp run --structure data/targets/1L2Y.cif.gz --apl data/apl/apl-2000.npz
