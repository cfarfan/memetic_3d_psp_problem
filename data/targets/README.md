# Target structures

Experimental structures the search is measured against, kept in the repository so that a run, a
benchmark or a test does not depend on a download.

| file | entry | what it is | fetched |
|---|---|---|---|
| `1L2Y.cif.gz` | [1L2Y](https://www.rcsb.org/structure/1L2Y) | Trp-cage miniprotein TC5b, 20 residues, solution NMR, 38 models | 2026-12-17 |

Files are the mmCIF entries exactly as served by `https://files.rcsb.org/download/<ID>.cif.gz`,
unmodified. The code reads the first model.

    sha256  b8a2bd7e12c26fa920277703c6cfd1404ee189425f9f4b28658780e10106715e  1L2Y.cif.gz

Data files in the PDB archive are in the public domain under
[CC0 1.0](https://www.rcsb.org/pages/usage-policy); the MIT licence of this repository covers the
code, not these files. Cite the entry by its primary reference: Neidigh, Fesinmeyer and Andersen,
*Nat. Struct. Biol.* 9, 425-430 (2002).

Use one as a target with:

    memetic-psp run --structure data/targets/1L2Y.cif.gz --apl data/apl/apl-2000.npz
