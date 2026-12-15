# Thesis source

LaTeX source of *Algoritmo memético para el problema de predicción de la estructura tridimensional
de una proteína*, Universidad de Santiago de Chile, 2015.

- Author: Camilo Javier Farfán Pérez
- Advisor: Mario Inostroza-Ponta, PhD (Universidad de Santiago de Chile)
- Co-advisor: Dr. Márcio Dorn (Universidade Federal do Rio Grande do Sul)
- Funding: FONDECYT Iniciación 11121288 (CONICYT-Chile), the project led by Inostroza-Ponta and
  Dorn, of which this thesis forms part

Build with `pdflatex tesis-pregrado.tex` (then `bibtex`, then `pdflatex` twice for references).

## Figures not included here

Eleven figures used by the document are reproduced from textbooks and papers, each cited in its
caption. Reproducing a cited figure in a thesis submitted to a university is ordinary academic
practice; redistributing it in a public repository under an open licence is not, so those files are
excluded from version control. They are listed in the repository's `.gitignore` and, on the
author's machine, still sit in `images/`, so the document builds locally without changes.

A clone will therefore fail to build until the figures are obtained from their original sources,
which are cited in the captions of chapters 2 and 3 (Lehninger's *Principles of Biochemistry*,
Kessel & Ben-Tal's *Introduction to Proteins*, and the other works in `referencias.bib`).

Everything else in the document is the author's own work: the convergence and RMSD plots, the
PyMOL renders of the predicted structures, and the population and local-search diagrams.

## Licence

The LICENSE at the repository root covers the software, not this document. The text, its own
figures and the submitted report remain the author's, with all rights reserved, and the
third-party figures described above belong to their respective copyright holders.
