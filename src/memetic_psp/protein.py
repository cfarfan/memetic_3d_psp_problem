"""Amino-acid / secondary-structure vocabularies and the target-protein description."""

from __future__ import annotations

from dataclasses import dataclass

AMINO_ACIDS: tuple[str, ...] = tuple("ACDEFGHIKLMNPQRSTVWY")

ONE_TO_THREE: dict[str, str] = {
    "A": "ALA", "C": "CYS", "D": "ASP", "E": "GLU", "F": "PHE",
    "G": "GLY", "H": "HIS", "I": "ILE", "K": "LYS", "L": "LEU",
    "M": "MET", "N": "ASN", "P": "PRO", "Q": "GLN", "R": "ARG",
    "S": "SER", "T": "THR", "V": "VAL", "W": "TRP", "Y": "TYR",
}  # fmt: skip
THREE_TO_ONE: dict[str, str] = {v: k for k, v in ONE_TO_THREE.items()}

# STRIDE conformational states (thesis chapter 2, table "Clasificacion STRIDE").
# B isolated bridge, C coil, E strand, G 3-10 helix, H alpha helix, I pi helix, T turn.
SS_STATES: tuple[str, ...] = ("B", "C", "E", "G", "H", "I", "T")

# Fold the extra DSSP codes onto the STRIDE alphabet so either assigner can feed the pipeline.
DSSP_TO_STRIDE: dict[str, str] = {"S": "T", "P": "C", "-": "C", " ": "C", "b": "B"}


def normalize_ss(code: str) -> str:
    """Map a DSSP/STRIDE one-letter code onto the 7-state STRIDE alphabet."""
    code = DSSP_TO_STRIDE.get(code, code)
    if code not in SS_STATES:
        raise ValueError(f"unknown secondary-structure code {code!r}")
    return code


@dataclass(frozen=True)
class Target:
    """A protein to fold: primary sequence plus per-residue secondary structure."""

    name: str
    sequence: str
    secondary: str

    def __post_init__(self) -> None:
        if len(self.sequence) != len(self.secondary):
            raise ValueError(
                f"{self.name}: sequence ({len(self.sequence)}) and secondary structure "
                f"({len(self.secondary)}) lengths differ"
            )
        unknown = set(self.sequence) - set(AMINO_ACIDS)
        if unknown:
            raise ValueError(f"{self.name}: non-standard residues {sorted(unknown)}")
        for code in self.secondary:
            normalize_ss(code)

    def __len__(self) -> int:
        return len(self.sequence)

    @classmethod
    def from_legacy_txt(cls, name: str, text: str) -> Target:
        """Parse the legacy TXT/<PDB>.txt format: '#' comments, then sequence then SS line."""
        lines = [ln.strip() for ln in text.splitlines() if ln.strip() and not ln.startswith("#")]
        if len(lines) < 2:
            raise ValueError(f"{name}: expected a sequence line and a secondary-structure line")
        return cls(name=name, sequence=lines[0], secondary="".join(map(normalize_ss, lines[1])))
