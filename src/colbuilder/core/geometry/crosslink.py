# Copyright (c) 2024, Colbuilder Development Team
# Distributed under the terms of the Apache License 2.0

from __future__ import annotations
import numpy as np
from typing import List, Optional, Set, Tuple, Union
from pathlib import Path


CROSSLINK_PAIR_DISTANCE_CUTOFF = 5.0

TRIVALENT_ALDEHYDE_ATOMS: Set[Tuple[str, str]] = {
    ("LYX", "C12"),
    ("LYX", "C13"),
    ("LXX", "C12"),
    ("LXX", "C13"),
    ("LXY", "C12"),
    ("LXY", "C13"),
    ("LYY", "C12"),
    ("LYY", "C13"),
}

TRIVALENT_AMINE_ATOMS: Set[Tuple[str, str]] = {
    ("LY2", "CB"),
    ("LY3", "CG"),
    ("LX2", "CB"),
    ("LX3", "CG"),
    ("L2Y", "CG"),
    ("L3Y", "CG"),
    ("L2X", "CG"),
    ("L3X", "CG"),
}

TRIVALENT_DIRECTIONAL_PAIRS: Set[frozenset[Tuple[str, str]]] = {
    frozenset({("LYX", "C12"), ("LY2", "CB")}),
    frozenset({("LYX", "C13"), ("LY3", "CG")}),
    frozenset({("LXX", "C12"), ("LX2", "CB")}),
    frozenset({("LXX", "C13"), ("LX3", "CG")}),
    frozenset({("LXY", "C12"), ("L2Y", "CG")}),
    frozenset({("LXY", "C13"), ("L3Y", "CG")}),
    frozenset({("LYY", "C12"), ("L2X", "CG")}),
    frozenset({("LYY", "C13"), ("L3X", "CG")}),
}

TRIVALENT_ALDEHYDE_RESIDUES: Set[str] = {resname for resname, _ in TRIVALENT_ALDEHYDE_ATOMS}
TRIVALENT_AMINE_RESIDUES: Set[str] = {resname for resname, _ in TRIVALENT_AMINE_ATOMS}

DIVALENT_ALDEHYDE_RESIDUES: Set[str] = {
    "L4Y",
    "L4X",
    "LY4",
    "LX4",
    "LGX",
    "LPS",
    "LZD",
}
DIVALENT_AMINE_RESIDUES: Set[str] = {
    "L5Y",
    "L5X",
    "LY5",
    "LX5",
    "AGS",
    "APD",
    "LZS",
}


class Crosslink:
    """
    Container class storing information about each model's crosslink.

    Attributes:
        model_id (Optional[Union[int, float]]): ID of the model containing this crosslink.
        resid (str): Residue ID.
        resname (str): Residue name.
        atom_name (Optional[str]): Atom identifier defining the crosslink marker.
        chain (str): Chain identifier.
        position (np.ndarray): 3D coordinates of the crosslink.
        type (str): Type of the crosslink ('T' or 'D').
        state (str): State of the crosslink (default is 'none').
    """

    def __init__(
        self,
        resid: str,
        resname: str,
        chain: str,
        position: List[float],
        type: str,
        model_id: Optional[Union[int, float]] = None,
        atom_name: Optional[str] = None,
    ):
        self.model_id = model_id
        self.resid = resid
        self.resname = resname
        self.atom_name = atom_name
        self.chain = chain
        self.position = np.array(position)
        self.type = type
        self.state = "none"

    def set_transform(
        self, transform: List[float], model_id: Union[int, float]
    ) -> None:
        """
        Sets model ID and translates crosslink according to transformation matrix.

        Args:
            transform (List[float]): Translation vector.
            model_id (Union[int, float]): ID of the model.
        """
        self.model_id = model_id
        self.position = np.add(transform, self.position)

    def __repr__(self) -> str:
        """
        String representation of the Crosslink object.

        Returns:
            str: String representation of the Crosslink.
        """
        return (
            f"Crosslink(model_id={self.model_id}, resid={self.resid}, "
            f"resname={self.resname}, atom_name={self.atom_name}, chain={self.chain}, "
            f"position={self.position}, type={self.type}, state={self.state})"
        )


def crosslink_marker_key(crosslink: Crosslink) -> Optional[Tuple[str, str]]:
    atom_name = getattr(crosslink, "atom_name", None)
    if atom_name:
        return (crosslink.resname, atom_name)
    return None


def are_compatible_crosslinks(cl1: Crosslink, cl2: Crosslink) -> bool:
    """
    Return True when two crosslink markers can form a real bond.

    This is shared by topology generation and unpaired-marker detection so that
    both stages reason about compatibility with the same chemistry.
    """
    if cl1.type != cl2.type:
        return False

    if cl1.type == "T":
        key1 = crosslink_marker_key(cl1)
        key2 = crosslink_marker_key(cl2)
        if key1 is not None and key2 is not None:
            return frozenset((key1, key2)) in TRIVALENT_DIRECTIONAL_PAIRS

        if cl1.resname in TRIVALENT_ALDEHYDE_RESIDUES and cl2.resname in TRIVALENT_AMINE_RESIDUES:
            return True
        if cl1.resname in TRIVALENT_AMINE_RESIDUES and cl2.resname in TRIVALENT_ALDEHYDE_RESIDUES:
            return True
        return False

    if cl1.resname in DIVALENT_ALDEHYDE_RESIDUES and cl2.resname in DIVALENT_AMINE_RESIDUES:
        return True
    if cl1.resname in DIVALENT_AMINE_RESIDUES and cl2.resname in DIVALENT_ALDEHYDE_RESIDUES:
        return True
    return False


def read_crosslink(pdb_file: Union[str, Path]) -> List[Crosslink]:
    """
    Reads the crosslink information from a PDB file.

    Args:
        pdb_file (Union[str, Path]): Path to the PDB file.

    Returns:
        List[Crosslink]: List of Crosslink objects.
    """
    crosslinks = []
    pdb_path = Path(pdb_file).with_suffix(".pdb")

    with open(pdb_path, "r") as f:
        for line in f:
            resname = line[17:20].strip()
            atom_name = line[12:16].strip()
            if (
                (
                    resname in ("LYX", "LXY", "LYY", "LXX")
                    and atom_name in ("C13", "C12")
                )
                or (
                    resname in ("LY3", "LX3", "L3Y", "L2Y", "L3X", "L2X")
                    and atom_name == "CG"
                )
                or (resname in ("LY2", "LX2") and atom_name == "CB")
            ):
                crosslinks.append(
                    Crosslink(
                        resid=line[22:26].strip(),
                        resname=resname,
                        atom_name=atom_name,
                        chain=line[21],
                        position=[
                            float(line[29:38]),
                            float(line[38:46]),
                            float(line[46:56]),
                        ],
                        type="T",
                    )
                )
            elif (
                resname in ("L4Y", "L4X", "LY4", "LX4") and atom_name == "CE"
            ) or (resname in ("L5Y", "L5X", "LY5", "LX5") and atom_name == "NZ"):
                crosslinks.append(
                    Crosslink(
                        resid=line[22:26].strip(),
                        resname=resname,
                        atom_name=atom_name,
                        chain=line[21],
                        position=[
                            float(line[29:38]),
                            float(line[38:46]),
                            float(line[46:56]),
                        ],
                        type="D",
                    )
                )
            elif (
                resname == "LZS" and atom_name == "NZ1"
            ) or (resname == "LZD" and atom_name.startswith("CE")):
                crosslinks.append(
                    Crosslink(
                        resid=line[22:26].strip(),
                        resname=resname,
                        atom_name=atom_name,
                        chain=line[21],
                        position=[
                            float(line[29:38]),
                            float(line[38:46]),
                            float(line[46:56]),
                        ],
                        type="D",
                    )
                )
            elif (resname in ("LGX", "LPS") and atom_name == "CE") or (
                resname in ("AGS", "APD") and atom_name == "NZ"
            ):
                crosslinks.append(
                    Crosslink(
                        resid=line[22:26].strip(),
                        resname=resname,
                        atom_name=atom_name,
                        chain=line[21],
                        position=[
                            float(line[29:38]),
                            float(line[38:46]),
                            float(line[46:56]),
                        ],
                        type="D",
                    )
                )

    return crosslinks
