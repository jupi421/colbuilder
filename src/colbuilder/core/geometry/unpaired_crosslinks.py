"""
Utility to detect truly unpaired enzymatic crosslinks in generated caps files.

The detection mirrors the chemistry used later by topology generation: crosslink
markers are paired directly from the fragment coordinates using the same
compatibility rules and distance cutoff as ``amber.py``. This avoids mutating
residues that are chemically paired but happen to fall on disconnected or stale
connect rows.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Set, Tuple

import numpy as np

from .crosslink import (
    CROSSLINK_PAIR_DISTANCE_CUTOFF,
    TRIVALENT_ALDEHYDE_RESIDUES,
    Crosslink,
    are_compatible_crosslinks,
    read_crosslink,
)
from ..utils.logger import setup_logger

LOG = setup_logger(__name__)

PDB_SUBDIR_NAMES = ["D", "T", "NC", "DT"]
OPT_ID_CANDIDATES = [
    Path(".tmp") / "geometry_gen" / "crystalcontacts_from_colbuilder_opt_id.txt",
    Path("crystalcontacts_from_colbuilder_opt_id.txt"),
]

PAIR_TRIPLE_GROUPS = [
    ("LGX", "AGS"),
    ("L4Y", "L5Y"),
    ("L4X", "L5X"),
    ("LY4", "LY5"),
    ("LX4", "LX5"),
    ("APD", "LPS"),
    ("LZD", "LZS"),
    ("LYX", "LY3", "LY2"),
    ("LXX", "LX2", "LX3"),
    ("LXY", "L2Y", "L3Y"),
    ("LYY", "L2X", "L3X"),
]

ALL_RESIDUE_TYPES = sorted({name for group in PAIR_TRIPLE_GROUPS for name in group})

RESIDUE_TO_MUTATION = {
    "AGS": "ARG",
    "APD": "ARG",
    "LZS": "LYS",
    "LZD": "LYS",
    "LGX": "LYS",
    "LPS": "LYS",
}
DEFAULT_MUTATION = "LYS"

TRIVALENT_REQUIRED_MARKERS: Dict[str, Set[str]] = {
    resname: {"C12", "C13"} for resname in TRIVALENT_ALDEHYDE_RESIDUES
}


@dataclass
class MarkerRecord:
    pdb_file: str
    crosslink: Crosslink

    def residue_key(self) -> Tuple[str, str, str, str]:
        return (
            self.pdb_file,
            self.crosslink.resname,
            self.crosslink.resid,
            self.crosslink.chain,
        )

    def marker_key(self) -> Tuple[str, str, str, str, str]:
        return (
            self.pdb_file,
            self.crosslink.resname,
            self.crosslink.resid,
            self.crosslink.chain,
            self.crosslink.atom_name or "",
        )


class UnpairedCrosslinkFinder:
    """Detect crosslink residues whose markers do not find a valid partner."""

    def __init__(
        self,
        base_dir: Path,
        geom_dir: Optional[Path] = None,
        allowed_resnames: Optional[Set[str]] = None,
        system: Optional[Any] = None,
    ):
        self.base_dir = Path(base_dir).resolve()
        self.geom_root = (
            Path(geom_dir).resolve() if geom_dir else self.base_dir / ".tmp" / "geometry_gen"
        )
        self.allowed_resnames = set(allowed_resnames) if allowed_resnames else set(ALL_RESIDUE_TYPES)
        self.system = system

    def run(self) -> Tuple[List[str], Optional[Path]]:
        """
        Detect unpaired crosslink residues and write ``manual_replacements.txt``.

        Returns:
            (entries, path): entries are replacement lines
                "<pdb_file> <NEW_RES> <RESID> <CHAIN>".
        """
        markers, residues = self._build_crosslink_data()
        if not markers:
            LOG.info("No relevant crosslink residues found; skipping unpaired detection.")
            return [], None

        paired_marker_keys = self._find_paired_markers(markers)
        entries = self._build_unpaired_entries(residues, paired_marker_keys)

        if not entries:
            LOG.info("No unpaired crosslinks detected.")
            return [], None

        out_path = self._write_manual_replacements(entries)
        return [f"{pdb} {new_res} {resid} {chain}" for pdb, new_res, resid, chain, _ in entries], out_path

    def _find_opt_id(self) -> Optional[Path]:
        candidates: List[Path] = [
            self.geom_root / "crystalcontacts_from_colbuilder_opt_id.txt",
            self.base_dir / "crystalcontacts_from_colbuilder_opt_id.txt",
        ]
        for candidate in OPT_ID_CANDIDATES:
            candidates.append(self.base_dir / candidate)
        for abs_path in candidates:
            if abs_path.is_file():
                return abs_path
        return None

    def _read_opt_id(self, opt_path: Path) -> Set[int]:
        models: Set[int] = set()
        with opt_path.open("r") as f:
            for line in f:
                match = re.search(r"\b(\d+)\b", line.strip())
                if match:
                    models.add(int(match.group(1)))
        return models

    def _get_final_models(self) -> Set[int]:
        opt_id_path = self._find_opt_id()
        if opt_id_path:
            models = self._read_opt_id(opt_id_path)
            if models:
                return models

        if self.system is not None:
            try:
                return {int(float(model_id)) for model_id in self.system.get_models()}
            except Exception:
                return set()
        return set()

    def _find_pdb_dir(self, final_models: Set[int]) -> Optional[Path]:
        candidates: List[Path] = []
        if list(self.geom_root.glob("*.caps.pdb")):
            candidates.append(self.geom_root)

        for sub in PDB_SUBDIR_NAMES:
            candidate = self.geom_root / sub
            if candidate.is_dir():
                candidates.append(candidate)

        if not candidates:
            return None

        scored: List[Tuple[int, int, Path]] = []
        for candidate in candidates:
            caps_files = list(candidate.glob("*.caps.pdb"))
            if not caps_files:
                continue

            matching = 0
            for caps_file in caps_files:
                base = caps_file.name.split(".")[0]
                if not base.isdigit():
                    continue
                if not final_models or int(base) in final_models:
                    matching += 1
            scored.append((matching, len(caps_files), candidate))

        if not scored:
            return None

        best_match_count, _, best_path = max(scored, key=lambda item: (item[0], item[1]))
        if len(scored) > 1:
            LOG.warning(
                "Multiple geometry subfolders found (%s); using %s with %d matching caps.",
                ", ".join(path.name for _, _, path in scored),
                best_path.name,
                best_match_count,
            )
        return best_path

    def _build_crosslink_data(
        self,
    ) -> Tuple[List[MarkerRecord], Dict[Tuple[str, str, str, str], List[MarkerRecord]]]:
        final_models = self._get_final_models()
        pdb_dir = self._find_pdb_dir(final_models)
        if not pdb_dir:
            LOG.warning("No geometry caps folder found under %s", self.geom_root)
            return [], {}

        markers: List[MarkerRecord] = []
        residues: Dict[Tuple[str, str, str, str], List[MarkerRecord]] = {}

        for pdb_path in sorted(pdb_dir.glob("*.caps.pdb")):
            base = pdb_path.name.split(".")[0]
            if not base.isdigit():
                continue

            model_id = int(base)
            if final_models and model_id not in final_models:
                continue

            try:
                crosslinks = read_crosslink(pdb_path)
            except Exception as exc:
                LOG.warning("Could not read crosslinks from %s: %s", pdb_path, exc)
                continue

            for crosslink in crosslinks:
                if crosslink.resname not in self.allowed_resnames:
                    continue
                crosslink.model_id = model_id
                marker = MarkerRecord(pdb_file=pdb_path.name, crosslink=crosslink)
                markers.append(marker)
                residues.setdefault(marker.residue_key(), []).append(marker)

        return markers, residues

    @staticmethod
    def _find_paired_markers(markers: List[MarkerRecord]) -> Set[Tuple[str, str, str, str, str]]:
        paired: Set[Tuple[str, str, str, str, str]] = set()

        for index, marker in enumerate(markers):
            for partner in markers[index + 1 :]:
                if marker.crosslink.model_id == partner.crosslink.model_id:
                    continue
                if not are_compatible_crosslinks(marker.crosslink, partner.crosslink):
                    continue

                distance = float(
                    np.linalg.norm(marker.crosslink.position - partner.crosslink.position)
                )
                if distance < CROSSLINK_PAIR_DISTANCE_CUTOFF:
                    paired.add(marker.marker_key())
                    paired.add(partner.marker_key())

        LOG.info(
            "Crosslink pairing scan marked %d/%d markers as paired.",
            len(paired),
            len(markers),
        )
        return paired

    @staticmethod
    def _is_residue_fully_paired(
        residue_markers: Iterable[MarkerRecord],
        paired_marker_keys: Set[Tuple[str, str, str, str, str]],
    ) -> bool:
        residue_markers = list(residue_markers)
        if not residue_markers:
            return True

        resname = residue_markers[0].crosslink.resname
        if resname in TRIVALENT_REQUIRED_MARKERS:
            paired_atoms = {
                marker.crosslink.atom_name
                for marker in residue_markers
                if marker.marker_key() in paired_marker_keys and marker.crosslink.atom_name
            }
            return TRIVALENT_REQUIRED_MARKERS[resname].issubset(paired_atoms)

        return any(marker.marker_key() in paired_marker_keys for marker in residue_markers)

    def _build_unpaired_entries(
        self,
        residues: Dict[Tuple[str, str, str, str], List[MarkerRecord]],
        paired_marker_keys: Set[Tuple[str, str, str, str, str]],
    ) -> List[Tuple[str, str, str, str, str]]:
        entries: List[Tuple[str, str, str, str, str]] = []

        for (pdb_file, resname, resid, chain), residue_markers in residues.items():
            if self._is_residue_fully_paired(residue_markers, paired_marker_keys):
                continue
            new_res = RESIDUE_TO_MUTATION.get(resname, DEFAULT_MUTATION)
            entries.append((pdb_file, new_res, resid, chain, resname))

        def sort_key(entry: Tuple[str, str, str, str, str]):
            pdb_file, _, resid, chain, orig_res = entry
            base = pdb_file.split(".")[0]
            try:
                idx = int(base)
            except ValueError:
                idx = base
            try:
                resid_key = int(resid)
            except ValueError:
                resid_key = resid
            return (idx, chain, resid_key, orig_res)

        entries.sort(key=sort_key)
        return entries

    def _write_manual_replacements(
        self, entries: List[Tuple[str, str, str, str, str]]
    ) -> Path:
        out_path = self.base_dir / "manual_replacements.txt"
        with out_path.open("w") as f:
            for pdb_file, new_res, resid, chain, _ in entries:
                f.write(f"{pdb_file} {new_res} {resid} {chain}\n")
        LOG.info("Found %d unpaired residues; wrote %s", len(entries), out_path)
        return out_path
