"""
pmf_engine.py
Core Peptide Mass Fingerprinting (PMF) logic for SECB3103 Bioinformatics II.
"""

from bisect import bisect_left, bisect_right
import csv
from dataclasses import dataclass
from datetime import date
import math
from pathlib import Path
import re
from typing import Dict, List, Optional, Tuple
import urllib.error
import urllib.request

H2O_MONO_MASS = 18.010565
PROTON_MASS = 1.007276
DEFAULT_MASS_CSV = Path(__file__).resolve().parent / "amino_acid_masses.csv"


@dataclass(frozen=True)
class ProteinRecord:
    accession: str
    name: str
    sequence: str
    version: str = "N/A"
    retrieved_date: str = ""


@dataclass(frozen=True)
class PeptideRecord:
    accession: str
    protein_name: str
    peptide: str
    start: int  # 0-based inclusive
    end: int    # 0-based exclusive
    missed_cleavages: int
    mz: float   # Theoretical [M+H]+


@dataclass(frozen=True)
class MatchRecord:
    peak_id: int
    observed_mz: float
    predicted_mz: float
    signed_error: float  # observed - predicted
    peptide_record: PeptideRecord


def load_amino_acid_masses(csv_path: str | Path = DEFAULT_MASS_CSV) -> Dict[str, float]:
    """Load monoisotopic residue masses from amino_acid_masses.csv into a dictionary."""
    path = Path(csv_path)
    if not path.exists():
        raise FileNotFoundError(
            f"Residue mass table not found at '{path}'. Ensure 'amino_acid_masses.csv' is in the same folder."
        )

    masses: Dict[str, float] = {}
    with open(path, mode="r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            aa = row["residue"].strip().upper()
            masses[aa] = float(row["mass_da"])

    if len(masses) != 20:
        raise ValueError(f"Expected 20 standard amino acid masses, loaded {len(masses)}.")
    return masses


def parse_and_validate_peaks(raw_text: str) -> Tuple[List[float], List[str], List[str]]:
    """
    Parse observed m/z peaks separated by spaces, commas, or newlines.
    Rejects empty, non-numeric, non-finite, or non-positive inputs.
    Removes exact duplicates while preserving order and reporting them.
    Returns: (clean_peaks, duplicate_reports, rejected_reports)
    """
    if raw_text is None or not str(raw_text).strip():
        raise ValueError("Peak input cannot be empty.")

    tokens = [t.strip() for t in re.split(r"[\s,;]+", str(raw_text).strip()) if t.strip()]
    clean_peaks: List[float] = []
    seen = set()
    duplicates: List[str] = []
    rejected: List[str] = []

    for tok in tokens:
        try:
            val = float(tok)
        except ValueError:
            rejected.append(f"'{tok}' (non-numeric)")
            continue

        if not math.isfinite(val) or val <= 0.0:
            rejected.append(f"'{tok}' (non-finite or non-positive)")
            continue

        if val in seen:
            duplicates.append(f"{val} (exact duplicate removed)")
        else:
            seen.add(val)
            clean_peaks.append(val)

    return clean_peaks, duplicates, rejected


def validate_sequence(seq: str, amino_acid_masses: Dict[str, float]) -> str:
    """Clean whitespace and validate that all characters exist in the 20-residue table."""
    cleaned = re.sub(r"\s+", "", seq).upper()
    if not cleaned:
        raise ValueError("Protein sequence cannot be empty.")
    invalid_chars = sorted(set(cleaned) - set(amino_acid_masses.keys()))
    if invalid_chars:
        raise ValueError(
            f"Sequence contains invalid/non-standard residues: {', '.join(invalid_chars)}"
        )
    return cleaned


def parse_fasta(fasta_text: str, amino_acid_masses: Dict[str, float]) -> List[ProteinRecord]:
    """Parse one or more FASTA entries and validate sequences."""
    records: List[ProteinRecord] = []
    header = None
    seq_chunks: List[str] = []

    def _finalize(hdr: str, chunks: List[str]) -> ProteinRecord:
        raw_seq = "".join(chunks)
        valid_seq = validate_sequence(raw_seq, amino_acid_masses)
        hdr_body = hdr[1:].strip()

        # Extract UniProt style >sp|ACCESSION|ENTRY_NAME Description ... SV=X
        acc_match = re.match(r"^(?:sp|tr)\|([A-Z0-9]+)\|(\S+)\s*(.*)$", hdr_body)
        if acc_match:
            accession = acc_match.group(1)
            entry_name = acc_match.group(2)
            rest = acc_match.group(3)
            sv_match = re.search(r"\bSV=(\d+)", rest)
            dt_match = re.search(r"\bretrieved=([0-9-]+)", rest)
            version = f"v{sv_match.group(1)}" if sv_match else "N/A"
            ret_date = dt_match.group(1) if dt_match else str(date.today())
            desc = re.split(r"\s+(?:OS|OX|GN|PE|SV|retrieved)=", rest)[0].strip()
            name = f"{desc} ({entry_name})" if desc else entry_name
        else:
            parts = hdr_body.split(None, 1)
            accession = parts[0] if parts else "CUSTOM"
            name = parts[1] if len(parts) > 1 else accession
            version = "N/A"
            ret_date = str(date.today())

        return ProteinRecord(
            accession=accession,
            name=name,
            sequence=valid_seq,
            version=version,
            retrieved_date=ret_date,
        )

    for line in fasta_text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append(_finalize(header, seq_chunks))
            header = line
            seq_chunks = []
        else:
            if header is None:
                raise ValueError("FASTA format error: sequence data found before '>' header.")
            seq_chunks.append(line)

    if header is not None:
        records.append(_finalize(header, seq_chunks))

    if not records:
        raise ValueError("No valid FASTA records found.")
    return records


def fetch_uniprot_fasta(accessions: List[str], amino_acid_masses: Dict[str, float]) -> Tuple[List[ProteinRecord], List[str]]:
    """Retrieve canonical FASTA sequences from UniProt REST API by accession ID."""
    fetched: List[ProteinRecord] = []
    errors: List[str] = []
    today_str = str(date.today())

    for raw_acc in accessions:
        acc = raw_acc.strip().upper()
        if not acc:
            continue
        url = f"https://rest.uniprot.org/uniprotkb/{acc}.fasta"
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "SECB3103-PMF-App/1.0"})
            with urllib.request.urlopen(req, timeout=10) as resp:
                fasta_data = resp.read().decode("utf-8")
                recs = parse_fasta(fasta_data, amino_acid_masses)
                for r in recs:
                    fetched.append(
                        ProteinRecord(
                            accession=r.accession,
                            name=r.name,
                            sequence=r.sequence,
                            version=r.version,
                            retrieved_date=today_str,
                        )
                    )
        except urllib.error.HTTPError as e:
            errors.append(f"{acc}: HTTP {e.code} ({e.reason}) — check accession ID.")
        except Exception as e:
            errors.append(f"{acc}: Retrieval failed ({e}).")

    return fetched, errors


def calculate_mh_plus(peptide: str, amino_acid_masses: Dict[str, float]) -> float:
    """
    Theoretical [M+H]+ = sum(monoisotopic residue masses) + H2O + H+.
    Retains full floating-point precision internally.
    """
    res_sum = sum(amino_acid_masses[aa] for aa in peptide)
    return res_sum + H2O_MONO_MASS + PROTON_MASS


def digest_protein(
    protein: ProteinRecord,
    amino_acid_masses: Dict[str, float],
    max_missed_cleavages: int = 1,
) -> List[PeptideRecord]:
    """
    In silico tryptic digestion:
    - Cut after K or R unless immediately followed by P.
    - Emit final non-empty segment.
    - Keep repeated occurrences and short peptides.
    - Zero-based, end-exclusive intervals [start, end).
    - For max_missed_cleavages >= 1, join adjacent peptides up to max_missed_cleavages.
    """
    if max_missed_cleavages < 0:
        raise ValueError("max_missed_cleavages must be >= 0.")

    seq = protein.sequence
    n = len(seq)
    zero_mc_segments: List[Tuple[str, int, int]] = []
    start = 0

    for i in range(n):
        aa = seq[i]
        if aa in ("K", "R"):
            if i + 1 < n and seq[i + 1] == "P":
                continue
            end = i + 1
            zero_mc_segments.append((seq[start:end], start, end))
            start = end

    if start < n:
        zero_mc_segments.append((seq[start:n], start, n))

    peptides: List[PeptideRecord] = []
    num_seg = len(zero_mc_segments)

    for mc in range(max_missed_cleavages + 1):
        for i in range(num_seg - mc):
            joined_seq = "".join(zero_mc_segments[k][0] for k in range(i, i + mc + 1))
            seg_start = zero_mc_segments[i][1]
            seg_end = zero_mc_segments[i + mc][2]
            mz_val = calculate_mh_plus(joined_seq, amino_acid_masses)
            peptides.append(
                PeptideRecord(
                    accession=protein.accession,
                    protein_name=protein.name,
                    peptide=joined_seq,
                    start=seg_start,
                    end=seg_end,
                    missed_cleavages=mc,
                    mz=mz_val,
                )
            )

    return peptides


def search_exhaustive(
    observed_peaks: List[float],
    all_peptides: List[PeptideRecord],
    tolerance: float,
) -> List[MatchRecord]:
    """Compare every observed peak against every theoretical peptide."""
    if tolerance < 0:
        raise ValueError("Tolerance must be non-negative.")

    matches: List[MatchRecord] = []
    for peak_idx, obs_mz in enumerate(observed_peaks, start=1):
        for pep in all_peptides:
            diff = obs_mz - pep.mz
            if abs(diff) <= tolerance:
                matches.append(
                    MatchRecord(
                        peak_id=peak_idx,
                        observed_mz=obs_mz,
                        predicted_mz=pep.mz,
                        signed_error=diff,
                        peptide_record=pep,
                    )
                )
    return matches


def build_mass_index(all_peptides: List[PeptideRecord]) -> Tuple[List[float], List[PeptideRecord]]:
    """Sort peptide records by predicted m/z while retaining identical masses."""
    sorted_peps = sorted(all_peptides, key=lambda p: p.mz)
    sorted_mzs = [p.mz for p in sorted_peps]
    return sorted_mzs, sorted_peps


def search_indexed(
    observed_peaks: List[float],
    mass_index: Tuple[List[float], List[PeptideRecord]],
    tolerance: float,
) -> List[MatchRecord]:
    """Use binary search (bisect_left / bisect_right) to retrieve records within ±tolerance."""
    if tolerance < 0:
        raise ValueError("Tolerance must be non-negative.")

    sorted_mzs, sorted_peps = mass_index
    matches: List[MatchRecord] = []

    for peak_idx, obs_mz in enumerate(observed_peaks, start=1):
        low = obs_mz - tolerance
        high = obs_mz + tolerance
        left_idx = bisect_left(sorted_mzs, low)
        right_idx = bisect_right(sorted_mzs, high)

        for idx in range(left_idx, right_idx):
            pep = sorted_peps[idx]
            matches.append(
                MatchRecord(
                    peak_id=peak_idx,
                    observed_mz=obs_mz,
                    predicted_mz=pep.mz,
                    signed_error=obs_mz - pep.mz,
                    peptide_record=pep,
                )
            )
    return matches


def summarize_and_rank(
    proteins: List[ProteinRecord],
    observed_peaks: List[float],
    matches: List[MatchRecord],
) -> List[dict]:
    """
    Summarize per-protein matches, sequence coverage (union of covered intervals),
    ambiguity flags, and rank by distinct matched peaks DESC, then coverage % DESC.
    """
    total_peaks = len(observed_peaks)
    matches_by_acc: Dict[str, List[MatchRecord]] = {p.accession: [] for p in proteins}
    global_peak_to_peps: Dict[int, List[MatchRecord]] = {}

    for m in matches:
        if m.peptide_record.accession in matches_by_acc:
            matches_by_acc[m.peptide_record.accession].append(m)
        global_peak_to_peps.setdefault(m.peak_id, []).append(m)

    summaries = []
    for prot in proteins:
        prot_matches = matches_by_acc[prot.accession]
        distinct_peak_ids = sorted({m.peak_id for m in prot_matches})
        matched_count = len(distinct_peak_ids)
        matched_pct = (matched_count / total_peaks * 100.0) if total_peaks > 0 else 0.0

        # Check intra-protein ambiguity (multiple peptides in THIS protein matching the same peak)
        prot_peak_to_peps: Dict[int, List[MatchRecord]] = {}
        for m in prot_matches:
            prot_peak_to_peps.setdefault(m.peak_id, []).append(m)

        has_intra_protein_ambiguity = any(len(plist) > 1 for plist in prot_peak_to_peps.values())
        has_shared_db_peaks = any(len(global_peak_to_peps[pid]) > 1 for pid in distinct_peak_ids)

        # Distinct covered residue positions (handles overlapping peptides without double counting)
        covered_positions = set()
        for m in prot_matches:
            for pos in range(m.peptide_record.start, m.peptide_record.end):
                covered_positions.add(pos)

        seq_len = len(prot.sequence)
        covered_count = len(covered_positions)
        coverage_pct = (covered_count / seq_len * 100.0) if seq_len > 0 else 0.0

        unmatched_peaks = [
            observed_peaks[i - 1]
            for i in range(1, total_peaks + 1)
            if i not in distinct_peak_ids
        ]

        summaries.append(
            {
                "accession": prot.accession,
                "name": prot.name,
                "version": prot.version,
                "retrieved_date": prot.retrieved_date,
                "length": seq_len,
                "matched_peaks": matched_count,
                "total_peaks": total_peaks,
                "matched_pct": matched_pct,
                "covered_residues": covered_count,
                "coverage_pct": coverage_pct,
                "coverage_label": "Possible mapped coverage" if has_intra_protein_ambiguity else "Mapped coverage",
                "ambiguous_assignments": has_intra_protein_ambiguity or has_shared_db_peaks,
                "covered_positions": covered_positions,
                "unmatched_peaks": unmatched_peaks,
                "matches": sorted(prot_matches, key=lambda x: (x.peak_id, x.peptide_record.start)),
            }
        )

    # Rank by distinct matched peaks DESC, then coverage % DESC
    summaries.sort(key=lambda r: (r["matched_peaks"], r["coverage_pct"]), reverse=True)

    # Assign rank and detect ties
    for idx, row in enumerate(summaries):
        if idx > 0 and (
            row["matched_peaks"] == summaries[idx - 1]["matched_peaks"]
            and math.isclose(row["coverage_pct"], summaries[idx - 1]["coverage_pct"], rel_tol=1e-9)
        ):
            row["rank"] = summaries[idx - 1]["rank"]
            row["tied"] = True
            summaries[idx - 1]["tied"] = True
        else:
            row["rank"] = idx + 1
            row["tied"] = False

    return summaries