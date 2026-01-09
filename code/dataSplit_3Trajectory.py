
"""
Split open-ended survey CSV by:
  condition_type (majority / minority / minorityDiffusion)
    -> task_type (informative / normative)
      -> opinion trajectory group (always_pos / always_neg / mixed)

Inputs
  - refined_data/FINAL_post_open_surveys_rows_refined.csv
  - refined_data/FINAL_3Trajectory_Opinion-ParticipantNo.csv

Outputs
  - refined_data/3Trajectory_openEnded_Survey/{condition_type}-{task_type}-{pattern}.csv

Usage (from project root)
  python code/dataSplit_3Trajectory.py

Optional
  python code/dataSplit_3Trajectory.py --output-dir refined_data/3Trajectory_openEnded_Survey
"""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple


CONDITION_TYPES: Tuple[str, ...] = ("majority", "minority", "minorityDiffusion")
TASK_TYPES: Tuple[str, ...] = ("informative", "normative")
PATTERNS: Tuple[str, ...] = ("always_pos", "always_neg", "mixed")


def _normalize_task_type(value: Optional[str]) -> str:
    v = (value or "").strip().lower()
    # tolerate "Informative"/"Normative" from other files
    if v in {"informative", "normative"}:
        return v
    return v


def _normalize_condition_type(value: Optional[str]) -> str:
    raw = (value or "").strip()
    low = raw.lower()

    if low == "majority":
        return "majority"
    if low == "minority":
        return "minority"

    # tolerate variants like "minoritydiffusion", "minority_diffusion"
    low_compact = low.replace("_", "")
    if low_compact == "minoritydiffusion":
        return "minorityDiffusion"

    return raw


def _parse_int(value: Optional[str]) -> Optional[int]:
    if value is None:
        return None
    s = value.strip()
    if not s:
        return None
    try:
        # be tolerant to "1.0" style values
        if "." in s:
            return int(float(s))
        return int(s)
    except ValueError:
        return None


def load_participant_pattern_map(
    traj_csv_path: Path,
) -> Dict[str, Dict[int, str]]:
    """
    Returns:
      { task_type_lower: { participant_no: pattern } }
    """
    task_to_participant_to_pattern: Dict[str, Dict[int, str]] = defaultdict(dict)

    with traj_csv_path.open("r", encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        required_cols = {"task_type", "opinion_traj_group", "participant_no"}
        if reader.fieldnames is None or not required_cols.issubset(set(reader.fieldnames)):
            raise ValueError(
                f"Trajectory CSV is missing required columns: {sorted(required_cols)} "
                f"(found={reader.fieldnames})"
            )

        for row in reader:
            task_type = _normalize_task_type(row.get("task_type"))
            pattern = (row.get("opinion_traj_group") or "").strip()
            participant_no = _parse_int(row.get("participant_no"))

            if task_type not in TASK_TYPES:
                # ignore unexpected task types (but keep script tolerant)
                continue
            if participant_no is None:
                continue
            if pattern not in PATTERNS:
                continue

            existing = task_to_participant_to_pattern[task_type].get(participant_no)
            if existing is not None and existing != pattern:
                raise ValueError(
                    f"Conflicting trajectory group for participant_no={participant_no}, "
                    f"task_type={task_type}: {existing} vs {pattern}"
                )
            task_to_participant_to_pattern[task_type][participant_no] = pattern

    return dict(task_to_participant_to_pattern)


def split_open_ended_survey(
    survey_csv_path: Path,
    participant_pattern_map: Dict[str, Dict[int, str]],
    *,
    condition_types: Sequence[str] = CONDITION_TYPES,
    task_types: Sequence[str] = TASK_TYPES,
    patterns: Sequence[str] = PATTERNS,
) -> Tuple[List[str], Dict[Tuple[str, str, str], List[dict]], Dict[str, Set[int]]]:
    """
    Returns:
      - fieldnames
      - rows_by_key: {(condition_type, task_type, pattern): [rows...]}
      - missing_in_mapping_by_task: {task_type: {participant_no, ...}}
    """
    rows_by_key: Dict[Tuple[str, str, str], List[dict]] = {
        (c, t, p): [] for c in condition_types for t in task_types for p in patterns
    }
    missing_in_mapping_by_task: Dict[str, Set[int]] = defaultdict(set)
    unknown_condition_types: Set[str] = set()
    unknown_task_types: Set[str] = set()

    with survey_csv_path.open("r", encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        if reader.fieldnames is None:
            raise ValueError("Open-ended survey CSV has no header row.")
        fieldnames = list(reader.fieldnames)

        required_cols = {"participant_no", "condition_type", "task_type"}
        if not required_cols.issubset(set(fieldnames)):
            raise ValueError(
                f"Open-ended survey CSV is missing required columns: {sorted(required_cols)} "
                f"(found={fieldnames})"
            )

        for row in reader:
            condition_type = _normalize_condition_type(row.get("condition_type"))
            task_type = _normalize_task_type(row.get("task_type"))
            participant_no = _parse_int(row.get("participant_no"))

            if condition_type not in condition_types:
                unknown_condition_types.add(condition_type)
                continue
            if task_type not in task_types:
                unknown_task_types.add(task_type)
                continue
            if participant_no is None:
                continue

            pattern = participant_pattern_map.get(task_type, {}).get(participant_no)
            if pattern is None:
                missing_in_mapping_by_task[task_type].add(participant_no)
                continue

            key = (condition_type, task_type, pattern)
            rows_by_key[key].append(row)

    # print warnings here? (caller prints)
    if unknown_condition_types:
        print(
            "[WARN] Unknown condition_type values found in survey CSV (skipped): "
            + ", ".join(sorted(unknown_condition_types))
        )
    if unknown_task_types:
        print(
            "[WARN] Unknown task_type values found in survey CSV (skipped): "
            + ", ".join(sorted(unknown_task_types))
        )

    return fieldnames, rows_by_key, dict(missing_in_mapping_by_task)


def write_split_files(
    output_dir: Path,
    fieldnames: Sequence[str],
    rows_by_key: Dict[Tuple[str, str, str], List[dict]],
    *,
    condition_types: Sequence[str] = CONDITION_TYPES,
    task_types: Sequence[str] = TASK_TYPES,
    patterns: Sequence[str] = PATTERNS,
    encoding: str = "utf-8",
) -> Dict[Tuple[str, str, str], int]:
    output_dir.mkdir(parents=True, exist_ok=True)

    counts: Dict[Tuple[str, str, str], int] = {}
    for condition_type in condition_types:
        for task_type in task_types:
            for pattern in patterns:
                key = (condition_type, task_type, pattern)
                out_path = output_dir / f"{condition_type}-{task_type}-{pattern}.csv"
                rows = rows_by_key.get(key, [])

                with out_path.open("w", encoding=encoding, newline="") as f:
                    writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
                    writer.writeheader()
                    writer.writerows(rows)

                counts[key] = len(rows)

    return counts


def build_default_paths() -> Tuple[Path, Path, Path]:
    # code/dataSplit_3Trajectory.py -> project_root/
    project_root = Path(__file__).resolve().parents[1]
    survey_csv = project_root / "refined_data" / "FINAL_post_open_surveys_rows_refined.csv"
    traj_csv = project_root / "refined_data" / "FINAL_3Trajectory_Opinion-ParticipantNo.csv"
    out_dir = project_root / "refined_data" / "3Trajectory_openEnded_Survey"
    return survey_csv, traj_csv, out_dir


def parse_args() -> argparse.Namespace:
    survey_csv, traj_csv, out_dir = build_default_paths()

    parser = argparse.ArgumentParser(
        description=(
            "Split FINAL_post_open_surveys_rows_refined.csv by condition_type/task_type/"
            "opinion trajectory group and write to refined_data/3Trajectory_openEnded_Survey."
        )
    )
    parser.add_argument(
        "--input-survey",
        default=str(survey_csv),
        help="Path to FINAL_post_open_surveys_rows_refined.csv",
    )
    parser.add_argument(
        "--input-traj",
        default=str(traj_csv),
        help="Path to FINAL_3Trajectory_Opinion-ParticipantNo.csv",
    )
    parser.add_argument(
        "--output-dir",
        default=str(out_dir),
        help="Directory to write split CSV files",
    )
    parser.add_argument(
        "--output-encoding",
        default="utf-8",
        help="Encoding for output CSV files (default: utf-8)",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    survey_csv_path = Path(args.input_survey)
    traj_csv_path = Path(args.input_traj)
    output_dir = Path(args.output_dir)

    print("=== 3Trajectory OpenEnded Survey Split ===")
    print(f"- input survey : {survey_csv_path}")
    print(f"- input traj   : {traj_csv_path}")
    print(f"- output dir   : {output_dir}")

    if not survey_csv_path.exists():
        raise FileNotFoundError(f"Survey CSV not found: {survey_csv_path}")
    if not traj_csv_path.exists():
        raise FileNotFoundError(f"Trajectory CSV not found: {traj_csv_path}")

    participant_pattern_map = load_participant_pattern_map(traj_csv_path)
    fieldnames, rows_by_key, missing_in_mapping_by_task = split_open_ended_survey(
        survey_csv_path, participant_pattern_map
    )
    counts = write_split_files(
        output_dir,
        fieldnames,
        rows_by_key,
        encoding=str(args.output_encoding),
    )

    print("\n--- Output (row counts) ---")
    total_written = 0
    for condition_type in CONDITION_TYPES:
        for task_type in TASK_TYPES:
            for pattern in PATTERNS:
                key = (condition_type, task_type, pattern)
                n = counts.get(key, 0)
                total_written += n
                print(f"- {condition_type}-{task_type}-{pattern}: {n}")

    if missing_in_mapping_by_task:
        print("\n[WARN] Some rows were skipped because participant_no was not found in trajectory map:")
        for task_type, participants in sorted(missing_in_mapping_by_task.items()):
            sample = ", ".join(map(str, sorted(list(participants))[:20]))
            more = "" if len(participants) <= 20 else f" ... (+{len(participants)-20} more)"
            print(f"- {task_type}: {len(participants)} participants (sample: {sample}{more})")

    print(f"\nDone. Total rows written across all files: {total_written}")


if __name__ == "__main__":
    main()

