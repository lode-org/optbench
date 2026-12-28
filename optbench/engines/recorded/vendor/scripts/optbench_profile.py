"""Label results sampled by the maintained native process profiler."""

import argparse
import hashlib
import json
from pathlib import Path
import sys
import tomllib


def profiler_prefix(mode, launcher):
    """Use launch-time sampling for the complete benchmark process tree."""
    if mode is None:
        return []
    if mode != "perf":
        raise ValueError("OptBench profiler must be perf or omitted")
    return [sys.executable, str(launcher), "--perf"]


def digest(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def mark_profiled(data, profile, launcher):
    """Retain scientific outcomes while excluding sampled wall times from comparisons."""
    data, profile, launcher = Path(data), Path(profile), Path(launcher)
    settings = tomllib.loads(profile.read_text())
    mode = settings["runtime"].get("profiler")
    if not profiler_prefix(mode, launcher):
        raise ValueError("result marking requires an explicit profiler")
    files = sorted(data.parent.glob("uv-perf-*.data"))
    if not files or any(path.stat().st_size == 0 for path in files):
        raise ValueError("profiling produced no nonempty perf data")
    starts = data.with_suffix(".starts.jsonl")
    score = data.with_suffix(".v2.json")
    rows = [json.loads(line) for line in starts.read_text().splitlines()]
    record = json.loads(score.read_text())
    legacy = data.read_text()
    metadata = {
        "name": mode, "scope": "process_tree", "wall_time_comparable": False,
        "profile": str(profile.resolve()), "profile_sha256": digest(profile),
        "launcher": str(launcher.resolve()), "launcher_sha256": digest(launcher),
        "artifacts": [{"path": str(path.resolve()), "sha256": digest(path)}
                      for path in files],
    }
    for row in rows:
        row.update(profiled=True, profiler=mode, wall_time_comparable=False)
    record.setdefault("provenance", {})["profiler"] = metadata
    record.update(profiled=True, wall_time_comparable=False)
    starts.write_text("".join(json.dumps(row, sort_keys=True) + "\n" for row in rows))
    score.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")
    marker = "# profiler=perf wall_time_comparable=false\n"
    data.write_text(marker + legacy.removeprefix(marker))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--profile", type=Path, required=True)
    parser.add_argument("--launcher", type=Path, required=True)
    args = parser.parse_args()
    mark_profiled(args.data, args.profile, args.launcher)


if __name__ == "__main__":
    main()
