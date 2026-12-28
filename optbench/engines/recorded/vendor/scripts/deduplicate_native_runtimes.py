#!/usr/bin/env python3
"""Share identical extents among inactive native runtime libraries on Btrfs."""
import argparse
from collections import defaultdict
import json
import os
from pathlib import Path
import shutil
import subprocess
import time

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--software", type=Path, required=True)
parser.add_argument("--output", type=Path, required=True)
args = parser.parse_args()
software = args.software.resolve()
active = set()
for maps in Path("/proc").glob("[0-9]*/maps"):
    try:
        for line in maps.read_text().splitlines():
            fields = line.split(maxsplit=5)
            if len(fields) == 6 and fields[5].startswith(str(software) + "/"):
                active.add(Path(fields[5]).relative_to(software).parts[0])
    except (PermissionError, FileNotFoundError, ProcessLookupError):
        pass
groups = defaultdict(list)
sizes = {}
for manifest in sorted(software.glob("native-*/runtime.json")):
    root = manifest.parent
    if root.name in active:
        continue
    data = json.loads(manifest.read_text())
    for relative, record in data["files"].items():
        path = root / relative
        if not relative.startswith("lib/") or path.is_symlink() or not path.is_file():
            continue
        stat = path.stat()
        if stat.st_uid != os.getuid() or stat.st_size < 4096:
            continue
        key = (record["sha256"], stat.st_size)
        groups[key].append(path)
        sizes[path] = stat.st_size
duplicates = [paths for paths in groups.values() if len(paths) > 1]
report = {
    "active_runtimes_excluded": sorted(active),
    "groups": [[str(p.relative_to(software)) for p in paths] for paths in duplicates],
    "file_count": sum(map(len, duplicates)),
    "sharing_upper_bound_bytes": sum(sizes[paths[0]] * (len(paths) - 1) for paths in duplicates),
    "free_bytes_before": shutil.disk_usage(software).free,
    "files_deleted": 0,
}
args.output.parent.mkdir(parents=True, exist_ok=True)
args.output.write_text(json.dumps(report, indent=2) + "\n")
print(json.dumps({k: v for k, v in report.items() if k != "groups"}), flush=True)
payload = "\n\n".join("\n".join(map(str, paths)) for paths in duplicates) + "\n\n"
started = time.monotonic()
with args.output.with_suffix(".log").open("w") as log:
    result = subprocess.run(
        ["nice", "-n", "15", "duperemove", "-dq", "--io-threads=1",
         "--cpu-threads=1", "--fdupes"], input=payload, text=True,
        stdout=log, stderr=subprocess.STDOUT, check=False)
report.update(returncode=result.returncode, seconds=time.monotonic() - started,
              free_bytes_after=shutil.disk_usage(software).free)
args.output.write_text(json.dumps(report, indent=2) + "\n")
print(json.dumps({k: v for k, v in report.items() if k != "groups"}), flush=True)
raise SystemExit(result.returncode)
