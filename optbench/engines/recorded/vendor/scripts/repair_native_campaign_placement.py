#!/usr/bin/env python3
"""Restore CPU placement for the user's running native GP campaign jobs."""
import argparse
import getpass
from pathlib import Path
import re
import subprocess
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    jobs = subprocess.check_output(["squeue", "-r", "-h", "-u", getpass.getuser(),
                                    "-t", "RUNNING", "-o", "%i|%j"], text=True)
    for line in jobs.splitlines():
        name, separator, title = line.partition("|")
        if separator != "|" or title.strip() != "gpr-native44":
            continue
        details = subprocess.check_output(["scontrol", "show", "job", name.strip()], text=True)
        job = re.search(r"\bJobId=(\d+)\b", details).group(1)
        threads = re.search(r"\bCPUs/Task=(\d+)\b", details).group(1)
        subprocess.run(["srun", "--jobid=" + job, "--overlap", "-n1", "-c" + threads,
                        "--hint=nomultithread", "--cpu-bind=verbose", sys.executable,
                        str(Path(__file__).with_name("repair_native_placement.py")),
                        "--job-id", job, "--output", str(args.output / (job + ".json"))], check=True)


if __name__ == "__main__":
    main()
