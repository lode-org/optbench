"""Recreate Meson configuration while preserving the complete prior build."""
import argparse
import ast
import configparser
from pathlib import Path
import subprocess

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("build", type=Path)
parser.add_argument("backup", type=Path)
parser.add_argument("--configuration", type=Path)
args = parser.parse_args()
build = args.build.resolve()
configuration = configparser.ConfigParser(interpolation=None, delimiters=("=",))
configuration.read(args.configuration or build / "meson-private/cmd_line.txt")
command = ["meson", "setup", str(build)]
for name, value in configuration.items("options"):
    if name == "use_featomic":
        value = {"true": "enabled", "false": "disabled"}.get(value.lower(), value)
    command.append(f"-D{name}={value}")
if configuration.has_section("properties"):
    for name in ("native_file", "cross_file"):
        for path in ast.literal_eval(configuration.get("properties", name, fallback="[]")):
            command.extend(["--" + name.replace("_", "-"), path])
args.backup.parent.mkdir(parents=True, exist_ok=True)
build.rename(args.backup)
subprocess.run(command, check=True)
