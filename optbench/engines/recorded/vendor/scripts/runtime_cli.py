#!/usr/bin/env python3
"""What the packaged gprn and gprd accept on their command lines.

The drivers list every option in their --help text, one per line as
"  --name <value>  description". A campaign that passes extra arguments to a
driver names them in its manifest; this module checks each name against the
runtime that will run it, so a flag the binary does not know stops the
campaign before any job exists.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import subprocess
import tarfile
import sys
from pathlib import Path

OPTION = re.compile(r"^\s+(--[A-Za-z0-9][A-Za-z0-9-]*)(?:\s|$)", re.M)
ESCAPES = re.compile(r"\x1b\[[0-9;]*m")


class CliError(ValueError):
    pass


def provider_environment(build: Path, prefix: Path, environment: dict[str, str]) -> dict[str, str]:
    """Discover communication modules without replacing explicit overrides."""
    environment = environment.copy()
    roots = (build.resolve(), prefix.resolve())
    if "UCX_MODULE_DIR" not in environment:
        for root in roots:
            modules = root / "lib/ucx"
            if modules.is_dir():
                environment["UCX_MODULE_DIR"] = str(modules)
                break
    if "IBV_DRIVERS" not in environment and "RDMAV_DRIVERS" not in environment:
        for root in roots:
            providers = sorted((root / "lib/libibverbs").glob("lib*-rdmav*.so"))
            stems = [str(path).rsplit("-rdmav", 1)[0] for path in providers if path.is_file()]
            if stems:
                environment["IBV_DRIVERS"] = ":".join(stems)
                break
    return environment


def runtime_environment(build: Path, prefix: Path) -> dict[str, str]:
    """The library path the campaign script gives the drivers."""
    environment = os.environ.copy()
    purelib = subprocess.check_output(
        [str(prefix / "bin/python"), "-c",
         "import sysconfig; print(sysconfig.get_paths()['purelib'])"],
        text=True).strip()
    environment["LD_LIBRARY_PATH"] = ":".join(
        part for part in (str(build / "lib"), str(prefix / "lib"),
                          purelib + "/torch/lib", environment.get("LD_LIBRARY_PATH", ""))
        if part)
    return provider_environment(build, prefix, environment)


def accepted_flags(build: Path, prefix: Path, program: str) -> set[str]:
    done = subprocess.run([str(build / program), "--help"], capture_output=True,
                          text=True, env=runtime_environment(build, prefix))
    if done.returncode != 0:
        raise CliError(f"{build / program} --help exited {done.returncode}: {done.stderr.strip()}")
    return set(OPTION.findall(ESCAPES.sub("", done.stdout)))


def extra_arguments(config: dict, key: str) -> list[str]:
    """The explicit argument list of a manifest key, validated as strings."""
    value = config.get(key, [])
    if not isinstance(value, list) or any(not isinstance(item, str) or not item for item in value):
        raise CliError(f"{key} must be a list of non-empty strings")
    return value


def unknown_flags(arguments: list[str], accepted: set[str]) -> list[str]:
    names = [item.split("=", 1)[0] for item in arguments if item.startswith("--")]
    return [name for name in names if name not in accepted]


def check_extra_arguments(config: dict, build: Path, prefix: Path) -> None:
    """Raise when a manifest's extra arguments name a flag the runtime lacks."""
    for key, program in (("band_extra_args", "gprn"), ("dimer_extra_args", "gprd")):
        arguments = extra_arguments(config, key)
        if not arguments:
            continue
        if arguments[0].startswith("--") is False:
            raise CliError(f"{key} must start with an option, not {arguments[0]!r}")
        missing = unknown_flags(arguments, accepted_flags(build, prefix, program))
        if missing:
            raise CliError(
                f"{key}: the runtime at {build} ({program}) does not accept "
                f"{', '.join(missing)}; no job was submitted")


def with_extra_arguments(config: dict, band: list[str] | None, dimer: list[str] | None) -> dict:
    """The manifest with the given lists; unchanged when both are empty."""
    result = dict(config)
    for key, value in (("band_extra_args", band), ("dimer_extra_args", dimer)):
        if value:
            result[key] = list(value)
    return result


if __name__ == "__main__":
    build, prefix, program = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]
    print("\n".join(sorted(accepted_flags(build, prefix, program))))


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def verify_runtime(build: Path, prefix: Path, archive_sha256: str | None = None,
                   require: dict | None = None, forbid: dict | None = None) -> dict:
    """Check a packaged runtime before any cell uses it; return the record.

    - every file listed in runtime.json has the recorded sha256, and the
      directory holds nothing else (runtime.json itself excepted);
    - with an expected archive hash: <build>.tar.gz, or the archive named
      by installation.json, hashes to it and its members equal the directory;
    - require / forbid map a program (gprn, gprd) to flags its --help must
      or must not list, so a runtime built from the wrong source is refused.
    Raises CliError naming every problem found.
    """
    problems: list[str] = []
    manifest = json.loads((build / "runtime.json").read_text())
    listed = manifest["files"]
    mismatched = [n for n, entry in listed.items()
                  if not (build / n).is_file() or _sha256(build / n) != entry["sha256"]]
    if mismatched:
        problems.append(f"files differ from runtime.json: {', '.join(sorted(mismatched))}")
    on_disk = {str(p.relative_to(build)) for p in build.rglob("*") if p.is_file()}
    extra = sorted(on_disk - set(listed) - {"runtime.json"})
    if extra:
        problems.append(f"files not in runtime.json: {', '.join(extra)}")
    record = {"source_revision": manifest.get("source_revision"),
              "files_checked": len(listed), "extra_files": extra}
    if archive_sha256:
        archive = build.with_name(build.name + ".tar.gz")
        installation = build.parent / "installation.json"
        if not archive.is_file() and installation.is_file():
            try:
                installed = json.loads(installation.read_text())
                entry = installed["archives"]["runtime"]
                archive = Path(entry["path"])
                if not archive.is_absolute():
                    archive = installation.parent / archive
                if entry["sha256"] != archive_sha256:
                    problems.append("installed archive checksum differs from requested checksum")
                if installed["source_revision"] != manifest.get("source_revision"):
                    problems.append("installed source revision differs from runtime.json")
                record["installation_sha256"] = _sha256(installation)
            except (KeyError, TypeError, ValueError, OSError) as error:
                problems.append(f"invalid installation record {installation}: {error}")
        record["archive"] = str(archive)
        if not archive.is_file():
            problems.append(f"archive {archive} does not exist")
        else:
            actual = _sha256(archive)
            record["archive_sha256"] = actual
            if actual != archive_sha256:
                problems.append(f"archive {archive} hashes to {actual}, expected {archive_sha256}")
            with tarfile.open(archive) as bundle:
                members = {m.name.split("/", 1)[1]: hashlib.sha256(bundle.extractfile(m).read()).hexdigest()
                           for m in bundle if m.isfile() and "/" in m.name}
            disk = {n: _sha256(build / n) for n in on_disk}
            if members != disk:
                differing = sorted(set(members) ^ set(disk) | {n for n in members.keys() & disk.keys()
                                                              if members[n] != disk[n]})
                problems.append(f"archive members differ from the directory: {', '.join(differing)}")
            record["archive_members"] = len(members)
    for key, want, flag_in_help in (("require_flags", require or {}, True),
                                    ("forbid_flags", forbid or {}, False)):
        record[key] = {}
        for program, flags in want.items():
            accepted = accepted_flags(build, prefix, program)
            for flag in flags:
                present = flag in accepted
                record[key].setdefault(program, {})[flag] = present
                if present != flag_in_help:
                    problems.append(f"{program} --help {'lacks' if flag_in_help else 'lists'} {flag}")
    if problems:
        raise CliError(f"the runtime at {build} is not what it claims: " + "; ".join(problems)
                       + "; no job was submitted")
    record["verified"] = True
    return record
