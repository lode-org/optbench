#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Assemble, check and verify the public payload of a release's records.

The payload is a directory shaped like this repository. It holds the record
sets a publication config names, read from one revision of the repository,
the exact external inputs the committed list names, a dataset card and a
manifest. Nothing in it is read from the working tree, so the stated
revision describes every repository file it carries.

``assemble``
    Selects the tracked files of each record set at the revision, drops the
    patterns the config omits (with the stated reason), rewrites home
    directory prefixes, per-account scratch prefixes and the private terms
    supplied at run time, and writes the result. Archives are opened, their
    members rewritten and the archive repacked with fixed member metadata; an
    archive no rule touches keeps its bytes. Text is rewritten freely; a
    binary file (an observation database) is rewritten at constant length so
    its internal offsets stay valid. An Org subtree tagged ``noexport`` is
    dropped, as an Org export drops it. ``MANIFEST.json`` is computed last,
    from the rewritten files. Digests recorded inside the records are left as the
    run wrote them: they refer to the files of the run tree. For every file
    and archive member the rewrite changed, ``MANIFEST.scrub.json`` gives the
    digest before and after, and lists the recorded digests that refer to a
    changed file.

``check``
    Verifies the payload against its manifest, then searches every file
    name, every file and every member of every archive (nested archives and
    single compressed files included) for the same prefixes and private
    terms. The report names the rule and the place, never the matched text.

``verify``
    Compares a payload directory with its manifest: every listed file present
    with its size and SHA-256, and no file the manifest does not list.

The private terms (account names, host names) are not committed. The config
names an environment variable holding the path of a file with one term per
line, ``term`` or ``term => replacement``; ``#`` starts a comment.
"""
from __future__ import annotations

import argparse
import bz2
import gzip
import hashlib
import io
from itertools import chain
import json
import lzma
import os
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import zipfile
from pathlib import Path

FORMAT_VERSION = 1
MANIFEST = "MANIFEST.json"
SCRUB_RECORD = "MANIFEST.scrub.json"
CARD = "README.md"
DEFAULT_REPLACEMENT = "REDACTED"
DIGEST = re.compile(rb"(?<![0-9a-f])[0-9a-f]{64}(?![0-9a-f])")
ARCHIVE_SUFFIXES = (".tar.gz", ".tgz", ".tar.xz", ".tar.bz2", ".tar")
RECORDED_IN_EXAMPLES = 5
ORG_HEADING = re.compile(r"^(\*+) ")
ORG_NOEXPORT = re.compile(r":(?:[\w@#%]+:)*noexport:(?:[\w@#%]+:)*\s*$")
NOEXPORT_RULE = "Org subtree tagged noexport"


SCRUB_STATEMENT = (
    "Home directory prefixes, per-account scratch prefixes and the account and host names of "
    "the machines that ran the calculations are rewritten in every file and archive member.")
DIGEST_STATEMENT = (
    "Digests recorded inside the records are unchanged and refer to the files of the run tree.")


class PayloadError(RuntimeError):
    """A condition under which no payload may be written or accepted."""


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def write_json(path: Path, value) -> None:
    path.write_text(json.dumps(value, indent=1, sort_keys=True) + "\n")


# --- path patterns ----------------------------------------------------------

def _translate(pattern: str) -> re.Pattern:
    """A shell pattern as a full-path regular expression.

    ``**/`` spans any number of directories, ``**`` anything, ``*`` and ``?``
    stay inside one path component.
    """
    out, i = [], 0
    while i < len(pattern):
        if pattern.startswith("**/", i):
            out.append("(?:.*/)?")
            i += 3
        elif pattern.startswith("**", i):
            out.append(".*")
            i += 2
        elif pattern[i] == "*":
            out.append("[^/]*")
            i += 1
        elif pattern[i] == "?":
            out.append("[^/]")
            i += 1
        else:
            out.append(re.escape(pattern[i]))
            i += 1
    return re.compile("".join(out) + r"\Z")


class PathRule:
    """A path, a directory or a shell pattern, relative to a root."""

    def __init__(self, pattern: str):
        self.pattern = pattern.rstrip("/")
        self.glob = any(ch in pattern for ch in "*?")
        self.regex = _translate(self.pattern) if self.glob else None

    def matches(self, path: str) -> bool:
        if self.glob:
            return bool(self.regex.match(path))
        return path == self.pattern or path.startswith(self.pattern + "/")


# --- the rewrite ------------------------------------------------------------

def load_terms(spec: dict, environ=None) -> list[tuple[str, str]]:
    """The private terms of this run, longest first.

    The config names the environment variable; the variable names the file.
    A config that names a variable makes it mandatory, so a payload cannot be
    assembled or checked with the term list forgotten.
    """
    environ = os.environ if environ is None else environ
    variable = (spec.get("scrub") or {}).get("terms_env")
    if not variable:
        return []
    location = environ.get(variable)
    if not location:
        raise PayloadError(
            f"{variable} is not set: it must name the file of private terms "
            "(account and host names), one per line, 'term' or 'term => replacement'")
    path = Path(location).expanduser()
    if not path.is_file():
        raise PayloadError(f"{variable} names a file that does not exist")
    terms = {}
    for line in path.read_text().splitlines():
        line = line.split("#", 1)[0].strip()
        if not line:
            continue
        term, _, replacement = line.partition("=>")
        term = term.strip()
        if term:
            terms[term] = replacement.strip() or DEFAULT_REPLACEMENT
    return sorted(terms.items(), key=lambda item: (-len(item[0]), item[0]))


def strip_noexport(text: str) -> tuple[str, int]:
    """Org text without the subtrees whose heading carries the noexport tag."""
    kept, level, dropped = [], None, 0
    for line in text.splitlines(keepends=True):
        heading = ORG_HEADING.match(line)
        if heading:
            depth = len(heading.group(1))
            if level is not None and depth <= level:
                level = None
            if level is None and ORG_NOEXPORT.search(line):
                level, dropped = depth, dropped + 1
        if level is None:
            kept.append(line)
    return "".join(kept), dropped


class Scrubber:
    """Rewrites private prefixes and terms in text and in binary data."""

    def __init__(self, spec: dict, terms: list[tuple[str, str]]):
        self.rules = []
        for rule in (spec.get("scrub") or {}).get("patterns", []):
            self.rules.append(dict(
                name=rule["name"],
                text=re.compile(rule["regex"]),
                binary=re.compile(rule["regex"].encode()),
                replace=rule["replace"],
                pad=rule.get("pad", "_")))
        for term, replacement in terms:
            self.rules.append(dict(
                name="private term",
                text=re.compile(re.escape(term), re.IGNORECASE),
                binary=re.compile(re.escape(term.encode()), re.IGNORECASE),
                replace=replacement.replace("\\", "\\\\"),
                pad="_"))
        self.counts = {}
        self.private_terms = len(terms)
        self.org_noexport = bool((spec.get("scrub") or {}).get("org_noexport"))

    def _count(self, name: str, number: int) -> None:
        if number:
            self.counts[name] = self.counts.get(name, 0) + number

    def text(self, value: str, count: bool = True) -> tuple[str, int]:
        total = 0
        for rule in self.rules:
            value, number = rule["text"].subn(
                lambda match, rule=rule: match.expand(rule["replace"]), value)
            if count:
                self._count(rule["name"], number)
            total += number
        return value, total

    def label(self, value: str) -> str:
        """A unit name as it may be written into the payload's own records."""
        return self.text(value, count=False)[0]

    def binary(self, data: bytes) -> tuple[bytes, int]:
        """Rewrite at constant length: the replacement is padded to the match,
        and a match shorter than its replacement becomes padding alone."""
        total = 0
        for rule in self.rules:
            pad = rule["pad"].encode()

            def fit(match, rule=rule, pad=pad):
                wanted = match.expand(rule["replace"].encode())
                room = len(match.group())
                if len(wanted) > room:
                    return pad * room
                return wanted + pad * (room - len(wanted))

            data, number = rule["binary"].subn(fit, data)
            self._count(rule["name"], number)
            total += number
        return data, total

    def data(self, data: bytes, name: str = "") -> tuple[bytes, int]:
        if b"\0" not in data:
            try:
                text = data.decode("utf-8")
            except UnicodeDecodeError:
                pass
            else:
                dropped = 0
                if self.org_noexport and name.endswith(".org"):
                    text, dropped = strip_noexport(text)
                    self._count(NOEXPORT_RULE, dropped)
                text, number = self.text(text)
                number += dropped
                return (text.encode("utf-8"), number) if number else (data, 0)
        return self.binary(data)

    def find(self, data: bytes) -> dict[str, int]:
        """Matches per rule name in data, for the check."""
        found = {}
        for rule in self.rules:
            number = sum(1 for _ in rule["binary"].finditer(data))
            if number:
                found[rule["name"]] = found.get(rule["name"], 0) + number
        return found


# --- archives ---------------------------------------------------------------

def is_archive_name(name: str) -> bool:
    return name.endswith(ARCHIVE_SUFFIXES)


def _compression(data: bytes) -> str:
    if data[:2] == b"\x1f\x8b":
        return "gz"
    if data[:6] == b"\xfd7zXZ\x00":
        return "xz"
    if data[:3] == b"BZh":
        return "bz2"
    return ""


def _compress(raw: bytes, kind: str) -> bytes:
    if kind == "gz":
        buffer = io.BytesIO()
        with gzip.GzipFile(filename="", mode="wb", fileobj=buffer, mtime=0) as stream:
            stream.write(raw)
        return buffer.getvalue()
    if kind == "xz":
        return lzma.compress(raw)
    if kind == "bz2":
        return bz2.compress(raw)
    return raw


class Assembly:
    """State shared by the files of one payload: rewrite, omissions, digests."""

    def __init__(self, scrubber: Scrubber, omit: list[dict]):
        self.scrubber = scrubber
        self.omit = [dict(rule=PathRule(item["pattern"]), pattern=item["pattern"],
                          reason=item["reason"], files=0, members=0) for item in omit]
        self.changed = []     # units the rewrite changed
        self.originals = {}   # digest before the rewrite -> (unit, digest after)
        self.recorded = {}    # digest found in content -> [count, [units]]

    def omitted(self, name: str, member: bool) -> bool:
        for item in self.omit:
            if item["rule"].matches(name):
                item["members" if member else "files"] += 1
                return True
        return False

    def note_digests(self, unit: str, data: bytes) -> None:
        for match in set(DIGEST.findall(data)):
            entry = self.recorded.setdefault(match.decode(), [0, []])
            entry[0] += 1
            if len(entry[1]) < RECORDED_IN_EXAMPLES:
                entry[1].append(self.scrubber.label(unit))

    def note_change(self, unit: str, before: bytes, after: bytes, replacements: int) -> None:
        record = dict(unit=self.scrubber.label(unit), original_sha256=sha256(before),
                      sha256=sha256(after), replacements=replacements)
        self.changed.append(record)
        self.originals[record["original_sha256"]] = (record["unit"], record["sha256"])

    def content(self, unit: str, data: bytes) -> tuple[bytes, dict]:
        """One file or archive member, rewritten; nested archives are opened."""
        if is_archive_name(unit.rsplit("!", 1)[-1]):
            return self.archive(unit, data)
        after, replacements = self.scrubber.data(data, unit)
        self.note_digests(unit, after)
        if after != data:
            self.note_change(unit, data, after, replacements)
        return after, dict(replacements=replacements)

    def archive(self, unit: str, data: bytes) -> tuple[bytes, dict]:
        try:
            source = tarfile.open(fileobj=io.BytesIO(data), mode="r:*")
        except tarfile.TarError as error:
            raise PayloadError(f"{unit} is named as an archive and cannot be read: {error}")
        members, changed, dropped, replacements = [], 0, 0, 0
        with source:
            for member in source:
                if self.omitted(member.name, member=True):
                    dropped += 1
                    continue
                info = tarfile.TarInfo(member.name)
                info.mode, info.mtime, info.type = member.mode, member.mtime, member.type
                info.uid, info.gid, info.uname, info.gname = member.uid, member.gid, "", ""
                info.name, renamed = self.scrubber.text(member.name)
                body, before = b"", b""
                if member.isfile():
                    before = source.extractfile(member).read()
                    body, stats = self.content(f"{unit}!{member.name}", before)
                    replacements += stats["replacements"]
                elif member.issym() or member.islnk():
                    info.linkname, relinked = self.scrubber.text(member.linkname)
                    renamed += relinked
                elif not member.isdir():
                    raise PayloadError(f"{unit} holds a special member: {member.name}")
                replacements += renamed
                if renamed or body != before or member.uname or member.gname or member.pax_headers:
                    changed += 1
                info.size = len(body)
                members.append((info, body))
        stats = dict(replacements=replacements, members=len(members),
                     members_changed=changed, members_omitted=dropped)
        if not changed and not dropped:
            return data, stats
        raw = io.BytesIO()
        with tarfile.open(fileobj=raw, mode="w", format=tarfile.PAX_FORMAT) as target:
            for info, body in members:
                target.addfile(info, io.BytesIO(body))
        after = _compress(raw.getvalue(), _compression(data))
        self.note_change(unit, data, after, replacements)
        return after, stats


# --- reading one revision ---------------------------------------------------

def _git(repo: Path, *arguments: str, **options) -> bytes:
    return subprocess.run(["git", "-C", str(repo), *arguments], check=True,
                          stdout=subprocess.PIPE, **options).stdout


def resolve_revision(repo: Path, revision: str) -> str:
    try:
        return _git(repo, "rev-parse", "--verify", f"{revision}^{{commit}}",
                    stderr=subprocess.PIPE).decode().strip()
    except subprocess.CalledProcessError as error:
        raise PayloadError(f"no revision {revision}: {error.stderr.decode().strip()}")


def tracked(repo: Path, revision: str) -> dict[str, tuple[str, str]]:
    """path -> (mode, blob) of every tracked file at the revision."""
    listing = _git(repo, "ls-tree", "-r", "-z", "--full-tree", revision).decode()
    files = {}
    for entry in filter(None, listing.split("\0")):
        header, path = entry.split("\t", 1)
        mode, kind, blob = header.split()
        if kind == "blob":
            files[path] = (mode, blob)
    return files


def read_blobs(repo: Path, blobs: list[str]):
    """Yield the content of each blob, in order."""
    with tempfile.TemporaryFile() as names:
        names.write("".join(blob + "\n" for blob in blobs).encode())
        names.seek(0)
        process = subprocess.Popen(["git", "-C", str(repo), "cat-file", "--batch"],
                                   stdin=names, stdout=subprocess.PIPE)
        try:
            for blob in blobs:
                header = process.stdout.readline().split()
                if len(header) != 3 or header[0].decode() != blob:
                    raise PayloadError(f"git cat-file did not return {blob}")
                size = int(header[2])
                data = process.stdout.read(size)
                process.stdout.read(1)
                yield data
        finally:
            process.stdout.close()
            process.wait()


def select(files: dict, spec: dict) -> dict[str, str]:
    """payload path -> set name, for every tracked file a set names."""
    chosen = {}
    for name, record in spec["sets"].items():
        excluded = [PathRule(pattern) for pattern in record.get("exclude", [])]
        for pattern in record["paths"]:
            rule = PathRule(pattern)
            matched = [path for path in files if rule.matches(path)
                       and not any(skip.matches(path) for skip in excluded)]
            if not matched:
                raise PayloadError(f"set {name}: {pattern} matches no tracked file at the revision")
            for path in matched:
                chosen.setdefault(path, name)
    return chosen


# --- assemble ---------------------------------------------------------------

def _is_payload(directory: Path) -> bool:
    """Whether this workflow wrote the directory.

    Either record identifies it: the workflow manager removes the manifest,
    its declared output, before it runs the assembly again.
    """
    for name in (MANIFEST, SCRUB_RECORD):
        try:
            if json.loads((directory / name).read_text())["format_version"] == FORMAT_VERSION:
                return True
        except (OSError, ValueError, KeyError, TypeError):
            pass
    return False


def _staging(out: Path) -> Path:
    """An empty directory beside out, to be moved onto it when complete.

    out itself may be absent, empty or a previous payload; anything else is
    left alone and refused. A failed assembly leaves out as it was.
    """
    if out.exists():
        if not out.is_dir():
            raise PayloadError(f"{out} exists and is not a directory")
        if any(out.iterdir()) and not _is_payload(out):
            raise PayloadError(f"{out} is not empty and is not a payload of this workflow")
    stage = out.with_name(out.name + ".partial")
    if stage.exists():
        shutil.rmtree(stage)
    stage.mkdir(parents=True)
    return stage


def _publish(stage: Path, out: Path) -> None:
    if out.exists():
        shutil.rmtree(out)
    stage.rename(out)


def _write(out: Path, name: str, data: bytes, mode: str = "100644") -> None:
    target = out / name
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_bytes(data)
    target.chmod(0o755 if mode == "100755" else 0o644)


def _external_inputs(spec: dict, repo: Path, listing: bytes, environ) -> tuple[Path, dict, list]:
    """The data root, the files to carry and the files named but not carried."""
    record = spec["external_inputs"]
    root = environ.get(record.get("root_env", "")) or record["root"]
    root = Path(os.path.expandvars(root)).expanduser()
    if not root.is_absolute():
        root = repo / root
    named = [dict(rule=PathRule(item["pattern"]), **item)
             for item in record.get("named_not_carried", [])]
    carried, referenced = {}, []
    for name, digest in sorted(json.loads(listing).items()):
        reason = next((item for item in named if item["rule"].matches(name)), None)
        if reason:
            referenced.append(dict(name=name, sha256=digest, pattern=reason["pattern"]))
        else:
            carried[name] = digest
    return root, carried, referenced


def assemble(spec: dict, repo: Path, out: Path, revision: str | None = None,
             environ=None) -> dict:
    environ = os.environ if environ is None else environ
    repo = repo.resolve()
    terms = load_terms(spec, environ)
    revision = resolve_revision(repo, revision or spec.get("revision", "HEAD"))
    reference = spec.get("revision")
    if reference and resolve_revision(repo, reference) != revision:
        raise PayloadError("configured source reference differs from the requested revision")
    if _git(repo, "status", "--porcelain", "--untracked-files=no").strip():
        raise PayloadError("tracked files differ from the last commit: the payload states one "
                           "workflow revision, so commit or restore them first")
    if resolve_revision(repo, "HEAD") != revision:
        raise PayloadError("the revision is not the checked-out commit: the rules that run are "
                           "the working tree's, so the payload would state another workflow")
    files = tracked(repo, revision)
    chosen = select(files, spec)
    assembly = Assembly(Scrubber(spec, terms), spec.get("omit", []))
    for path in list(chosen):
        if assembly.omitted(path, member=False):
            del chosen[path]
    if spec.get("license") not in chosen:
        raise PayloadError(f"the license file {spec.get('license')} is not in any set")

    stage = _staging(out)
    entries = {}

    def carry(path: str, set_name: str, data: bytes, mode: str = "100644") -> None:
        name, renamed = assembly.scrubber.text(path)
        if name in entries or name in (MANIFEST, SCRUB_RECORD, CARD):
            raise PayloadError(f"two payload files are named {name}")
        after, stats = assembly.content(path, data)
        _write(stage, name, after, mode)
        entry = dict(bytes=len(after), sha256=sha256(after), set=set_name)
        if after != data or renamed:
            entry.update(original_sha256=sha256(data), original_bytes=len(data),
                         replacements=stats["replacements"] + renamed)
        if "members" in stats:
            entry["archive"] = {key: stats[key] for key in
                                ("members", "members_changed", "members_omitted")}
        entries[name] = entry

    paths = sorted(chosen)
    for path, data in zip(paths, read_blobs(repo, [files[path][1] for path in paths])):
        carry(path, chosen[path], data, files[path][0])

    referenced = []
    if spec.get("external_inputs"):
        record = spec["external_inputs"]
        if record["list"] not in files:
            raise PayloadError(f"the input list {record['list']} is not tracked at the revision")
        listing = next(read_blobs(repo, [files[record["list"]][1]]))
        root, carried, referenced = _external_inputs(spec, repo, listing, environ)
        for name, digest in carried.items():
            source = root / name
            if not source.is_file():
                raise PayloadError(
                    f"external input {name} is missing under the data root "
                    f"({record.get('root_env') or 'root'}); the payload carries every "
                    "listed input that is not named as not carried")
            data = source.read_bytes()
            if sha256(data) != digest:
                raise PayloadError(f"external input {name} differs from {record['list']}")
            carry(f"{record['dest']}/{name}", record["set"], data)

    recorded = []
    for digest, (unit, after) in sorted(assembly.originals.items()):
        if digest in assembly.recorded:
            count, examples = assembly.recorded[digest]
            recorded.append(dict(sha256=digest, refers_to=unit, shipped_sha256=after,
                                 recorded_in_count=count, recorded_in=examples))
    scrub_record = dict(
        format_version=FORMAT_VERSION,
        note="Every file and archive member the path rewrite changed, with its SHA-256 before "
             "(original_sha256, the file of the run tree or of the repository revision) and "
             "after (sha256, the file carried here). A member is written archive!member. "
             "recorded_digests lists each digest found inside the payload that equals an "
             "original_sha256: the record that states it refers to the unrewritten file.",
        changed=sorted(assembly.changed, key=lambda item: item["unit"]),
        recorded_digests=recorded)
    scrub_bytes = (json.dumps(scrub_record, indent=1, sort_keys=True) + "\n").encode()
    _write(stage, SCRUB_RECORD, scrub_bytes)
    entries[SCRUB_RECORD] = dict(bytes=len(scrub_bytes), sha256=sha256(scrub_bytes), set="package")

    sets = {}
    for name, record in spec["sets"].items():
        members = [entry for entry in entries.values() if entry["set"] == name]
        sets[name] = dict(title=record["title"], files=len(members),
                          bytes=sum(entry["bytes"] for entry in members))
    unplaced = sorted({entry["set"] for entry in entries.values()} - set(sets) - {"package"})
    if unplaced:
        raise PayloadError(f"files are assigned to sets the config does not define: {unplaced}")
    workflow = dict(repository=spec.get("repository"), revision=revision, tree_clean=True)
    if reference:
        workflow["reference"] = reference
    manifest = dict(
        format_version=FORMAT_VERSION,
        name=spec["name"],
        release=str(spec["release"]),
        purpose="Workflow, inputs, calculation records and the tables derived from them; "
                "no manuscript, correspondence or rendered figure",
        workflow=workflow,
        software=spec.get("software", []),
        sets=sets,
        scrub=dict(
            applied_before_manifest=True,
            statement=SCRUB_STATEMENT + " Sizes and SHA-256 values in this manifest are those "
                      "of the rewritten files.",
            digests=DIGEST_STATEMENT + " original_sha256 here and in " + SCRUB_RECORD + " ties "
                    "a recorded digest to the rewritten file that is carried.",
            replacements=dict(sorted(assembly.scrubber.counts.items())),
            private_terms_supplied=assembly.scrubber.private_terms,
            files_changed=sum(1 for entry in entries.values() if "original_sha256" in entry),
            units_changed=len(assembly.changed),
            recorded_digests_of_changed_units=len(recorded),
            record=SCRUB_RECORD),
        omitted=[dict(pattern=item["pattern"], reason=item["reason"], files=item["files"],
                      archive_members=item["members"]) for item in assembly.omit],
        named_not_carried=dict(
            reasons={item["pattern"]: item["reason"] for item in
                     (spec.get("external_inputs") or {}).get("named_not_carried", [])},
            files=referenced),
        files=entries)
    card = render_card(spec, manifest).encode()
    _write(stage, CARD, card)
    entries[CARD] = dict(bytes=len(card), sha256=sha256(card), set="package")
    manifest["sets"]["package"] = dict(
        title="Dataset card and rewrite record",
        files=sum(1 for entry in entries.values() if entry["set"] == "package"),
        bytes=sum(entry["bytes"] for entry in entries.values() if entry["set"] == "package"))
    write_json(stage / MANIFEST, manifest)
    _publish(stage, out)
    return manifest


# --- the dataset card -------------------------------------------------------

def _size(number: int) -> str:
    for unit in ("B", "kB", "MB", "GB"):
        if number < 1000 or unit == "GB":
            return f"{number:.0f} {unit}" if unit == "B" else f"{number:.1f} {unit}"
        number /= 1000
    return str(number)


def render_card(spec: dict, manifest: dict) -> str:
    """The dataset card: contents, layout, rewrite, software and reproduction."""
    card = spec.get("card", {})
    scrub = manifest["scrub"]
    lines = ["---"]
    for key, value in (card.get("metadata") or {}).items():
        if isinstance(value, list):
            lines.append(f"{key}:")
            lines.extend(f"- {item}" for item in value)
        else:
            lines.append(f"{key}: {value}")
    lines += ["---", "", f"# {card.get('title', spec['name'])}", ""]
    if card.get("summary"):
        lines += [card["summary"].strip(), ""]
    lines += ["## Contents", "",
              "| Set | Contents | Files | Size |", "|-----|----------|-------|------|"]
    for name, record in manifest["sets"].items():
        lines.append(f"| `{name}` | {record['title']} | {record['files']} | {_size(record['bytes'])} |")
    lines += ["",
              f"The tree has the layout of the workflow repository at revision "
              f"`{manifest['workflow']['revision']}`: a file sits at the path it has there, and "
              f"the external inputs sit under `{(spec.get('external_inputs') or {}).get('dest', 'data')}/`. "
              f"`{MANIFEST}` lists every file with its set, size and SHA-256; "
              f"`{SCRUB_RECORD}` records the path rewrite.", ""]
    for name, record in spec["sets"].items():
        lines += [f"### {record['title']}", ""]
        if record.get("description"):
            lines += [record["description"].strip(), ""]
        lines += [f"- `{pattern}`" for pattern in record["paths"]]
        lines.append("")
    lines += ["## Paths and host names", "",
              f"{SCRUB_STATEMENT} Sizes and SHA-256 values in `{MANIFEST}` are those of the "
              f"rewritten files. {DIGEST_STATEMENT} `original_sha256` in `{MANIFEST}` and in "
              f"`{SCRUB_RECORD}` ties a recorded digest to the rewritten file that is carried.",
              "", "| Rewrite | Replacements |", "|---------|--------------|"]
    lines += [f"| {name} | {count} |" for name, count in scrub["replacements"].items()]
    lines += ["",
              f"The rewrite changed {scrub['units_changed']} files and archive members; "
              f"{scrub['recorded_digests_of_changed_units']} digests recorded inside the "
              f"records refer to one of them. An archive with a changed member is repacked "
              f"with the member order, modes and times of the original and so has a new "
              f"SHA-256; `{SCRUB_RECORD}` gives both.", ""]
    lines += ["## Not carried", ""]
    files = manifest["named_not_carried"]["files"]
    for pattern, reason in manifest["named_not_carried"]["reasons"].items():
        count = sum(1 for item in files if item["pattern"] == pattern)
        lines.append(f"- `{pattern}` (files: {count}, named with their SHA-256 in "
                     f"`{MANIFEST}`): {reason.strip()}")
    for item in manifest["omitted"]:
        lines.append(f"- `{item['pattern']}` (files: {item['files']}, archive members: "
                     f"{item['archive_members']}): {item['reason'].strip()}")
    lines.append("")
    if manifest["software"]:
        lines += ["## Software", "", "| Component | Version | Revision or source |",
                  "|-----------|---------|--------------------|"]
        lines += [f"| {item['name']} | {item.get('version', '')} | {item.get('revision', '')} |"
                  for item in manifest["software"]]
        lines.append("")
    for heading in ("reproduce", "verify", "licenses"):
        if card.get(heading):
            lines += [f"## {heading.capitalize()}", "", card[heading].strip(), ""]
    return "\n".join(lines)


# --- verify and check -------------------------------------------------------

def verify(payload: Path) -> dict:
    """The payload against its manifest; raises on any difference."""
    manifest = json.loads((payload / MANIFEST).read_text())
    present = {str(path.relative_to(payload)) for path in payload.rglob("*")
               if path.is_file() or path.is_symlink()}
    listed = set(manifest["files"]) | {MANIFEST}
    problems = [f"not in the manifest: {name}" for name in sorted(present - listed)]
    problems += [f"missing: {name}" for name in sorted(listed - present)]
    for name, entry in sorted(manifest["files"].items()):
        path = payload / name
        if name in present and (path.is_symlink() or path.stat().st_size != entry["bytes"]
                                or file_sha256(path) != entry["sha256"]):
            problems.append(f"differs from the manifest: {name}")
    if problems:
        raise PayloadError("payload and manifest disagree:\n" + "\n".join(problems[:50]))
    return dict(files=len(manifest["files"]), manifest_sha256=file_sha256(payload / MANIFEST),
                bytes=sum(entry["bytes"] for entry in manifest["files"].values()))


def _expand(data: bytes):
    """(suffix, content) for what a file contains, if it is a container."""
    kind = _compression(data)
    try:
        if kind == "gz":
            data = gzip.decompress(data)
        elif kind == "xz":
            data = lzma.decompress(data)
        elif kind == "bz2":
            data = bz2.decompress(data)
    except (OSError, EOFError, lzma.LZMAError):
        return
    try:
        with tarfile.open(fileobj=io.BytesIO(data), mode="r:") as archive:
            yield "!(archive metadata)", b""
            for member in archive:
                metadata = (member.name, member.linkname, member.uname, member.gname,
                            *member.pax_headers.values())
                yield f"!{member.name}", "\n".join(metadata).encode()
                if member.isfile():
                    yield f"!{member.name}", archive.extractfile(member).read()
            return
    except tarfile.TarError:
        pass
    if data[:4] == b"PK\x03\x04":
        try:
            with zipfile.ZipFile(io.BytesIO(data)) as archive:
                yield "!(archive metadata)", archive.comment
                for member in archive.infolist():
                    yield f"!{member.filename}", (member.filename.encode() + b"\n" +
                                                 member.comment + member.extra)
                    yield f"!{member.filename}", archive.read(member)
            return
        except zipfile.BadZipFile as error:
            raise PayloadError("cannot inspect ZIP member contents") from error
    if kind:
        yield "!(decompressed)", data


def check(spec: dict, payload: Path, environ=None) -> dict:
    """Search the whole payload, archives included, for what the rewrite removes."""
    scrubber = Scrubber(spec, load_terms(spec, environ))
    report = verify(payload)
    findings, searched = [], 0

    def search(unit: str, data: bytes, depth: int = 0) -> None:
        nonlocal searched
        searched += 1
        if depth < 8:
            expanded = iter(_expand(data))
            first = next(expanded, None)
            if first is not None:
                for suffix, content in chain((first,), expanded):
                    search(unit + suffix, content, depth + 1)
                return
        for rule, count in scrubber.find(data).items():
            findings.append(dict(unit=unit, rule=rule, matches=count))

    for path in sorted(payload.rglob("*")):
        name = str(path.relative_to(payload))
        for rule, count in scrubber.find(name.encode()).items():
            findings.append(dict(unit=name, rule=rule + " in a file name", matches=count))
        if path.is_file():
            search(name, path.read_bytes())
    report.update(units_searched=searched, patterns=len(scrubber.rules),
                  private_terms_supplied=scrubber.private_terms,
                  findings=findings, clean=not findings)
    return report


# --- command line -----------------------------------------------------------

def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    build = commands.add_parser("assemble")
    build.add_argument("--spec", type=Path, required=True)
    build.add_argument("--repo", type=Path, required=True)
    build.add_argument("--out", type=Path, required=True)
    build.add_argument("--revision")
    search = commands.add_parser("check")
    search.add_argument("--spec", type=Path, required=True)
    search.add_argument("--payload", type=Path, required=True)
    search.add_argument("--report", type=Path, required=True)
    compare = commands.add_parser("verify")
    compare.add_argument("payload", type=Path)
    arguments = parser.parse_args(argv)
    try:
        if arguments.command == "assemble":
            manifest = assemble(json.loads(arguments.spec.read_text()), arguments.repo,
                                arguments.out, arguments.revision)
            scrub = manifest["scrub"]
            print(f"{len(manifest['files'])} files at revision {manifest['workflow']['revision']}; "
                  f"{scrub['units_changed']} files and members rewritten, "
                  f"{scrub['recorded_digests_of_changed_units']} recorded digests refer to them")
        elif arguments.command == "check":
            report = check(json.loads(arguments.spec.read_text()), arguments.payload)
            write_json(arguments.report, report)
            print(f"{report['units_searched']} files and members searched, "
                  f"{len(report['findings'])} findings")
            if not report["clean"]:
                for finding in report["findings"][:20]:
                    print(f"{finding['rule']}: {finding['unit']} ({finding['matches']})")
                return 1
        else:
            report = verify(arguments.payload)
            print(f"{report['files']} files match the manifest")
    except PayloadError as error:
        print(f"error: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
