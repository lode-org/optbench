"""Verify an OptBench checkout or a pinned source archive before execution."""

import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import tarfile

from stage_native_source import archive_provenance, verify


def verify_source(root, revision, archive=None, archive_sha256=None):
    root = Path(root).resolve(strict=True)
    if not isinstance(revision, str) or not re.fullmatch(r"[0-9a-f]{40}", revision):
        raise ValueError("OptBench revision must be a full commit identity")
    if archive is None:
        if archive_sha256 is not None:
            raise ValueError("OptBench archive SHA256 requires an archive path")
        found = subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=root, text=True).strip()
        if found != revision:
            raise ValueError(f"OptBench revision {found} does not match profile {revision}")
        return {"source_revision": found, "source_root": str(root)}
    if not isinstance(archive_sha256, str) or not re.fullmatch(r"[0-9a-f]{64}", archive_sha256):
        raise ValueError("OptBench archive requires its complete SHA256")
    archive = Path(archive).resolve(strict=True)
    with archive.open("rb") as stream:
        found_hash = hashlib.file_digest(stream, "sha256").hexdigest()
    if found_hash != archive_sha256:
        raise ValueError("OptBench archive SHA256 differs from the profile")
    with tarfile.open(archive, "r:gz") as bundle:
        try:
            manifest = bundle.getmember("source-provenance.json")
        except KeyError as error:
            raise ValueError("OptBench archive requires its own source-provenance.json") from error
        if not manifest.isfile():
            raise ValueError("OptBench source provenance must be an archived regular file")
        with bundle.extractfile(manifest) as stream:
            declared = json.load(stream).get("source_revision")
        if declared != revision:
            raise ValueError("OptBench archive revision does not match the profile")
        archived = {str(Path(member.name)) for member in bundle.getmembers()}
    provenance = archive_provenance(archive)
    if provenance.get("source_revision") != revision:
        raise ValueError("OptBench archive revision does not match the profile")
    if verify(archive, root) == 0:
        raise ValueError("OptBench source archive contains no files")
    # uv and pytest own these generated directories; all campaign source and
    # scientific input files must belong to the checked archive.
    for directory, directories, files in os.walk(root, followlinks=False):
        relative = Path(directory).relative_to(root)
        directories[:] = [name for name in directories
                          if not (relative == Path(".") and name in {".venv", ".pytest_cache"})]
        for name in files + [name for name in directories if (Path(directory) / name).is_symlink()]:
            path = relative / name
            if str(path) not in archived:
                raise ValueError(f"unexpected OptBench source member: {path}")
    return {"source_revision": provenance["source_revision"], "source_root": str(root),
            "source_archive": str(archive), "archive_sha256": found_hash}
