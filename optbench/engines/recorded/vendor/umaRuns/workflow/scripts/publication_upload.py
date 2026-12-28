#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Stage a checked publication payload in a private dataset repository.

The repository is ``<account>/<dataset>``, where the account is the one the
access token belongs to, as the hub reports it. The token is read from the
environment variable ``HF_TOKEN`` and is neither printed nor stored.

The upload happens only when all of these hold:

- the check report is clean and was made for this payload (it states the
  SHA-256 of the payload's ``MANIFEST.json``);
- the payload directory still matches its manifest, with no file the
  manifest does not list;
- the repository does not exist, in which case it is created private, or it
  exists and the hub reports it private. A repository the hub reports as
  public, or without a visibility, is refused and nothing is sent.

The repository then holds exactly the payload: files of an earlier payload
that this one does not carry are removed in the same commit. The record
states the repository, its visibility as the hub reports it after the upload,
and the revision the upload created. This script never changes a
repository's visibility.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import publication_payload as payload_tools  # noqa: E402

TOKEN_VARIABLE = "HF_TOKEN"
REPO_TYPE = "dataset"
HUB_FILES = {".gitattributes"}


class UploadRefused(RuntimeError):
    """A condition under which nothing may be sent."""


def gate(payload: Path, check_report: Path) -> dict:
    """The verified payload summary, or a refusal."""
    report = json.loads(check_report.read_text())
    if report.get("clean") is not True or report.get("findings"):
        raise UploadRefused("the check report lists findings: the payload is not sent")
    try:
        summary = payload_tools.verify(payload)
    except payload_tools.PayloadError as error:
        raise UploadRefused(str(error))
    if summary["manifest_sha256"] != report.get("manifest_sha256"):
        raise UploadRefused("the check report was made for another payload")
    return summary


def private_repository(api, repo_id: str, not_found) -> bool:
    """Make sure repo_id exists and is private; True when it was created."""
    try:
        info = api.repo_info(repo_id, repo_type=REPO_TYPE)
    except not_found:
        api.create_repo(repo_id, repo_type=REPO_TYPE, private=True, exist_ok=False)
        info, created = api.repo_info(repo_id, repo_type=REPO_TYPE), True
    else:
        created = False
    if getattr(info, "private", None) is not True:
        raise UploadRefused(f"{repo_id} is not reported private by the hub: nothing is sent")
    return created


def upload(api, not_found, payload: Path, check_report: Path, dataset: str) -> dict:
    if "/" in dataset:
        raise UploadRefused("the dataset name carries no account: the account is the token's")
    summary = gate(payload, check_report)
    manifest = json.loads((payload / payload_tools.MANIFEST).read_text())
    account = api.whoami()["name"]
    repo_id = f"{account}/{dataset}"
    created = private_repository(api, repo_id, not_found)
    message = (f"{manifest['name']} {manifest['release']} at workflow revision "
               f"{manifest['workflow']['revision'][:12]}")
    commit = api.upload_folder(folder_path=str(payload), repo_id=repo_id, repo_type=REPO_TYPE,
                               commit_message=message, delete_patterns=["*"])
    info = api.repo_info(repo_id, repo_type=REPO_TYPE)
    if getattr(info, "private", None) is not True:
        raise UploadRefused(f"{repo_id} is not reported private after the upload")
    remote = set(api.list_repo_files(repo_id, repo_type=REPO_TYPE, revision=info.sha)) - HUB_FILES
    local = set(manifest["files"]) | {payload_tools.MANIFEST}
    return dict(
        repository=repo_id, repository_type=REPO_TYPE, created=created,
        private=info.private, revision=info.sha,
        commit=getattr(commit, "oid", None),
        files=summary["files"] + 1, bytes=summary["bytes"],
        manifest_sha256=summary["manifest_sha256"],
        workflow_revision=manifest["workflow"]["revision"],
        remote_files_match_manifest=remote == local,
        remote_only=sorted(remote - local), local_only=sorted(local - remote))


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--payload", type=Path, required=True)
    parser.add_argument("--check", type=Path, required=True)
    parser.add_argument("--dataset", required=True)
    parser.add_argument("--record", type=Path, required=True)
    arguments = parser.parse_args(argv)
    token = os.environ.get(TOKEN_VARIABLE)
    if not token:
        print(f"error: {TOKEN_VARIABLE} is not set", file=sys.stderr)
        return 2
    from huggingface_hub import HfApi
    try:
        from huggingface_hub.errors import RepositoryNotFoundError
    except ImportError:
        from huggingface_hub.utils import RepositoryNotFoundError
    try:
        record = upload(HfApi(token=token), RepositoryNotFoundError, arguments.payload,
                        arguments.check, arguments.dataset)
    except UploadRefused as error:
        print(f"refused: {error}", file=sys.stderr)
        return 3
    payload_tools.write_json(arguments.record, record)
    print(f"{record['repository']}: private={record['private']} revision={record['revision']} "
          f"files={record['files']} match={record['remote_files_match_manifest']}")
    return 0 if record["remote_files_match_manifest"] else 4


if __name__ == "__main__":
    sys.exit(main())
