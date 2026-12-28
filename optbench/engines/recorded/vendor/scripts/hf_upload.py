"""Upload a file or a folder to a private HuggingFace dataset of GPRidge records.

Usage:
  HF_HUB_DISABLE_XET=1 uvx --from huggingface_hub python scripts/hf_upload.py \
      [--dataset rgoswami/gpridge-repro-1.1.1] SOURCE PATH_IN_DATASET MESSAGE

Name resolution is restricted to IPv4: on a host whose IPv6 route to the
hub does not answer, the client waits on the connection without a timeout.
"""
from __future__ import annotations

import argparse
import os
import socket

_resolve = socket.getaddrinfo
socket.getaddrinfo = lambda host, port, family=0, *rest, **kw: _resolve(host, port, socket.AF_INET, *rest, **kw)

DEFAULT_DATASET = os.environ.get("HF_DATASET", "rgoswami/gpridge-repro-1.1.1")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dataset", default=DEFAULT_DATASET, help="Target HF dataset repo id")
    parser.add_argument("--create", action="store_true", help="Create private dataset if absent")
    parser.add_argument("source", help="Local file or folder to upload")
    parser.add_argument("target", help="Destination path inside the HF dataset")
    parser.add_argument("message", help="Commit message on HuggingFace")
    args = parser.parse_args()

    from huggingface_hub import HfApi

    api = HfApi()
    if args.create:
        api.create_repo(repo_id=args.dataset, repo_type="dataset", private=True, exist_ok=True)
    common = {
        "path_in_repo": args.target,
        "repo_id": args.dataset,
        "repo_type": "dataset",
        "commit_message": args.message,
    }
    if os.path.isdir(args.source):
        print(api.upload_folder(folder_path=args.source, **common))
    else:
        print(api.upload_file(path_or_fileobj=args.source, **common))


if __name__ == "__main__":
    main()
