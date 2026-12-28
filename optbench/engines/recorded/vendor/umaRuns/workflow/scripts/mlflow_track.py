"""Attach to the MLflow runs the native binaries write.

gprn and gprd write their run in the MLflow file-store layout (and stream
it to a tracking server when one is given) and leave the run's identity in
``mlflow.run.json`` next to their output. The campaign runner attaches to
that run for the stages the binary does not see: the Hessian validation,
the reference identity, and the cost accounting. Board-level runs are
created the same way, so a board and its cells share one store without
the mlflow package on the compute node.

The file store is the layout ``mlflow ui --backend-store-uri file://STORE``
reads: ``STORE/<experiment_id>/<run_id>/{meta.yaml,params,metrics,tags,
artifacts}``. The experiment id is the FNV-1a hash of the experiment name
modulo 10**15, the same rule the binaries use, so every writer agrees on
it without a registry.
"""
from __future__ import annotations

import json
import math
import os
import re
import secrets
import shutil
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

KEY_ALPHABET = re.compile(r"[^A-Za-z0-9_\-. /]")


def experiment_id(name: str) -> str:
    digest = 0xCBF29CE484222325
    for byte in name.encode():
        digest ^= byte
        digest = (digest * 0x100000001B3) % (1 << 64)
    return str(digest % 10**15)


def sanitize(key: str) -> str:
    return KEY_ALPHABET.sub("_", key) or "_"


def _yaml_quoted(text: str) -> str:
    return "'" + str(text).replace("'", "''") + "'"


def _now_ms() -> int:
    return int(time.time() * 1000)


class TrackingServer:
    """The MLflow REST surface over urllib; every failure is reported once
    and the file store continues."""

    def __init__(self, uri: str, timeout: float = 10.0):
        self.uri = uri.rstrip("/")
        self.timeout = timeout
        self.enabled = True

    def call(self, method: str, path: str, body=None, content_type="application/json"):
        if not self.enabled:
            return None
        data = None
        if body is not None:
            data = body if isinstance(body, bytes) else json.dumps(body).encode()
        request = urllib.request.Request(
            self.uri + path, data=data, method=method,
            headers={"Content-Type": content_type} if data is not None else {},
        )
        try:
            with urllib.request.urlopen(request, timeout=self.timeout) as response:
                payload = response.read()
        except urllib.error.HTTPError as error:
            payload = error.read()
            if error.code != 400:
                self._disable(f"{method} {path}: HTTP {error.code}")
                return None
        except (urllib.error.URLError, OSError) as error:
            self._disable(f"{method} {path}: {error}")
            return None
        try:
            return json.loads(payload or b"{}")
        except json.JSONDecodeError:
            return {}

    def _disable(self, why: str):
        print(f"[mlflow] streaming to {self.uri} disabled: {why}", flush=True)
        self.enabled = False

    def experiment(self, name: str) -> str | None:
        created = self.call("POST", "/api/2.0/mlflow/experiments/create", {"name": name})
        if created and "experiment_id" in created:
            return created["experiment_id"]
        found = self.call(
            "GET",
            "/api/2.0/mlflow/experiments/get-by-name?experiment_name="
            + urllib.parse.quote(name, safe=""),
        )
        return (found or {}).get("experiment", {}).get("experiment_id")


class Run:
    """One run in the file store, optionally mirrored to a tracking server."""

    def __init__(self, store: Path, experiment: str, run_id: str, *,
                 run_name: str = "", server: TrackingServer | None = None,
                 remote_experiment_id: str | None = None, tracking_uri: str = "",
                 experiment_id_override: str | None = None):
        self.store = Path(store)
        self.experiment = experiment
        # The binary's identity names the experiment directory it wrote;
        # a fresh run derives the id from the name by the shared hash.
        self.experiment_id = experiment_id_override or experiment_id(experiment)
        self.run_id = run_id
        self.run_name = run_name
        self.server = server
        self.remote_experiment_id = remote_experiment_id
        self.tracking_uri = tracking_uri
        self.directory = self.store / self.experiment_id / run_id
        for name in ("artifacts", "metrics", "params", "tags"):
            (self.directory / name).mkdir(parents=True, exist_ok=True)
        self._pending = {"metrics": [], "params": [], "tags": []}

    # ---- creation and attachment ------------------------------------
    @classmethod
    def create(cls, store: Path, experiment: str, run_name: str, *,
               tags: dict | None = None, tracking_uri: str = "",
               timeout: float = 10.0, experiment_id_override: str | None = None) -> "Run":
        store = Path(store)
        server = TrackingServer(tracking_uri, timeout) if tracking_uri else None
        start = _now_ms()
        run_id = secrets.token_hex(16)
        remote_experiment = None
        if server:
            remote_experiment = server.experiment(experiment)
            created = server.call("POST", "/api/2.0/mlflow/runs/create", {
                "experiment_id": remote_experiment,
                "start_time": start,
                "run_name": run_name,
                "tags": [{"key": "mlflow.runName", "value": run_name}]
                + [{"key": k, "value": str(v)} for k, v in (tags or {}).items()],
            }) if remote_experiment else None
            if created and "run" in created:
                run_id = created["run"]["info"]["run_id"]
            else:
                server = None
        run = cls(store, experiment, run_id, run_name=run_name, server=server,
                  remote_experiment_id=remote_experiment, tracking_uri=tracking_uri,
                  experiment_id_override=experiment_id_override)
        experiment_dir = run.store / run.experiment_id
        meta = experiment_dir / "meta.yaml"
        if not meta.exists():
            meta.write_text(
                f"artifact_location: {_yaml_quoted('file://' + str(experiment_dir))}\n"
                f"creation_time: {start}\n"
                f"experiment_id: {_yaml_quoted(run.experiment_id)}\n"
                f"last_update_time: {start}\n"
                "lifecycle_stage: active\n"
                f"name: {_yaml_quoted(experiment)}\n"
            )
        run.start_time = start
        run._write_meta(status=1, end_time=None)
        run.set_tag("mlflow.runName", run_name)
        run.set_tag("mlflow.source.type", "LOCAL")
        run.set_tag("mlflow.user", os.environ.get("USER", "unknown"))
        for key, value in (tags or {}).items():
            run.set_tag(key, str(value))
        run.flush()
        return run

    @classmethod
    def attach(cls, identity: Path | dict, *, timeout: float = 10.0) -> "Run":
        """Attach to the run a binary described in its mlflow.run.json."""
        if not isinstance(identity, dict):
            identity = json.loads(Path(identity).read_text())
        run_dir = Path(identity["run_dir"])
        store = Path(identity["store"])
        server = None
        if identity.get("streaming") and identity.get("tracking_uri"):
            server = TrackingServer(identity["tracking_uri"], timeout)
        experiment = _experiment_name(store / identity["experiment_id"])
        run = cls(store, experiment, identity["run_id"], run_name=identity.get("run_name", ""),
                  server=server, remote_experiment_id=identity.get("remote_experiment_id"),
                  tracking_uri=identity.get("tracking_uri", ""),
                  experiment_id_override=identity["experiment_id"])
        if run.directory != run_dir:
            raise ValueError(f"run directory mismatch: {run.directory} vs {run_dir}")
        return run

    def identity(self) -> dict:
        return {
            "store": str(self.store),
            "experiment_id": self.experiment_id,
            "run_id": self.run_id,
            "run_name": self.run_name,
            "run_dir": str(self.directory),
            "tracking_uri": self.tracking_uri,
            "remote_experiment_id": self.remote_experiment_id or "",
            "streaming": bool(self.server and self.server.enabled),
        }

    # ---- logging -----------------------------------------------------
    def log_metric(self, key: str, value, step: int = 0):
        if value is None:
            return
        if isinstance(value, bool):
            value = float(value)
        try:
            value = float(value)
        except (TypeError, ValueError):
            return
        if not math.isfinite(value):
            return
        stamp = _now_ms()
        with (self.directory / "metrics" / sanitize(key)).open("a") as stream:
            stream.write(f"{stamp} {value!r} {step}\n")
        self._pending["metrics"].append(
            {"key": sanitize(key), "value": value, "timestamp": stamp, "step": step})

    def log_metrics(self, prefix: str, mapping: dict, step: int = 0):
        for key, value in mapping.items():
            if isinstance(value, (bool, int, float)):
                self.log_metric(f"{prefix}{key}", value, step)

    def log_param(self, key: str, value):
        text = json.dumps(value) if isinstance(value, (dict, list)) else str(value)
        (self.directory / "params" / sanitize(key)).write_text(text)
        self._pending["params"].append({"key": sanitize(key), "value": text})

    def set_tag(self, key: str, value: str):
        (self.directory / "tags" / sanitize(key)).write_text(str(value))
        self._pending["tags"].append({"key": sanitize(key), "value": str(value)})

    def log_artifact(self, path: Path, name: str | None = None):
        path = Path(path)
        if not path.is_file():
            return
        target = self.directory / "artifacts" / (name or path.name)
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(path, target)
        if self.server and self.remote_experiment_id:
            self.server.call(
                "PUT",
                f"/api/2.0/mlflow-artifacts/artifacts/{self.remote_experiment_id}/"
                f"{self.run_id}/artifacts/{name or path.name}",
                path.read_bytes(), "application/octet-stream")

    def flush(self):
        if not self.server or not any(self._pending.values()):
            return
        self.server.call("POST", "/api/2.0/mlflow/runs/log-batch",
                         {"run_id": self.run_id, **self._pending})
        self._pending = {"metrics": [], "params": [], "tags": []}

    def finish(self, status: str = "FINISHED"):
        self.flush()
        code = {"RUNNING": 1, "FINISHED": 3, "FAILED": 4, "KILLED": 5}[status]
        self._write_meta(status=code, end_time=_now_ms(), keep_start=True)
        if self.server:
            self.server.call("POST", "/api/2.0/mlflow/runs/update",
                             {"run_id": self.run_id, "status": status,
                              "end_time": _now_ms()})

    # ---- file-store meta --------------------------------------------
    def _write_meta(self, *, status: int, end_time, keep_start: bool = False):
        meta = self.directory / "meta.yaml"
        start = getattr(self, "start_time", None)
        if keep_start and meta.exists():
            match = re.search(r"^start_time: (\d+)", meta.read_text(), re.M)
            if match:
                start = int(match.group(1))
        if start is None:
            start = _now_ms()
        meta.write_text(
            f"artifact_uri: {_yaml_quoted('file://' + str(self.directory / 'artifacts'))}\n"
            f"end_time: {end_time if end_time is not None else 'null'}\n"
            "entry_point_name: ''\n"
            f"experiment_id: {_yaml_quoted(self.experiment_id)}\n"
            "lifecycle_stage: active\n"
            f"run_id: {_yaml_quoted(self.run_id)}\n"
            f"run_name: {_yaml_quoted(self.run_name)}\n"
            f"run_uuid: {_yaml_quoted(self.run_id)}\n"
            "source_name: ''\n"
            "source_type: 4\n"
            "source_version: ''\n"
            f"start_time: {start}\n"
            f"status: {status}\n"
            "tags: []\n"
            f"user_id: {_yaml_quoted(os.environ.get('USER', 'unknown'))}\n"
        )


def _experiment_name(experiment_dir: Path) -> str:
    meta = experiment_dir / "meta.yaml"
    if meta.exists():
        match = re.search(r"^name: '(.*)'$", meta.read_text(), re.M)
        if match:
            return match.group(1).replace("''", "'")
    return "Default"


def read_identity(path: Path) -> dict | None:
    path = Path(path)
    if not path.is_file():
        return None
    try:
        return json.loads(path.read_text())
    except json.JSONDecodeError:
        return None
