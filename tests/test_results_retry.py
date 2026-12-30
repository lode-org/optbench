"""Retry the original pinned URL after a request limit."""

from email.message import Message
from io import BytesIO
from urllib.error import HTTPError

import pytest

from optbench import results_store as store


@pytest.mark.parametrize(
    "status, headers, expected",
    [
        (429, {"RateLimit": '"resolvers";r=0;t=153'}, 154.0),
        (429, {"RateLimit": '"api";r=0;t=54', "Retry-After": "77"}, 77.0),
        (503, {"Retry-After": "Thu, 01 Jan 1970 00:01:00 GMT"}, 60.0),
        (429, {"Retry-After": "broken", "RateLimit": '"api";r=0;t=13'}, 14.0),
        (429, {"RateLimit": '"api";r=0;t=-1'}, 1.0),
        (502, {"RateLimit": '"api";r=3;t=95'}, 1.0),
    ],
)
def test_fetch_observes_the_reset_before_retry(monkeypatch, status, headers, expected):
    response = Message()
    for key, value in headers.items():
        response[key] = value
    body = BytesIO()
    calls = []
    waits = []
    url = "https://example.org/results/row.dat"

    class Opener:
        def open(self, request, timeout):
            calls.append(request.full_url)
            if len(calls) == 1:
                raise HTTPError(url, status, "try later", response, body)
            return b"row"

    def pause(seconds):
        assert body.closed
        waits.append(seconds)

    monkeypatch.setattr(store.time, "time", lambda: 0)
    monkeypatch.setattr(store.time, "sleep", pause)
    assert store._open(Opener(), url, "row") == b"row"
    assert calls == [url, url]
    assert waits == [expected]


def test_fetch_stops_after_the_last_attempt(monkeypatch):
    calls = []
    waits = []

    class Opener:
        def open(self, request, timeout):
            calls.append(request.full_url)
            raise HTTPError(request.full_url, 429, "retry", Message(), BytesIO())

    monkeypatch.setattr(store.time, "sleep", waits.append)
    with pytest.raises(store.FetchError, match="row failed with HTTP 429"):
        store._open(Opener(), "https://example.org/results/row.dat", "row")
    assert len(calls) == 4
    assert waits == [1.0, 2.0, 4.0]
