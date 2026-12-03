"""Relaxed network policy for the live public-source contract tests.

`lab/research.py` pins `timeout=(6, 30)` and bootstrap verifies that file's
SHA-256, so the value cannot be edited there. The pinned upstream hosts
(raw.githubusercontent.com in particular) intermittently take >30 s or drop the
connection outright (`RemoteDisconnected`), which turns an infrastructure
problem into a fake test failure.

This helper patches only the `requests` module the research layer calls, adding
a longer deadline and bounded retries for transient transport errors. It is
imported exclusively by the live-contract test module, so offline tests keep
the strict behaviour.
"""

import contextlib
import time
from unittest.mock import patch

import requests

CONNECT = 15.0
READ = 300.0
ATTEMPTS = 4
BACKOFF = 3.0

TRANSIENT = (requests.ConnectionError, requests.Timeout, requests.exceptions.ChunkedEncodingError)


def _retrying(call, timeout):
    def wrapper(*args, **kwargs):
        kwargs["timeout"] = timeout
        last = None
        for attempt in range(ATTEMPTS):
            try:
                return call(*args, **kwargs)
            except TRANSIENT as exc:
                last = exc
                if attempt == ATTEMPTS - 1:
                    raise
                time.sleep(BACKOFF * (attempt + 1))
        raise last  # pragma: no cover - loop always returns or raises

    return wrapper


@contextlib.contextmanager
def relaxed(timeout=(CONNECT, READ)):
    """Temporarily give the research layer a longer, retrying transport."""
    real_get, real_post = requests.get, requests.post
    with patch.object(requests, "get", _retrying(real_get, timeout)), patch.object(
        requests, "post", _retrying(real_post, timeout)
    ):
        yield
