"""Transport and storage for public database responses."""

from datetime import datetime, timezone
from email.utils import parsedate_to_datetime
from http.client import IncompleteRead, RemoteDisconnected
import os
from pathlib import Path
import shutil
from ssl import SSLCertVerificationError
from tempfile import NamedTemporaryFile
from time import sleep
from urllib.error import HTTPError, URLError
from urllib.parse import urlsplit
from urllib.request import Request, urlopen


RETRY_STATUS = frozenset({429, 500, 502, 503, 504})


def retry_delay(header: str | None, attempt: int) -> float:
    if header:
        try:
            return max(0, min(30, int(header)))
        except ValueError:
            try:
                due = parsedate_to_datetime(header)
                return max(0, min(30, (due - datetime.now(timezone.utc)).total_seconds()))
            except (ValueError, TypeError, OverflowError):
                pass
    return 2 ** attempt


def fetch_public(url: str, *, destination: Path | None = None, data: bytes | None = None,
                 accept: str = "application/json", timeout: int = 40):
    requested = urlsplit(url)
    if requested.scheme != "https" or not requested.hostname:
        raise ValueError("Public database requests require HTTPS.")
    headers = {"User-Agent": "MetalProteome/0.2", "Accept": accept}
    if data is not None:
        headers["Content-Type"] = "text/plain"
    request = Request(url, data=data, headers=headers)
    for attempt in range(3):
        retry_after = None
        try:
            with urlopen(request, timeout=timeout) as response:
                origin = urlsplit(response.geturl())
                if origin.scheme != "https" or origin.netloc != requested.netloc:
                    raise ValueError("Unexpected redirect from the public database.")
                if destination is not None:
                    with destination.open("wb") as output:
                        shutil.copyfileobj(response, output)
                        if response.length not in (None, 0):
                            raise IncompleteRead(b"", response.length)
                    return b"", response.headers
                return response.read(), response.headers
        except HTTPError as error:
            if error.code not in RETRY_STATUS or attempt == 2:
                raise
            retry_after = error.headers.get("Retry-After")
            error.close()
        except (URLError, TimeoutError, IncompleteRead, RemoteDisconnected) as error:
            if isinstance(getattr(error, "reason", None), SSLCertVerificationError) or attempt == 2:
                raise OSError(f"Public database request failed for {requested.hostname}: {error}") from error
        sleep(retry_delay(retry_after, attempt))


def cache_root() -> Path:
    configured = os.environ.get("METALPROTEOME_CACHE_DIR")
    return Path(configured) if configured else Path(".local-tools") / "metalproteome-cache"


def publish_cache(path: Path, write):
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=path.parent, prefix=".download-", delete=False) as handle:
        temporary = Path(handle.name)
    try:
        write(temporary)
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)
