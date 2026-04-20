"""
Generic download utilities with retry, progress tracking, and checksum verification.
"""

from __future__ import annotations

import hashlib
import logging
import os
import time
from pathlib import Path
from typing import Optional

import requests

logger = logging.getLogger(__name__)


class DownloadError(Exception):
    pass


def _compute_md5(path: Path, chunk_size: int = 1 << 20) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(chunk_size), b""):
            h.update(chunk)
    return h.hexdigest()


def download_file(
    url: str,
    dest: Path,
    *,
    retries: int = 5,
    initial_delay: float = 2.0,
    chunk_size: int = 1 << 20,
    expected_md5: Optional[str] = None,
    skip_existing: bool = True,
    headers: dict | None = None,
    session: requests.Session | None = None,
) -> Path:
    """
    Download a file to *dest* with exponential-backoff retry.

    Parameters
    ----------
    url:            Source URL.
    dest:           Destination path (parent directories created automatically).
    retries:        Max number of attempts.
    initial_delay:  Seconds before first retry; doubles each attempt.
    chunk_size:     Streaming chunk size in bytes.
    expected_md5:   If provided, verify the downloaded file's MD5.
    skip_existing:  If True and dest exists (and passes checksum), skip download.
    headers:        Optional HTTP headers (e.g. auth tokens).
    session:        Reuse an existing requests.Session.
    """
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)

    if skip_existing and dest.exists():
        if expected_md5:
            if _compute_md5(dest) == expected_md5:
                logger.debug("Already downloaded and verified: %s", dest.name)
                return dest
            logger.warning("Checksum mismatch on cached file, re-downloading: %s", dest.name)
            dest.unlink()
        else:
            logger.debug("Already downloaded (no checksum): %s", dest.name)
            return dest

    requester = session or requests
    delay = initial_delay
    last_exc: Exception | None = None

    for attempt in range(1, retries + 1):
        tmp = dest.with_suffix(dest.suffix + ".tmp")
        try:
            with requester.get(url, stream=True, timeout=300,
                               headers=headers or {}) as resp:
                resp.raise_for_status()
                total = int(resp.headers.get("content-length", 0))
                downloaded = 0
                with open(tmp, "wb") as fh:
                    for chunk in resp.iter_content(chunk_size=chunk_size):
                        fh.write(chunk)
                        downloaded += len(chunk)
                        if total and downloaded % (100 << 20) < chunk_size:
                            logger.debug(
                                "  %s  %.1f%%  (%d / %d MB)",
                                dest.name,
                                downloaded / total * 100,
                                downloaded >> 20,
                                total >> 20,
                            )

            # Verify MD5 if requested
            if expected_md5:
                actual = _compute_md5(tmp)
                if actual != expected_md5:
                    raise DownloadError(
                        f"MD5 mismatch for {dest.name}: "
                        f"expected {expected_md5}, got {actual}"
                    )

            tmp.rename(dest)
            logger.info("Downloaded %s → %s", url.rsplit("/", 1)[-1], dest)
            return dest

        except (requests.RequestException, DownloadError) as exc:
            last_exc = exc
            if tmp.exists():
                tmp.unlink()
            if attempt == retries:
                break
            logger.warning(
                "Attempt %d/%d failed for %s: %s – retrying in %.0fs",
                attempt, retries, dest.name, exc, delay,
            )
            time.sleep(delay)
            delay *= 2

    raise DownloadError(
        f"All {retries} download attempts failed for {url}"
    ) from last_exc


def download_batch(
    url_dest_pairs: list[tuple[str, Path]],
    *,
    retries: int = 5,
    skip_existing: bool = True,
    pause: float = 0.5,
) -> dict[str, Path | Exception]:
    """
    Download a list of (url, dest) pairs sequentially, returning a result map.
    Failed downloads are stored as Exception instances in the returned dict.
    """
    results: dict[str, Path | Exception] = {}
    session = requests.Session()

    for url, dest in url_dest_pairs:
        try:
            results[url] = download_file(
                url, dest,
                retries=retries,
                skip_existing=skip_existing,
                session=session,
            )
        except Exception as exc:
            logger.error("Failed to download %s: %s", url, exc)
            results[url] = exc
        time.sleep(pause)

    session.close()
    return results


def http_head(url: str, retries: int = 3) -> dict[str, str]:
    """Return response headers for *url* without downloading the body."""
    delay = 1.0
    for attempt in range(retries):
        try:
            resp = requests.head(url, timeout=30, allow_redirects=True)
            resp.raise_for_status()
            return dict(resp.headers)
        except requests.RequestException as exc:
            if attempt == retries - 1:
                raise
            time.sleep(delay)
            delay *= 2
    return {}


def get_content_length(url: str) -> int:
    """Return content-length in bytes (0 if unknown)."""
    try:
        headers = http_head(url)
        return int(headers.get("Content-Length", 0))
    except Exception:
        return 0
