"""A strict HTTP range reader for a public immutable ZIP."""
from io import RawIOBase
from urllib.request import Request, urlopen
from urllib.error import HTTPError
from threading import Lock
from time import monotonic,sleep
from email.utils import parsedate_to_datetime
from datetime import datetime,timezone

_gate=Lock()
_resume_at=0.0


def open_with_rate_limit(request,timeout):
    global _resume_at
    for attempt in range(6):
        with _gate:
            delay=max(0,_resume_at-monotonic())
            if delay:
                sleep(delay)
        try:
            return urlopen(request,timeout=timeout)
        except HTTPError as error:
            if error.code!=429 or attempt==5:
                raise
            raw=error.headers.get("Retry-After","60")
            try:
                pause=float(raw)
            except ValueError:
                pause=(parsedate_to_datetime(raw)-datetime.now(timezone.utc)).total_seconds()
            with _gate:
                _resume_at=max(_resume_at,monotonic()+max(1,pause)+1)
            error.close()
            


class RangeZip(RawIOBase):
    def __init__(self, url, size, etag):
        self.url, self.size, self.etag = url, size, etag
        self.position = 0

    def seekable(self):
        return True

    def readable(self):
        return True

    def tell(self):
        return self.position

    def seek(self, offset, whence=0):
        bases = {0: 0, 1: self.position, 2: self.size}
        target = bases[whence] + offset
        if target < 0:
            raise OSError("Negative offset")
        self.position = target
        return target

    def read(self, size=-1):
        remaining = max(0, self.size-self.position)
        count = min(size, remaining) if size >= 0 else remaining
        if not count:
            return b""
        if count > 1_000_000:
            raise ValueError("Refusing to read a waveform-sized range")
        end = self.position + count - 1
        span = f"{self.position}-{end}"
        wanted = f"bytes {span}/{self.size}"
        headers = {"Range": f"bytes={span}", "Accept-Encoding": "identity"}
        with open_with_rate_limit(Request(self.url, headers=headers), timeout=25) as response:
            if (response.status != 206 or response.headers.get("Content-Range") != wanted
                    or (self.etag is not None and response.headers.get("ETag", "").strip('"') != self.etag)):
                raise ValueError("Provider did not return the exact pinned byte range")
            data = response.read(count+1)
        if len(data) != count:
            raise ValueError("Range length differs from request")
        self.position = end + 1
        return data
