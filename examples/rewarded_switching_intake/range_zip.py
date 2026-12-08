"""A strict HTTP range reader for a public immutable ZIP."""
from io import RawIOBase
from urllib.request import Request, urlopen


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
        with urlopen(Request(self.url, headers=headers), timeout=25) as response:
            if (response.status != 206 or response.headers.get("Content-Range") != wanted
                    or (self.etag is not None and response.headers.get("ETag", "").strip('"') != self.etag)):
                raise ValueError("Provider did not return the exact pinned byte range")
            data = response.read(count+1)
        if len(data) != count:
            raise ValueError("Range length differs from request")
        self.position = end + 1
        return data
