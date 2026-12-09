import binascii
import hashlib
import json
import urllib.request
import zlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT=Path(__file__).resolve().parent


def fetch(plan,row):
    name,lo,hi,crc,size=row
    uri=plan["archive_url"]+f"?research7_kemar_span={lo}-{hi}"
    headers={"Range":f"bytes={lo}-{hi}","Accept-Encoding":"identity"}
    request=urllib.request.Request(uri,headers=headers)
    with urllib.request.urlopen(request,timeout=35) as result:
        assert result.status==206
        assert result.headers["Content-Range"]==f"bytes {lo}-{hi}/{plan['archive_size']}"
        payload=result.read(hi-lo+2)
    assert len(payload)==hi-lo+1
    raw=zlib.decompress(payload,-zlib.MAX_WBITS)
    assert len(raw)==size and f"{binascii.crc32(raw):08x}"==crc
    p=ROOT/"members"/(name+".mat")
    p.write_bytes(raw)
    return {"key":name,"source_crc32":crc,"uncompressed_bytes":size,"sha256":hashlib.sha256(raw).hexdigest()}


def acquire(plan):
    (ROOT/"members").mkdir(exist_ok=False)
    with ThreadPoolExecutor(max_workers=4) as e:
        return list(e.map(lambda r:fetch(plan,r),plan["compressed_members"]))
