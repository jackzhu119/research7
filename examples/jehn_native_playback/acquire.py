import hashlib
import json
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def stream(plan, file, output, start=None, end=None):
    uri=plan["archive_base"]+file+"/content"
    headers={"Accept-Encoding":"identity"}
    is_slice=start is not None
    if is_slice:
        headers["Range"]=f"bytes={start}-{end}"
        uri+=f"?r7_source_span={start}-{end}"
        length=end-start+1
    else:
        length=plan["raw_size"]
    request=urllib.request.Request(uri,headers=headers)
    meta=output.with_suffix(".part")
    md5=hashlib.md5()
    with urllib.request.urlopen(request,timeout=35) as response, meta.open("xb") as target:
        if is_slice:
            assert response.status==206 and response.headers["Content-Range"]==f"bytes {start}-{end}/{plan['stimuli_size']}"
        else:
            assert response.status==200
        remaining=length
        while remaining:
            part=response.read(min(remaining,1048576))
            if not part:
                raise OSError("Archive source ended inside frozen byte range")
            target.write(part)
            md5.update(part)
            remaining-=len(part)
        assert not response.read(1)
    if not is_slice:
        assert md5.hexdigest()==plan["raw_md5"]
    meta.replace(output)


if __name__=="__main__":
    import concurrent.futures
    p=json.loads((ROOT/"Protocol.json").read_text())
    tasks=[("raw_nh.zip",ROOT/"Raw.zip",None,None),
           ("stimuli.zip",ROOT/"Stimuli.partspan",*p["stimuli_download_span"])]
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        for result in (pool.submit(stream,p,*task) for task in tasks):
            print(result.result(),flush=True)
