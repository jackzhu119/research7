"""Range-read immutable ZIP members and compare MATLAB v5 metadata parsers."""

from hashlib import sha256
from pathlib import Path
import re
import struct
import urllib.request
import zlib

import numpy as np
from scipy.io import loadmat, whosmat


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def central_entries(data):
    """Decode central metadata including ZIP64 local-header offsets."""
    i=0
    rows=[]
    while i<len(data):
        v=struct.unpack_from("<4s6H3I5H2I",data,i)
        if v[0]!=b"PK\x01\x02":
            raise ValueError("Invalid central signature")
        n,e,c=v[10:13]
        name=data[i+46:i+46+n].decode("utf-8")
        extras=data[i+46+n:i+46+n+e]
        size,compressed,offset=v[9],v[8],v[16]
        frozen=[size,compressed,offset]
        j=0
        while j+4<=len(extras):
            kind,l=struct.unpack_from("<HH",extras,j)
            if kind==1:
                ext=extras[j+4:j+4+l]
                p=0
                for k,value in enumerate(frozen):
                    if value==0xffffffff:
                        frozen[k]=struct.unpack_from("<Q",ext,p)[0]
                        p+=8
            j+=4+l
        size,compressed,offset=frozen
        rows.append({"path":name,"offset":offset,"compressed":compressed,"bytes":size,
                     "flags":v[3],"method":v[4],"crc32":f"{v[7]:08x}"})
        i+=46+n+e+c
    return rows


def request_range(url,start,stop,total,timeout):
    request=urllib.request.Request(url,headers={"Range":f"bytes={start}-{stop}",
                      "Accept-Encoding":"identity","User-Agent":"Research7-native-schema-audit/1"})
    response=urllib.request.urlopen(request,timeout=timeout)
    wanted=f"bytes {start}-{stop}/{total}"
    if response.status!=206 or response.headers.get("Content-Range")!=wanted:
        response.close()
        raise ValueError("Provider did not return the exact bounded range")
    return response


def small_range(url,start,stop,total,timeout):
    with request_range(url,start,stop,total,timeout) as r:
        out=r.read(stop-start+2)
    if len(out)!=stop-start+1:
        raise ValueError("Header byte count mismatch")
    return out


def materialize_member(spec,member,destination):
    """Check header identity, CRC and length while streaming a single native member."""
    url,total,timeout=spec["archive_url"],spec["archive_size"],spec["per_request_timeout_seconds"]
    offset=member["offset"]
    h=small_range(url,offset,offset+29,total,timeout)
    sig,version,flags,method,tm,dt,crc,comp,raw,name_n,extra=struct.unpack("<4s5H3I2H",h)
    assert sig==b"PK\x03\x04" and flags==member["flags"] and method==member["method"]==8
    assert flags&1==0
    name=small_range(url,offset+30,offset+29+name_n,total,timeout)
    assert name.decode("utf-8")==member["path"]
    start=offset+30+name_n+extra
    stop=start+member["compressed"]-1
    n=0
    wire=0
    check=0
    raw_sha=sha256()
    inflater=zlib.decompressobj(-15)
    with request_range(url,start,stop,total,timeout) as source, destination.open("wb") as file:
        while wire<member["compressed"]:
            chunk=source.read(min(2**20,member["compressed"]-wire))
            if not chunk:
                raise OSError("Short ranged record")
            wire+=len(chunk)
            value=inflater.decompress(chunk)
            n+=len(value)
            if n>member["bytes"]:
                raise ValueError("Inflated beyond frozen size")
            check=zlib.crc32(value,check)
            raw_sha.update(value)
            file.write(value)
        value=inflater.flush()
        n+=len(value)
        check=zlib.crc32(value,check)
        raw_sha.update(value)
        file.write(value)
    if not inflater.eof or inflater.unused_data or n!=member["bytes"] or f"{check:08x}"!=member["crc32"]:
        raise ValueError("Member CRC, extent or DEFLATE status did not verify")
    return {"sha256":raw_sha.hexdigest(),"bytes":n,"crc32":f"{check:08x}",
            "compressed_bytes":wire}


def small_element(blob,i):
    (tag,)=struct.unpack_from("<I",blob,i)
    if tag>>16:
        return tag&0xffff,blob[i+4:i+4+(tag>>16)],i+8
    size=struct.unpack_from("<I",blob,i+4)[0]
    if i+8+size>len(blob):
        raise ValueError("Insufficient MATLAB metadata prefix")
    return tag,blob[i+8:i+8+size],i+8+((size+7)//8)*8


def parse_v5_headers(path):
    """Independent short-prefix decoder. It never unpacks numerical payloads."""
    result={}
    length=path.stat().st_size
    with path.open("rb") as f:
        magic=f.read(128)
        assert magic.startswith(b"MATLAB 5.0 MAT-file") and magic[-2:]==b"IM"
        while f.tell()<length:
            pre=f.read(8)
            if len(pre)!=8:
                raise ValueError("Truncated MATLAB tag")
            kind,count=struct.unpack("<II",pre)
            end=f.tell()+count
            assert end<=length
            if kind==15:
                q=zlib.decompressobj()
                snippet=q.decompress(f.read(min(count,8192)),8192)
                mtype,unused=struct.unpack_from("<II",snippet)
                if mtype!=14:
                    raise ValueError("Unsupported compressed MATLAB type")
                payload=snippet[8:]
            elif kind==14:
                payload=f.read(min(count,8192))
            else:
                raise ValueError("Unexpected top-level MATLAB type")
            ty,flags,i=small_element(payload,0)
            td,dims,i=small_element(payload,i)
            tn,name,i=small_element(payload,i)
            assert ty==6 and len(flags)>=8 and td==5 and len(dims)%4==0 and tn in (1,2,16)
            decoded=name.decode("utf-8")
            assert decoded not in result
            result[decoded]=list(struct.unpack("<"+"i"*(len(dims)//4),dims))
            f.seek(end)
    return result


def sensors_and_schema(path):
    headers=parse_v5_headers(path)
    scipy_schema={a:{"shape":list(b),"class":c} for a,b,c in whosmat(path)}
    assert headers=={k:v["shape"] for k,v in scipy_schema.items()}
    case_names={}
    for k in headers:
        folded=k.casefold()
        if folded in case_names:
            raise ValueError("Case-insensitive MATLAB variable alias collision")
        case_names[folded]=k
    a=case_names.get("channel_names")
    b=case_names.get("fs")
    clean=loadmat(path,variable_names=[a,b],simplify_cells=True) if a and b else {}
    channels=[]
    if a in clean:
        channels=[str(x).strip() for x in np.asarray(clean[a]).ravel()]
    fs=None
    if b in clean and np.asarray(clean[b]).size==1:
        fs=float(np.asarray(clean[b]).item())
    # A name is only an explicit lead to inspect later, not a hardware proof.
    pattern=re.compile(r"photodiode|photo|trigger|^trig|^ttl|digital|^din|^status|^marker",re.I)
    known_clocks={"prompt_times","prompt_start_time_marker"}
    markers=[k for k in headers if pattern.search(k) and k.casefold() not in known_clocks]
    sensor_names=[k for k in channels if pattern.search(k)]
    dimension=scipy_schema.get(case_names.get("eeg_data"),{}).get("shape")
    return {"schema":scipy_schema,"channel_names":channels,"native_fs":fs,
            "eeg_array_shape":dimension,"channels_match_last_dimension":bool(dimension and dimension[-1]==len(channels)),
            "explicit_named_candidate_variables":markers,"explicit_named_candidate_channels":sensor_names,
            "named_aux_channels":[k for k in channels if re.search(r"aux|analog|adc|ext",k,re.I)],
            "trigger_waveforms_opened":False,"external_clock_certified":False}
