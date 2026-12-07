"""Minimal real-double MAT v5 readers for timing data, with column one withheld."""

from pathlib import Path
import struct
import zlib

import numpy as np

from zip_range_mat_schema import small_element

READ_VALUES = {"prompt_times", "prompt_start_time_marker", "running_time", "fs"}
SCALAR_TYPES = {1:"b",2:"B",3:"h",4:"H",5:"i",6:"I",7:"f",9:"d",12:"q",13:"Q"}


def real_double_region(payload, index):
    kind, size = struct.unpack_from("<II", payload, index)
    start = index+8
    if kind!=9 or start+size>len(payload):
        raise ValueError("Not a complete ordinary real-double tag")
    return start, size


def timing_payload(path):
    retained={}
    with path.open("rb") as f:
        prefix=f.read(128)
        if not prefix.startswith(b"MATLAB 5.0 MAT-file") or prefix[-2:]!=b"IM":
            raise ValueError("Unsupported MAT header")
        while f.tell()<path.stat().st_size:
            tag=f.read(8)
            kind,length=struct.unpack("<II",tag)
            end=f.tell()+length
            short=f.read(min(8192,length))
            if kind==15:
                decoded=zlib.decompressobj().decompress(short,8192)
                if struct.unpack_from("<I",decoded)[0]!=14:
                    raise ValueError("Unsupported compressed field")
                block=decoded[8:]
            elif kind==14:
                block=short
            else:
                raise ValueError("Unsupported top-level kind")
            _,flags,i=small_element(block,0)
            _,dims,i=small_element(block,i)
            _,name,i=small_element(block,i)
            field=name.decode("utf-8").casefold()
            if field not in READ_VALUES:
                f.seek(end)
                continue
            attributes=struct.unpack_from("<I",flags)[0]
            matlab_class=attributes&0xff
            if field in retained or len(dims)!=8 or attributes&0x0a00 or matlab_class not in range(6,16):
                raise ValueError("Alias or unsupported MATLAB layout")
            rows,cols=struct.unpack("<ii",dims)
            if field=="prompt_times":
                offset,count=real_double_region(block,i)
                if count!=8*rows*cols or matlab_class!=6:
                    raise ValueError("Bad MATLAB real-double timing shape")
                if rows<3 or cols!=5:
                    raise ValueError("Unexpected timing shape")
                # Do not unpack or emit payload[offset:offset + 8*rows].
                cols2to4=block[offset+8*rows:offset+32*rows]
                amplifier_subset=block[offset+32*rows:offset+32*rows+24]
                retained[field]={
                    "by_array":np.frombuffer(cols2to4,dtype="<f8").reshape((rows,3),order="F"),
                    "by_scalar":[[struct.unpack_from("<d",cols2to4,8*(j*rows+i))[0]
                                  for j in range(3)] for i in range(rows)],
                    "amplifier_first_three":np.frombuffer(amplifier_subset,dtype="<f8"),
                    "amplifier_scalar_read":struct.unpack("<ddd",amplifier_subset),
                    "rows":rows,"withheld_label_column_numeric_bytes":8*rows,
                }
            else:
                if (rows,cols)!=(1,1):
                    raise ValueError("Expected scalar timing variable")
                storage,raw,_=small_element(block,i)
                if storage not in SCALAR_TYPES:
                    raise ValueError("Unsupported scalar storage")
                retained[field]=float(struct.unpack("<"+SCALAR_TYPES[storage],raw)[0])
            f.seek(end)
    if set(retained)!=READ_VALUES:
        raise ValueError("Missing timing fields")
    clock=retained["prompt_times"]
    np.testing.assert_equal(clock["by_array"],np.asarray(clock["by_scalar"]))
    np.testing.assert_equal(clock["amplifier_first_three"],clock["amplifier_scalar_read"])
    return retained
