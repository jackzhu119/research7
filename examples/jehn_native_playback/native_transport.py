import binascii
import hashlib
import io
import json
import re
import warnings
import zipfile
import zlib
from pathlib import Path

import numpy as np
from scipy.io import wavfile
from scipy.signal import correlate, firwin, resample_poly, fftconvolve

ROOT=Path(__file__).resolve().parent


def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for data in iter(lambda:f.read(1<<20),b""):
            h.update(data)
    return h.hexdigest()


def metadata(z, plan):
    header=z.read("raw_nh/301/301.vhdr")
    marks=z.read("raw_nh/301/301.vmrk")
    assert hashlib.sha256(header).hexdigest()==plan["header_sha256"]
    assert hashlib.sha256(marks).hexdigest()==plan["marker_sha256"]
    h=header.decode("latin1")
    assert all(x in h for x in ("SamplingInterval=1000","NumberOfChannels=33",
                     "MULTIPLEXED","IEEE_FLOAT_32","Ch32=Aux1","Ch33=Aux2"))
    ranges=[]
    segments=[]
    for row in marks.decode("utf-8-sig").splitlines():
        if not re.match(r"Mk\d+=",row):
            continue
        row=row.split("=",1)[1].split(",")
        if row[0]=="New Segment":
            segments.append(int(row[2])-1)
        m=re.fullmatch(r"S\s*(\d+)",row[1])
        if row[0]=="Stimulus" and m and int(m[1]) in plan["markers"]:
            code=int(m[1])
            start=int(row[2])-1
            a,b=plan["native_excerpt_samples"]
            ranges.append((code,start,start+a,start+b))
    assert [p[0] for p in ranges]==plan["markers"]
    assert len(segments)>=2 and all(segments[0]<=a<b<=segments[1] for _,_,a,b in ranges)
    return ranges,header,marks


def audio_excerpts(plan):
    with zipfile.ZipFile(ROOT/"Raw.zip") as z:
        ranges,header,marks=metadata(z,plan)
        member=z.getinfo("raw_nh/301/301.eeg")
        assert f"{member.CRC:08x}"==plan["raw_member_crc"]
        config=plan["frame_geometry"]
        columns=config["channels"]
        buf=np.dtype(config["dtype"])
        stride=columns*buf.itemsize
        steps=16384
        result={}
        for code,_,lo,hi in ranges:
            result[code]=np.empty((hi-lo,2),dtype=buf)
        filled={code:0 for code in result}
        cursor=0
        with z.open(member) as stream:
            for data in iter(lambda:stream.read(steps*stride),b""):
                assert len(data)%stride==0
                n=len(data)//stride
                for code,_,lo,hi in ranges:
                    start=max(cursor,lo)
                    end=min(cursor+n,hi)
                    if start<end:
                        # Only the two auxiliary channels are decoded and copied.
                        block=np.ndarray((end-start,2),dtype=buf,buffer=data,
                                 offset=(start-cursor)*stride+config["aux_zero_based"][0]*buf.itemsize,
                                 strides=(stride,buf.itemsize))
                        result[code][start-lo:end-lo]=block
                        filled[code]+=end-start
                cursor+=n
        assert cursor*stride==member.file_size
        assert all(filled[k]==len(v) for k,v in result.items())
    return ranges,result,header,marks,cursor


def read_wav(plan, reader, code):
    a,b,crc=next((a,b,c) for ccode,a,b,c in plan["wav_deflate_members"] if ccode==code)
    reader.seek(a-plan["stimuli_download_span"][0])
    deflate=reader.read(b-a+1)
    assert len(deflate)==b-a+1
    generator=zlib.decompressobj(-zlib.MAX_WBITS)
    payload=generator.decompress(deflate)+generator.flush()
    assert generator.eof and f"{binascii.crc32(payload):08x}"==crc
    with warnings.catch_warnings():
        warnings.simplefilter("ignore",wavfile.WavFileWarning)
        sr,samples=wavfile.read(io.BytesIO(payload))
    assert sr==plan["wav_rate"] and len(samples)>=sr*7
    if samples.ndim==1:
        samples=samples[:,None]
    vals=samples[:sr*7].astype(np.float64)
    if samples.dtype.kind in ("i","u"):
        if samples.dtype.kind=="u":
            vals-=2**(samples.dtype.itemsize*8-1)
        vals/=2**(samples.dtype.itemsize*8-1)
    else:
        assert samples.dtype.kind=="f"
    return vals,{"wav_sha256":hashlib.sha256(payload).hexdigest(),"reference_channels":vals.shape[1],
                 "frames":len(samples),"original_dtype":str(samples.dtype)}


def features(wav, raw, plan):
    rate=plan["frame_geometry"]["rate"]
    assert plan["wav_rate"]%rate==0
    ref=resample_poly(wav,1,plan["wav_rate"]//rate,axis=0,window=("kaiser",5.0))
    kernel=firwin(81,(40,350),pass_zero=False,fs=rate)
    apply=lambda x: np.column_stack([fftconvolve(v,kernel,mode="same") for v in x.T])
    return apply(ref),apply(raw.astype(np.float64))


def estimates(ref,target,lag_low,lag_high,first=None):
    assert len(target)==len(ref)+lag_high-lag_low
    x=ref-ref.mean()
    n=len(x)
    y=target-target.mean()
    energy=np.dot(x,x)
    scores=np.full(lag_high-lag_low+1,np.nan)
    if energy<=0 or not (np.isfinite(x).all() and np.isfinite(y).all()):
        return None,scores
    sums=np.r_[0.,np.cumsum(y)]
    squares=np.r_[0.,np.cumsum(y*y)]
    v=squares[n:]-squares[:-n]-(sums[n:]-sums[:-n])**2/n
    num=correlate(y,x,mode="valid",method="fft")
    np.divide(num,np.sqrt(energy*np.maximum(v,0)),out=scores,where=v>0)
    objective=np.nan_to_num(np.abs(scores),nan=-np.inf)
    if not np.isfinite(objective).any():
        return None,scores
    i=int(np.argmax(objective))
    alt=objective.copy()
    alt[max(0,i-10):i+11]=-np.inf
    j=int(np.argmax(alt))
    row={"peak_lag_ms":lag_low+i,"correlation":float(scores[i]),"affine_gain":float(num[i]/energy),
         "feature_target_rms":float(np.sqrt(np.mean(target[i:i+n]**2))),
         "boundary":i in (0,len(scores)-1),
         "separated_runnerup_absolute":float(alt[j]) if np.isfinite(alt[j]) else None}
    if first is not None:
        active=scores[first-lag_low]
        row["correlation_at_first_span_lag"]=float(active) if np.isfinite(active) else None
        row["second_minus_first_lag_ms"]=lag_low+i-first
    return row,scores


def run(plan):
    geometry,raws,header,marks,frames=audio_excerpts(plan)
    rows=[]
    profiles=[]
    lo,hi=plan["lag_samples"]
    start_relative=plan["native_excerpt_samples"][0]
    exact={}
    with (ROOT/"Stimuli.partspan").open("rb") as reader:
        for code,marker,_,_ in geometry:
            wav,identity=read_wav(plan,reader,code)
            exact[str(code)]=identity
            audio,mon=features(wav,raws[code],plan)
            for wi,w in enumerate(audio.T):
                for mi,m in enumerate(mon.T):
                    paired=[]
                    first=None
                    full=[]
                    for a,b in plan["source_spans_native"]:
                        x=w[a:b]
                        y=m[a+lo-start_relative:b+hi-start_relative]
                        val,profile=estimates(x,y,lo,hi,first)
                        if first is None and not paired and val:
                            first=val["peak_lag_ms"]
                        paired.append(val)
                        full.append([float(p) if np.isfinite(p) else None for p in profile])
                    rows.append({"code":code,"wav_channel":wi+1,"aux_channel":mi+1,"spans":paired})
                    profiles.append({"code":code,"wav_channel":wi+1,"aux_channel":mi+1,"profiles":full})
    return {"source_wav_identities":exact,"native_frames":frames,"planned_trials":len(geometry),
            "pair_rows":rows,"neural_or_behavior_values_decoded":False,"acoustic_receiver_used":False},profiles
