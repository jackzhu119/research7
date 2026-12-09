"""Build and verify two neutral symbol bitmaps and two diotic PCM cues. No EEG."""
import argparse
import hashlib
import io
import json
import math
from pathlib import Path
import struct
import wave


SYMBOLS = (
    ((-12, -16), (-12, 16), (12, -16), (12, 16)),
    ((0, -20), (0, 20), (-20, 0), (20, 0)),
)
SIDE = 81
FS = 48000


def symbol(centres):
    pix = bytes(
        192 if any((x - cx) ** 2 + (y - cy) ** 2 <= 4 ** 2 for cx, cy in centres) else 32
        for y in range(-40, 41)
        for x in range(-40, 41)
    )
    assert all(pix[r * SIDE:(r + 1) * SIDE] == pix[r * SIDE:(r + 1) * SIDE][::-1]
               for r in range(SIDE))
    assert pix == pix[::-1]
    return f"P5\n{SIDE} {SIDE}\n255\n".encode("ascii") + pix


def tone(freq):
    n = FS // 5
    ramp = FS // 100
    amp = [
        math.sin(2 * math.pi * freq * i / FS)
        * (1 - math.cos(math.pi * min(1, i / ramp, (n - i - 1) / ramp))) / 2
        for i in range(n)
    ]
    rms = math.sqrt(math.fsum(v * v for v in amp) / n)
    samples = [round(32767 * 0.15 * v / rms) for v in amp]
    assert max(map(abs, samples)) < 32767
    out = io.BytesIO()
    with wave.open(out, "wb") as w:
        w.setparams((2, 2, FS, n, "NONE", "not compressed"))
        w.writeframes(b"".join(struct.pack("<hh", v, v) for v in samples))
    return out.getvalue()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, help="Optional new directory for immutable assets and their hashes")
    args = parser.parse_args()
    assets = {f"symbol_{i}.pgm": symbol(centres) for i, centres in enumerate(SYMBOLS)}
    assets.update({f"sound_{i}.wav": tone(hz) for i, hz in enumerate((440, 660))})
    assert assets["symbol_0.pgm"].count(bytes([192])) == assets["symbol_1.pgm"].count(bytes([192])) == 196
    levels = []
    for i in (0, 1):
        with wave.open(io.BytesIO(assets[f"sound_{i}.wav"]), "rb") as w:
            assert (w.getnchannels(), w.getsampwidth(), w.getframerate(), w.getnframes()) == (2, 2, FS, FS // 5)
            pairs = list(struct.iter_unpack("<hh", w.readframes(w.getnframes())))
            assert all(a == b for a, b in pairs)
            levels.append(math.sqrt(math.fsum(a * a for a, _ in pairs) / len(pairs)) / 32767)
    assert abs(levels[0] - levels[1]) < 1e-5
    checksums = {name: hashlib.sha256(asset).hexdigest() for name, asset in assets.items()}
    manifest = {"sha256": checksums, "digital_rms_fraction_fs": levels, "foreground_pixels_per_symbol": 196}
    contents = json.dumps(manifest, indent=2) + "\n"
    if args.out:
        args.out.mkdir(parents=False, exist_ok=False)
        for name, asset in assets.items():
            (args.out / name).write_bytes(asset)
        (args.out / "manifest.json").write_text(contents, encoding="utf-8")
    print(contents, end="")


if __name__ == "__main__":
    main()
