"""Cross-check hashes and file identities in a ZIP without extracting files.

Use only with trusted archives. The independent pass needs Info-ZIP and
GNU coreutils. Both passes must agree on every regular member.
"""
import hashlib
from pathlib import Path, PurePosixPath
from subprocess import PIPE, Popen, check_output
from zipfile import ZipFile


def digest(data):
    return hashlib.sha256(data).hexdigest()


def index_members(path):
    rows = {}
    with ZipFile(path) as archive:
        infos = archive.infolist()
        if len({i.filename for i in infos}) != len(infos):
            raise ValueError("duplicate member names")
        if sum(i.file_size for i in infos) > 512 * 1024**2:
            raise ValueError("size limit")
        for item in infos:
            name = item.filename
            p = PurePosixPath(name)
            if p.is_absolute() or ".." in p.parts or any(x in name for x in "\n\r\\*?[]"):
                raise ValueError("unsupported member path")
            if item.is_dir():
                continue
            if str(p) != name or name.startswith("-") or not name.isascii():
                raise ValueError("unsupported member name")
            h = hashlib.sha256()
            size = 0
            with archive.open(item) as f:
                for block in iter(lambda: f.read(65536), b""):
                    size += len(block)
                    h.update(block)
            if size != item.file_size:
                raise ValueError("size mismatch")
            rows[name] = (size, h.hexdigest())
    return rows


def independent_hashes(path, primary):
    """Check regular members with two external programs and no shell."""
    path = str(Path(path).resolve())
    names = check_output(["/usr/bin/unzip", "-Z1", path]).decode("ascii").splitlines()
    names = [n for n in names if not n.endswith("/")]
    if sorted(names) != sorted(primary):
        raise ValueError("inventory discrepancy")
    hashes = {}
    for name in names:
        with Popen(["/usr/bin/unzip", "-p", path, name], stdout=PIPE) as source:
            line = check_output(["/usr/bin/sha256sum"], stdin=source.stdout)
            if source.wait() != 0:
                raise ValueError("failed to read member")
        hashes[name] = line.split()[0].decode("ascii")
    if hashes != {k: v[1] for k, v in primary.items()}:
        raise ValueError("hash discrepancy")
    return hashes


def identity(rows, target, expected):
    """Keep content, path suffix and basename evidence separate."""
    base = PurePosixPath(target).name
    same = sorted(k for k, (_, h) in rows.items() if h == expected)
    named = sorted(k for k in rows if PurePosixPath(k).name == base)
    full = [k for k in named if k == target or k.endswith("/" + target)]
    return dict(content=same, suffix=full, named=named,
                matching_suffix=sorted(set(same).intersection(full)),
                conflicting_suffix=sorted(set(full).difference(same)))


def self_check():
    old, new = digest(b"ab"), digest(b"ba")
    rows = {"tree/p/a": (2, old), "tree/q/a": (2, new), "alias": (2, old)}
    ok = identity(rows, "p/a", old)
    bad = identity(rows, "q/a", old)
    missing = identity(rows, "p/b", new)
    assert ok["content"] == ["alias", "tree/p/a"]
    assert ok["matching_suffix"] == ["tree/p/a"] and len(ok["named"]) == 2
    assert bad["conflicting_suffix"] == ["tree/q/a"] and not bad["matching_suffix"]
    assert not missing["named"] and not missing["matching_suffix"]
    return True
