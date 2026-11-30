"""aseg_gdf.py — read an ASEG-GDF2 .dfn/.dat pair into fixed-width columns.

The .dfn is the authority on field order, width and null value; nothing here
guesses from whitespace. A whitespace-split cross-check on a sample of records
is provided (`crosscheck`) because right-aligned fields that happen to fill
their full width leave no separator, and that is exactly the case a
whitespace parse would get wrong and a fixed-width parse would not.

Format grammar handled: [count]{A|F|I|E|D}width[.decimals], e.g. F10.2,
I10, 26F15.5, A4. A `count` prefix expands to that many consecutive fields
sharing a name (gate arrays), which are returned as one 2-D array.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field as _field

import numpy as np

_DEFN = re.compile(r"^DEFN\s+(\d+)?\s*ST=RECD\s*,\s*RT=([A-Za-z]*)\s*;(.*)$")
_FMT = re.compile(r"^(\d*)\s*([AFIEDafied])\s*(\d+)(?:\.(\d+))?$")
_NULL = re.compile(r"\bNULL\s*=\s*(-?[\d.]+(?:[EeDd][-+]?\d+)?)")
_UNIT = re.compile(r"\bUNIT\s*=\s*([^,;]+)")


@dataclass
class Field:
    name: str
    kind: str          # 'A' text, 'F'/'E'/'D' float, 'I' integer
    width: int         # width of ONE element
    count: int         # number of consecutive elements (1 for a scalar)
    start: int         # 0-based byte offset of the first element
    null: float | None = None
    unit: str = ""
    comment: str = ""

    @property
    def stop(self) -> int:
        return self.start + self.width * self.count

    @property
    def is_array(self) -> bool:
        return self.count > 1


@dataclass
class Definition:
    fields: list[Field] = _field(default_factory=list)

    @property
    def record_width(self) -> int:
        return self.fields[-1].stop if self.fields else 0

    def by_name(self, name: str) -> Field:
        for f in self.fields:
            if f.name == name:
                return f
        raise KeyError(name)

    @property
    def names(self) -> list[str]:
        return [f.name for f in self.fields]


def _add_fields(d: "Definition", body: str, offset: int) -> int:
    """Append every field in one DEFN body, returning the new byte offset."""
    for spec in body.split(";"):
        spec = spec.strip()
        if not spec or spec.upper().startswith("END DEFN"):
            continue
        parts = spec.split(":", 2)
        if len(parts) < 2:
            continue
        name, fmt = parts[0].strip(), parts[1].strip()
        rest = parts[2] if len(parts) > 2 else ""
        fm = _FMT.match(fmt)
        if not fm:
            raise ValueError(f"unparsable format {fmt!r} in {spec!r}")
        cnt, kind, width, _dec = fm.groups()
        count = int(cnt) if cnt else 1
        width = int(width)
        nm = _NULL.search(rest)
        um = _UNIT.search(rest)
        d.fields.append(Field(
            name=name, kind=kind.upper(), width=width, count=count,
            start=offset, null=float(nm.group(1)) if nm else None,
            unit=um.group(1).strip() if um else "",
            comment=rest.strip(),
        ))
        offset += width * count
    return offset


def read_dfn(path: str, rt: str = "auto") -> Definition:
    """Parse a .dfn into an ordered field list for one record type.

    ASEG-GDF writes the record type on the first DEFN of a block and leaves
    `RT=` empty on the continuation lines, so an empty RT inherits the last
    non-empty one. Only fields belonging to `rt` are returned.

    Two conventions appear in GA deliveries and both are supported:

      * AUS_10021 (Ord-Keep) names the data record type, `RT=DATA`;
      * AUS_10087 (UDF) leaves it empty throughout, `ST=RECD,RT=;`, with only
        the leading comment line carrying `RT=COMM`.

    `rt="auto"` tries the named type first and falls back to the unnamed one,
    which is what the UDF file needs. Pass an explicit `rt` to override.
    """
    if rt == "auto":
        for cand in ("DATA", ""):
            try:
                return read_dfn(path, cand)
            except ValueError:
                continue
        raise ValueError(f"no usable DEFN record type in {path}")
    if rt == "":
        # the unnamed convention: every DEFN whose RT is explicitly empty
        d = Definition()
        offset = 0
        with open(path, "r", errors="replace") as fh:
            for raw in fh:
                m = _DEFN.match(raw.strip())
                if not m:
                    continue
                _, this_rt, body = m.groups()
                if this_rt:          # a named block (COMM, DATA, ...): skip
                    continue
                offset = _add_fields(d, body, offset)
        if not d.fields:
            raise ValueError(f"no RT= (unnamed) fields found in {path}")
        return d
    d = Definition()
    cur_rt = None
    offset = 0
    with open(path, "r", errors="replace") as fh:
        for raw in fh:
            m = _DEFN.match(raw.strip())
            if not m:
                continue
            _, this_rt, body = m.groups()
            if this_rt:
                cur_rt = this_rt.upper()
                if cur_rt != rt.upper():
                    # starting a different record type: reset the cursor so a
                    # COMM block cannot contribute offsets to the DATA block
                    offset = 0
            if cur_rt != rt.upper():
                continue
            offset = _add_fields(d, body, offset)
    if not d.fields:
        raise ValueError(f"no RT={rt} fields found in {path}")
    return d


def record_length(path: str) -> int:
    """Bytes per record in a .dat, inferred from the first newline."""
    with open(path, "rb") as fh:
        head = fh.read(1 << 16)
    nl = head.index(b"\n")
    return nl + 1


def iter_blocks(dat: str, reclen: int, rows: int = 50_000, limit: int | None = None):
    """Yield (n, uint8 array of shape (n, reclen)) blocks of whole records."""
    done = 0
    with open(dat, "rb") as fh:
        while True:
            if limit is not None and done >= limit:
                return
            want = rows if limit is None else min(rows, limit - done)
            buf = fh.read(want * reclen)
            if not buf:
                return
            n = len(buf) // reclen
            if n == 0:
                return
            yield n, np.frombuffer(buf, dtype=np.uint8, count=n * reclen).reshape(n, reclen)
            done += n


def _to_float(block: np.ndarray, f: Field, elem: int, dtype) -> np.ndarray:
    """Convert one fixed-width element column of a byte block to numbers."""
    a = block[:, f.start + elem * f.width: f.start + (elem + 1) * f.width]
    # a contiguous copy is required before viewing as a fixed-width string
    s = np.ascontiguousarray(a).view(f"S{f.width}").ravel()
    # ASEG pads with spaces; empty fields become NaN rather than raising
    out = np.empty(s.shape[0], dtype=dtype)
    txt = np.char.strip(s)
    blank = txt == b""
    if blank.any():
        tmp = txt.copy()
        tmp[blank] = b"nan"
        out[:] = tmp.astype(np.float64)
    else:
        out[:] = txt.astype(np.float64)
    return out


def column(block: np.ndarray, f: Field, dtype=np.float64) -> np.ndarray:
    """Decode field `f` from a byte block.

    Text fields come back as bytes; numeric fields as `dtype`, with the .dfn
    NULL sentinel replaced by NaN. Array fields come back shape (n, count).
    """
    if f.kind == "A":
        a = np.ascontiguousarray(block[:, f.start:f.stop]).view(f"S{f.width * f.count}").ravel()
        return np.char.strip(a)
    if f.count == 1:
        v = _to_float(block, f, 0, dtype)
    else:
        v = np.empty((block.shape[0], f.count), dtype=dtype)
        for j in range(f.count):
            v[:, j] = _to_float(block, f, j, dtype)
    if f.null is not None:
        v = np.where(np.isclose(v, f.null, rtol=1e-9, atol=0), np.nan, v)
    return v


def crosscheck(dat: str, defn: Definition, reclen: int, nrec: int = 200) -> dict:
    """Compare the fixed-width decode against a whitespace split.

    Returns a dict with the number of records checked, the expected token
    count, and a list of (field, n_mismatch) for numeric fields that differ
    beyond float tolerance. An empty `mismatches` means the two independent
    parses agree, i.e. the .dfn widths are consistent with the file.
    """
    n, block = next(iter_blocks(dat, reclen, rows=nrec, limit=nrec))
    lines = [bytes(block[i, :reclen - 1]).decode("ascii", "replace") for i in range(n)]
    toks = [ln.split() for ln in lines]
    ntok_expected = sum(f.count for f in defn.fields)
    mismatches = []
    for f in defn.fields:
        if f.kind == "A":
            continue
        got = column(block, f)
        idx0 = sum(g.count for g in defn.fields[: defn.fields.index(f)])
        bad = 0
        for i in range(n):
            if len(toks[i]) != ntok_expected:
                continue
            for j in range(f.count):
                ref = float(toks[i][idx0 + j])
                if f.null is not None and np.isclose(ref, f.null, rtol=1e-9):
                    ref = np.nan
                a = got[i, j] if f.count > 1 else got[i]
                if np.isnan(ref) and np.isnan(a):
                    continue
                if np.isnan(ref) != np.isnan(a) or not np.isclose(ref, a, rtol=1e-10, atol=0):
                    bad += 1
        if bad:
            mismatches.append((f.name, bad))
    return dict(nrec=n, ntok_expected=ntok_expected,
                ntok_seen=sorted({len(t) for t in toks}), mismatches=mismatches)
