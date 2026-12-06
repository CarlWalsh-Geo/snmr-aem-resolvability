"""aseg_gdf.py — THE ASEG-GDF2 reader: a .dfn/.dat pair into fixed-width columns.

The .dfn is the authority on field order, width and null value; nothing here
guesses from whitespace. A whitespace-split cross-check on a sample of records
is provided (`crosscheck`) because right-aligned fields that happen to fill
their full width leave no separator, and that is exactly the case a
whitespace parse would get wrong and a fixed-width parse would not.

Format grammar handled: [count]{A|F|I|E|D}width[.decimals], e.g. F10.2,
I10, 26F15.5, A4. A `count` prefix expands to that many consecutive fields
sharing a name (gate arrays), which `column` returns as one 2-D array and
`Definition.columns()` names `LM_X_01 .. LM_X_18`.

Until 6 Dec 2026 the repository carried two of these: this module, used by the
three exporters beside it, and a second parser inside `aseg_to_geoparquet.py`.
Each knew something the other did not, and both were checked against the two
real GA deliveries (AUS_10021 Ord-Keep, 2017, and AUS_10087 UDF, 2022):

  * Array fields. `LM_X:18F15.5` is EIGHTEEN columns, not one; 195 of the UDF
    file's columns come from 39 DEFN lines.
  * The record-type prefix. The 2017 file declares `RT:A4` and every data line
    begins with "DATA"; the 2022 file declares no RT field and begins with the
    first data value. Widths then sum to exactly the line length in both, 4184
    and 2788. A tool that assumes either shape silently mis-slices the other,
    and every column after the offset is wrong while still parsing as a
    number -- which is why `check_width` asserts the sum.
  * Per-field NULL. The older file declares a different NULL for nearly every
    field (-99999.99, -9999999.99999, -999999.999999). They become NaN.
  * Unkeyed descriptions. The 2022 file writes `NAME=Local Date`; the 2017 file
    writes the description with no key at all, and one of them contains a comma
    ("TMI, corrected by IGRF"), so attributes cannot be parsed by splitting on
    commas alone. `EPSGCODE=` is read where a file declares it.
  * Overflow. ASEG writes an overflowed value as a field of asterisks, so a
    numeric decode cannot assume every token parses; it becomes NaN and is
    counted in the caller's `bad` dict rather than failing the run or hiding it.
  * Comment records. A .dat may carry `COMM` lines shorter than a data record;
    `iter_lines` skips them and `check_width` measures the first DATA line.
    Neither real delivery has them, so only a fixture found that defect.

Two ways to walk a .dat, and they are not interchangeable:

  * `record_length(dat)` + `iter_blocks` / `fh.seek(rec * reclen)`: byte-exact
    and fast, for a file of uniform records and no comment lines -- which both
    real deliveries are. The exporters seek by record number this way.
  * `check_width(dat, defn)` + `iter_lines`: line-based, skips comment records,
    pads a short line; what the GeoParquet converter uses.

Runs on numpy alone. `python aseg_gdf.py --selftest` checks both record-type
conventions, arrays, NULLs, asterisks and a comment record; no delivery needed.
"""
from __future__ import annotations

import re
import sys
from dataclasses import dataclass, field as _field

import numpy as np

_DEFN = re.compile(r"^DEFN\s+(\d+)?\s*ST=RECD\s*,\s*RT=([A-Za-z0-9_]*)\s*;(.*)$")
_FMT = re.compile(r"^(\d*)\s*([AFIEDafied])\s*(\d+)(?:\.(\d+))?$")
_ENDDEFN = re.compile(r";?\s*END\s+DEFN\s*$", re.I)

# Attribute keys ASEG uses. Anything else in an attribute section is treated as
# the free-text description, because the 2017 deliveries write it unkeyed.
KEYS = ("NAME", "UNIT", "UNITS", "NULL", "EPSGCODE", "DATUM", "PROJECTION")

# Record types that are not data. COMM holds the header comment block.
NON_DATA_RT = ("COMM",)


@dataclass
class Field:
    name: str
    kind: str          # 'A' text, 'F'/'E'/'D' float, 'I' integer
    width: int         # width of ONE element
    count: int         # number of consecutive elements (1 for a scalar)
    start: int         # 0-based byte offset of the first element
    null: float | None = None
    unit: str = ""
    comment: str = ""  # everything after the format, verbatim
    decimals: int | None = None
    epsg: str = ""     # EPSGCODE= on a coordinate field, when the file declares one
    desc: str = ""     # NAME=..., or the unkeyed description

    @property
    def stop(self) -> int:
        return self.start + self.width * self.count

    @property
    def span(self) -> int:
        return self.width * self.count

    @property
    def is_array(self) -> bool:
        return self.count > 1

    def columns(self) -> list[str]:
        """Expanded column names. `LM_X` with count 18 -> LM_X_01..LM_X_18."""
        if self.count == 1:
            return [self.name]
        pad = len(str(self.count))
        return [f"{self.name}_{i + 1:0{pad}d}" for i in range(self.count)]


@dataclass
class Definition:
    fields: list[Field] = _field(default_factory=list)
    rt: str = ""       # the record type these fields belong to: "DATA", or "" (unnamed)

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

    @property
    def has_rt(self) -> bool:
        """Whether the record opens with an A-type field literally named RT: the
        record-type marker, part of the layout but not data."""
        return bool(self.fields) and self.fields[0].name.upper() == "RT" \
            and self.fields[0].kind == "A"

    @property
    def data_fields(self) -> list[Field]:
        return self.fields[1:] if self.has_rt else self.fields

    def columns(self) -> list[str]:
        """Expanded data column names, the RT marker excluded."""
        return [c for f in self.data_fields for c in f.columns()]


def parse_attrs(sections: list[str]) -> dict:
    """Pull KEY=VALUE pairs out of the colon-separated attribute sections.

    `NULL=-99999.99` and `UNIT=nT,NAME=Local Date` both appear, and so does a
    bare description. NAME and the description take the remainder of their
    section, so a comma inside them survives -- the 2017 file has
    `UNIT=nT,TMI, corrected by IGRF + 48425 nT`, where splitting on commas and
    keeping the last piece would report the description as " corrected by IGRF
    + 48425 nT".
    """
    out: dict[str, str] = {}
    desc: list[str] = []
    for sec in sections:
        rest = sec
        while rest:
            m = re.match(r"\s*([A-Za-z_]+)\s*=\s*", rest)
            key = m.group(1).upper() if m else None
            if key in KEYS:
                rest = rest[m.end():]
                if key == "NAME":
                    out[key] = rest.strip()      # takes the remainder: may contain commas
                    rest = ""
                else:
                    val, _, rest = rest.partition(",")
                    out[key] = val.strip()
            else:
                desc.append(rest.strip())        # unkeyed: the remainder is the description
                rest = ""
    if desc:
        out.setdefault("DESC", ", ".join(d for d in desc if d))
    return out


def _add_fields(d: Definition, body: str, offset: int) -> int:
    """Append every field in one DEFN body, returning the new byte offset."""
    body = _ENDDEFN.sub("", body)
    for spec in body.split(";"):
        spec = spec.strip()
        if not spec or spec.upper().startswith("END DEFN"):
            continue
        parts = spec.split(":")
        if len(parts) < 2:
            continue
        name, fmt = parts[0].strip(), parts[1].strip()
        fm = _FMT.match(fmt)
        if not fm:
            raise ValueError(f"unparsable format {fmt!r} in {spec!r}")
        cnt, kind, width, dec = fm.groups()
        a = parse_attrs(parts[2:])
        nul = a.get("NULL")
        d.fields.append(Field(
            name=name, kind=kind.upper(), width=int(width),
            count=int(cnt) if cnt else 1, start=offset,
            null=float(nul) if nul not in (None, "") else None,
            unit=a.get("UNIT", a.get("UNITS", "")),
            comment=":".join(parts[2:]).strip(),
            decimals=int(dec) if dec else None,
            epsg=a.get("EPSGCODE", ""),
            desc=a.get("NAME", a.get("DESC", "")),
        ))
        offset += int(width) * (int(cnt) if cnt else 1)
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
        d = Definition(rt="")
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
    d = Definition(rt=rt.upper())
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


# ---- byte-exact access: uniform records, no comment lines --------------------

def record_length(path: str) -> int:
    """Bytes per record in a .dat, inferred from the first newline.

    Right only when every record has the same length and the first line is a
    data record, which holds for both real deliveries. A file with a comment
    header needs `check_width` + `iter_lines` instead.
    """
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


# ---- line-based access: skips comment records ---------------------------------

def is_data_line(ln: str, defn: Definition) -> bool:
    """Whether a raw .dat line is a data record.

    ONE predicate, shared by `check_width` and `iter_lines`. In an earlier
    converter they disagreed: the width check read line 1 of the file, which in
    a delivery with a COMM header block is a 62-character comment, and compared
    it against the 74-character data record. The result was a refusal to
    convert a perfectly good file.
    """
    if not ln.strip():
        return False
    head = ln[:4].strip().upper()
    if defn.has_rt:
        return (not defn.rt) or head == defn.rt
    return head not in NON_DATA_RT


def first_data_line(dat: str, defn: Definition) -> str:
    with open(dat, "r", errors="replace") as fh:
        for ln in fh:
            if is_data_line(ln, defn):
                return ln.rstrip("\r\n")
    raise ValueError(f"{dat}: no data records found")


def check_width(dat: str, defn: Definition) -> int:
    """Assert the DFN layout matches the file, and return the record width.

    This is the check worth having. A one-character disagreement means every
    field after it is sliced off by one, and fixed-width numeric fields mostly
    still parse when shifted, so the output looks fine and is wrong.
    """
    want = defn.record_width
    first = first_data_line(dat, defn)
    if len(first) != want:
        raise ValueError(
            f"{dat}: the DFN describes a {want}-character record but the first "
            f"data line is {len(first)} characters.\n"
            f"  Fields: {sum(f.count for f in defn.fields)} columns from "
            f"{len(defn.fields)} DEFN entries.\n"
            f"  This is the mis-slicing trap: shifted fixed-width numbers still "
            f"parse, so a converter that carries on produces a plausible, wrong "
            f"file. Check whether the record carries a leading RT marker the DFN "
            f"does not declare.")
    return want


def iter_lines(dat: str, defn: Definition, rows: int = 100_000,
               limit: int | None = None):
    """Yield (n, uint8 array of shape (n, record_width)) built from data lines.

    Comment records are skipped and a short line is space-padded, so this is
    the walk for a file that `record_length` cannot describe. Decode a block
    with `column`, exactly as for `iter_blocks`.
    """
    width = defn.record_width
    n = 0
    buf: list[str] = []

    def emit(lines):
        b = bytearray()
        for ln in lines:
            b += ln.rstrip("\r\n").encode("ascii", "replace").ljust(width)[:width]
        return len(lines), np.frombuffer(bytes(b), dtype=np.uint8).reshape(len(lines), width)

    with open(dat, "r", errors="replace") as fh:
        for ln in fh:
            if not is_data_line(ln, defn):
                continue
            buf.append(ln)
            n += 1
            if len(buf) >= rows:
                yield emit(buf)
                buf = []
            if limit and n >= limit:
                break
    if buf:
        yield emit(buf)


# ---- decoding -------------------------------------------------------------------

def _to_float(block: np.ndarray, f: Field, elem: int, dtype,
              bad: dict | None = None) -> np.ndarray:
    """Convert one fixed-width element column of a byte block to numbers.

    Blank fields become NaN. A token that does not parse -- ASEG writes an
    overflowed value as asterisks -- also becomes NaN, and is counted under the
    field's name in `bad` when a dict is given, so the loss is reported rather
    than fatal or silent.
    """
    a = block[:, f.start + elem * f.width: f.start + (elem + 1) * f.width]
    # a contiguous copy is required before viewing as a fixed-width string
    s = np.ascontiguousarray(a).view(f"S{f.width}").ravel()
    txt = np.char.strip(s)
    out = np.full(s.shape[0], np.nan, dtype=dtype)
    good = txt != b""
    if not good.any():
        return out
    try:
        out[good] = txt[good].astype(np.float64)
    except ValueError:
        # rare: per element, so one bad token does not lose the column
        n = 0
        for i in np.flatnonzero(good):
            try:
                out[i] = float(txt[i])
            except ValueError:
                n += 1
        if n and bad is not None:
            bad[f.name] = bad.get(f.name, 0) + n
    return out


def column(block: np.ndarray, f: Field, dtype=np.float64,
           bad: dict | None = None) -> np.ndarray:
    """Decode field `f` from a byte block.

    Text fields come back as bytes; numeric fields as `dtype`, with the .dfn
    NULL sentinel replaced by NaN. Array fields come back shape (n, count).
    """
    if f.kind == "A":
        a = np.ascontiguousarray(block[:, f.start:f.stop]).view(f"S{f.width * f.count}").ravel()
        return np.char.strip(a)
    if f.count == 1:
        v = _to_float(block, f, 0, dtype, bad)
    else:
        v = np.empty((block.shape[0], f.count), dtype=dtype)
        for j in range(f.count):
            v[:, j] = _to_float(block, f, j, dtype, bad)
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


# ---- self-test ------------------------------------------------------------------

# The 2022 convention: no RT field, a COMM header record, a NULL sentinel, a
# description with a comma, an EPSG code, a blank field and an overflow.
_UNNAMED_DFN = """DEFN   ST=RECD,RT=COMM;RT:A4;COMMENTS:A76
DEFN 1 ST=RECD,RT=;Line:I10:NAME=Line Number
DEFN 2 ST=RECD,RT=;Longitude:F12.6:UNIT=degrees,EPSGCODE=4283,NAME=Longitude GDA94
DEFN 3 ST=RECD,RT=;Latitude:F12.6:UNIT=degrees,EPSGCODE=4283,NAME=Latitude GDA94
DEFN 4 ST=RECD,RT=;Depth:F10.2:NULL=-99999.99:UNIT=m,A depth, with a comma in its description
DEFN 5 ST=RECD,RT=;Gates:3F10.3:UNIT=pV,NAME=three gates;END DEFN
"""
_UNNAMED_DAT = (
    "COMM a comment record, shorter than a data record, and skipped\n"
    "    100001  143.090911  -31.803289     12.34     1.100     2.200     3.300\n"
    "    100002  143.100000  -31.810000 -99999.99     1.000     2.000     3.000\n"
    "    100003                          5.00     0.500     0.600     0.700\n"
    "    100004  143.120000  -31.820000      7.00**********     2.500     2.600\n"
)
# The 2017 convention: RT:A4 declared on the DATA block and every line opens
# with "DATA"; the description unkeyed; a separate COMM block with its own
# offsets that must not leak into the data layout.
_NAMED_DFN = """DEFN   ST=RECD,RT=COMM;RT:A4;COMMENTS:A76
DEFN 1 ST=RECD,RT=DATA;RT:A4;Line:I10:Line number
DEFN 2 ST=RECD,RT=;Easting:F12.2:UNIT=m,Easting (GDA94)
DEFN 3 ST=RECD,RT=;TMI:F10.2:UNIT=nT,TMI, corrected by IGRF + 48425 nT
DEFN 4 ST=RECD,RT=;Gates:2F10.3:NULL=-9999.999:UNIT=pV,two gates
DEFN 5 ST=RECD,RT=;END DEFN
"""
_NAMED_DAT = (
    "DATA    200001   512345.67    123.45     1.100     2.200\r\n"
    "DATA    200002   512355.67    124.45 -9999.999     2.000\r\n"
)


def selftest() -> int:
    import os
    import tempfile
    fails = []

    def ck(label, cond):
        print(f"  {'PASS' if cond else 'FAIL'}  {label}")
        if not cond:
            fails.append(label)

    with tempfile.TemporaryDirectory() as d:
        u = os.path.join(d, "u")
        open(u + ".dfn", "w").write(_UNNAMED_DFN)
        open(u + ".dat", "w").write(_UNNAMED_DAT)
        defn = read_dfn(u + ".dfn")
        ck("unnamed convention: auto falls back to RT=", defn.rt == "" and not defn.has_rt)
        ck("array field 3F10.3 expands to three columns",
           defn.columns().count("Gates_1") == 1 and len(defn.columns()) == 7)
        ck("record width is 74 from the DFN", defn.record_width == 74)
        ck("the comment record is not mistaken for the data record",
           len(first_data_line(u + ".dat", defn)) == 74 and check_width(u + ".dat", defn) == 74)
        dep = defn.by_name("Depth")
        ck("NULL sentinel read from its own colon section", dep.null == -99999.99)
        ck("a description containing a comma survives intact",
           dep.desc == "A depth, with a comma in its description")
        ck("EPSGCODE read from the coordinate field", defn.by_name("Longitude").epsg == "4283")
        ck("UNIT read beside a NAME", defn.by_name("Gates").unit == "pV")
        bad: dict = {}
        (n, blk), = list(iter_lines(u + ".dat", defn))
        ck("the comment record is skipped, leaving four rows", n == 4)
        line = column(blk, defn.by_name("Line"), bad=bad)
        ck("I-format decodes exactly", line.tolist() == [100001, 100002, 100003, 100004])
        depth = column(blk, dep, bad=bad)
        ck("the NULL sentinel becomes NaN", np.isnan(depth[1]) and depth.tolist()[::2] == [12.34, 5.0])
        ck("a blank field becomes NaN", np.isnan(column(blk, defn.by_name("Longitude"), bad=bad)[2]))
        g = column(blk, defn.by_name("Gates"), bad=bad)
        ck("an array field comes back (n, count)", g.shape == (4, 3) and g[0].tolist() == [1.1, 2.2, 3.3])
        ck("an overflow of asterisks becomes NaN and is counted",
           np.isnan(g[3, 0]) and g[3, 1] == 2.5 and bad == {"Gates": 1})

        m = os.path.join(d, "m")
        open(m + ".dfn", "w").write(_NAMED_DFN)
        open(m + ".dat", "w", newline="").write(_NAMED_DAT)
        defn = read_dfn(m + ".dfn")
        ck("named convention: RT=DATA found first", defn.rt == "DATA" and defn.has_rt)
        ck("the COMM block's offsets do not leak into the data layout",
           defn.by_name("Line").start == 4 and defn.record_width == 56)
        ck("the RT marker is in the layout but not in the columns",
           defn.names[0] == "RT" and defn.columns() == ["Line", "Easting", "TMI", "Gates_1", "Gates_2"])
        ck("an unkeyed description with a comma survives intact",
           defn.by_name("TMI").desc == "TMI, corrected by IGRF + 48425 nT"
           and defn.by_name("TMI").unit == "nT")
        reclen = record_length(m + ".dat")
        ck("CRLF records: byte length is width + 2", reclen == 58)
        (n, blk), = list(iter_blocks(m + ".dat", reclen))
        ck("byte-exact walk reads both records", n == 2)
        ck("the RT marker decodes as text", column(blk, defn.by_name("RT")).tolist() == [b"DATA", b"DATA"])
        g = column(blk, defn.by_name("Gates"))
        ck("per-field NULL on an array element", np.isnan(g[1, 0]) and g[1, 1] == 2.0)
        cc = crosscheck(m + ".dat", defn, reclen, nrec=2)
        ck("the whitespace cross-check agrees with the fixed-width decode",
           cc["nrec"] == 2 and cc["mismatches"] == [])
        ck("the line-based walk reads the same bytes",
           np.array_equal(list(iter_lines(m + ".dat", defn))[0][1], blk[:, :56]))

    print(f"\n{'all checks passed' if not fails else str(len(fails)) + ' FAILED'}")
    return 1 if fails else 0


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        sys.exit(selftest())
    print(__doc__)
