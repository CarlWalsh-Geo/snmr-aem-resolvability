#!/usr/bin/env python3
"""aseg_to_geoparquet.py -- an ASEG-GDF2 AEM delivery to GeoParquet.

GA ships AEM as three files sharing one stem: a `.dfn` declaring the record
layout, a fixed-width `.dat` holding the records, and a `.prj` or `.des` with
the projection and survey notes. This reads the `.dfn`, streams the `.dat`, and
writes one GeoParquet file with a WKB point geometry column.

    python3 utils/field_prep/aseg_to_geoparquet.py <stem-or-.dat> -o out.parquet
    python3 utils/field_prep/aseg_to_geoparquet.py <stem> --limit 1000 --schema
    python3 utils/field_prep/aseg_to_geoparquet.py --selftest

Why this exists: the deliveries are 2.8 GB and 4.9 GB, so every question about
them ("which line passes near this site", "what is the gate structure") turned
into a bespoke seek-reading script, and the nav GeoParquet the field workflow
once consumed had been produced by hand outside the repository. This is the step
that was missing. It is survey-data preparation, not part of any inversion
stage, which is why it sits with the other field-prep tools.

The reading -- DFN grammar, both record-type conventions, per-field NULLs,
unkeyed descriptions, asterisk overflows, comment records, the record-width
assertion -- is `aseg_gdf.py` beside this file, shared with the three exporters.
Until 6 Dec 2026 this script carried its own copy of all of that; the two
parsers were merged and checked against both real deliveries, 300 records each,
to the byte. What stays here is only what GeoParquet needs:

  * The CRS is taken from the file, never guessed. The 2022 DFN carries
    `EPSGCODE=7844` on Longitude and `EPSGCODE=7855` on Easting. The 2017 DFN
    carries no EPSG code at all, only "(GDA94)" in free text, so this REFUSES
    to write and prints what it found. Writing a GeoParquet with the wrong CRS
    is worse than not writing one, because it is silent.
  * Missing values are Arrow NULLs, not NaN, so `WHERE x IS NULL` finds them;
    the DFN's sentinel is kept in the column metadata as `aseg_null`.
  * I-format fields stay integers; `Line` is 100001, not 100001.0.

Requires numpy and pyarrow. pyproj is optional and only improves the CRS
metadata; without it the geometry column carries an EPSG identifier rather than
full PROJJSON. Nothing on the project's conda env has pyarrow as of Nov 2026:

    python3 -m pip install pyarrow        # numpy is already there
"""
from __future__ import annotations
import argparse, json, os, re, sys

import numpy as np

import aseg_gdf as A


def to_arrow(v: np.ndarray, kind: str):
    """One column to Arrow, with missing values as NULLS rather than NaN.

    A NaN in a float column is not a null: `null_count` reads zero and a
    `WHERE x IS NULL` filter finds nothing, so the sentinel values this tool
    just finished converting would be invisible to the consumer. Everything
    missing -- a blank field, a declared NULL sentinel, an unreadable token --
    becomes a null here, and the DFN's sentinel is recorded in the column
    metadata as `aseg_null` so the original value is not lost.
    """
    import pyarrow as pa
    if kind == "A":
        return pa.array(v.astype("U"), type=pa.string())
    mask = ~np.isfinite(v)
    if kind == "I":
        iv = np.zeros(v.shape[0], dtype=np.int64)
        np.rint(v, out=v, where=~mask)
        iv[~mask] = v[~mask].astype(np.int64)
        return pa.array(iv, type=pa.int64(), mask=mask)
    return pa.array(v, type=pa.float64(), mask=mask)


def wkb_points(x: np.ndarray, y: np.ndarray):
    """A WKB point column, built as one buffer rather than per-row objects.

    Little-endian byte order flag, geometry type 1, then two float64s: 21 bytes
    a point. Rows with a missing coordinate become nulls, not points at NaN.
    """
    import pyarrow as pa
    n = x.shape[0]
    b = np.zeros((n, 21), dtype=np.uint8)
    b[:, 0] = 1                                        # little endian
    b[:, 1] = 1                                        # wkbPoint, uint32 LE
    b[:, 5:13] = np.ascontiguousarray(x, np.float64).view(np.uint8).reshape(n, 8)
    b[:, 13:21] = np.ascontiguousarray(y, np.float64).view(np.uint8).reshape(n, 8)
    valid = np.isfinite(x) & np.isfinite(y)
    offsets = np.arange(0, 21 * (n + 1), 21, dtype=np.int32)
    bufs = [pa.py_buffer(np.packbits(valid, bitorder="little")),
            pa.py_buffer(offsets), pa.py_buffer(b.tobytes())]
    nulls = int((~valid).sum())
    return pa.Array.from_buffers(pa.binary(), n, bufs, null_count=nulls), nulls


def crs_metadata(epsg: str, crs_arg: str | None, xname: str, yname: str,
                 fields: list[A.Field]):
    """PROJJSON for the geometry column, from the DFN or the command line."""
    code = crs_arg or (f"EPSG:{epsg}" if epsg else "")
    if not code:
        hints = [f"    {f.name}:{' ' * max(0, 12 - len(f.name))}{f.desc}"
                 for f in fields if f.name in (xname, yname)]
        sys.exit(
            "this DFN declares no EPSGCODE on the coordinate fields, so the CRS "
            "is not known.\n" + "\n".join(hints) + "\n"
            "  Pass it explicitly, e.g. --crs EPSG:4283 for GDA94 geographic, "
            "EPSG:7844 for GDA2020,\n"
            "  EPSG:28352 for GDA94 MGA zone 52, EPSG:7855 for GDA2020 MGA "
            "zone 55.\n"
            "  Guessing it from the description text is exactly the kind of "
            "silent error this refuses to make.")
    try:
        import pyproj
        return json.loads(pyproj.CRS.from_user_input(code).to_json()), code, True
    except ImportError:
        auth, _, num = code.partition(":")
        return {"id": {"authority": auth, "code": int(num)}}, code, False


def decode_block(block: np.ndarray, defn: A.Definition, bad: dict) -> dict[str, np.ndarray]:
    """One uint8 block to expanded columns: an array field becomes `count` columns."""
    cols: dict[str, np.ndarray] = {}
    for f in defn.data_fields:
        v = A.column(block, f, bad=bad)
        if f.count == 1:
            cols[f.name] = v
        else:
            for j, name in enumerate(f.columns()):
                cols[name] = np.ascontiguousarray(v[:, j])
    return cols


def selftest() -> int:
    """Convert the reader's own fixture and check what GeoParquet adds to it.

    The reading is checked by `aseg_gdf.py --selftest`; this covers the write.
    """
    import tempfile
    import struct
    import pyarrow.parquet as pq
    fails = []

    def ck(label, cond):
        print(f"  {'PASS' if cond else 'FAIL'}  {label}")
        if not cond:
            fails.append(label)

    with tempfile.TemporaryDirectory() as d:
        stem = os.path.join(d, "t")
        open(stem + ".dfn", "w").write(A._UNNAMED_DFN)
        open(stem + ".dat", "w").write(A._UNNAMED_DAT)
        defn = A.read_dfn(stem + ".dfn")
        ck("the shared reader sees seven columns and no RT marker",
           len(defn.columns()) == 7 and not defn.has_rt)

        out = os.path.join(d, "t.parquet")
        sys.argv = [sys.argv[0], stem, "-o", out]
        main()
        t = pq.read_table(out)
        ck("the comment record is skipped, leaving four rows", t.num_rows == 4)
        ck("I-format stays an integer",
           t.schema.field("Line").type == "int64"
           and t.column("Line")[0].as_py() == 100001)
        ck("the NULL sentinel becomes a null",
           t.column("Depth").to_pylist() == [12.34, None, 5.0, 7.0])
        ck("a blank field becomes a null",
           t.column("Longitude")[2].as_py() is None)
        ck("an unreadable token becomes a null",
           t.column("Gates_1")[3].as_py() is None)
        ck("a row with no coordinate gets a null geometry",
           t.column("geometry").null_count == 1)
        g = t.column("geometry")[0].as_py()
        ck("the WKB point is 21 bytes, little-endian, type 1",
           len(g) == 21 and g[0] == 1 and struct.unpack("<I", g[1:5])[0] == 1)
        ck("the WKB coordinates are the file's coordinates",
           struct.unpack("<dd", g[5:21]) == (143.090911, -31.803289))
        geo = json.loads(t.schema.metadata[b"geo"])
        ck("GeoParquet metadata names the WKB point column",
           geo["primary_column"] == "geometry"
           and geo["columns"]["geometry"]["encoding"] == "WKB")
        ck("the unit and description reach the column metadata",
           (t.schema.field("Depth").metadata or {}).get(b"unit") == b"m")
        ck("the DFN sentinel is kept as aseg_null",
           (t.schema.field("Depth").metadata or {}).get(b"aseg_null") == b"-99999.99")

    print(f"\n{'all checks passed' if not fails else str(len(fails)) + ' FAILED'}")
    return 1 if fails else 0


def main() -> None:
    ap = argparse.ArgumentParser(
        description="Convert an ASEG-GDF2 AEM delivery to GeoParquet.")
    ap.add_argument("stem", help="path stem, or the .dat/.dfn itself")
    ap.add_argument("-o", "--out", help="output .parquet (default: <stem>.parquet)")
    ap.add_argument("--xy", nargs=2, metavar=("X", "Y"),
                    help="coordinate fields (default: Longitude Latitude, "
                         "else Easting Northing)")
    ap.add_argument("--crs", help="override the CRS, e.g. EPSG:4283")
    ap.add_argument("--limit", type=int, help="stop after N records")
    ap.add_argument("--chunk", type=int, default=100_000,
                    help="records per row group (default 100000). This sets "
                         "peak memory: 100000 records of the 196-column UDF "
                         "delivery peaks near 1.5 GB, and the cost scales with "
                         "it, so lower it on a small machine")
    ap.add_argument("--compression", default="zstd")
    ap.add_argument("--schema", action="store_true",
                    help="print the parsed layout and exit, writing nothing")
    ap.add_argument("--selftest", action="store_true",
                    help="convert a built-in fixture and check the result; "
                         "needs no delivery files")
    ap.add_argument("--bbox", action="store_true",
                    help="record the geometry bbox, which needs a first pass "
                         "over the coordinates")
    a = ap.parse_args() if "--selftest" not in sys.argv else None
    if a is None:
        sys.exit(selftest())

    stem = re.sub(r"\.(dat|dfn|des|prj)$", "", a.stem, flags=re.I)
    dfn, dat = stem + ".dfn", stem + ".dat"
    for p in (dfn, dat):
        if not os.path.isfile(p):
            sys.exit(f"not found: {p}")

    try:
        defn = A.read_dfn(dfn)
    except ValueError as e:
        sys.exit(f"{dfn}: {e}")
    fields = defn.fields
    names = defn.columns()
    ncol = len(names)

    if a.schema:
        print(f"{dfn}\n  {len(fields)} DEFN entries -> {ncol} columns"
              f"{'  (leading RT marker, not a column)' if defn.has_rt else ''}")
        print(f"  record type: {defn.rt or '(blank)'}")
        print(f"  record length: {defn.record_width} characters")
        print(f"\n  {'field':22} {'fmt':10} {'cols':>5} {'unit':14} null")
        for f in fields:
            fmt = (f"{f.count if f.count > 1 else ''}{f.kind}{f.width}"
                   + (f".{f.decimals}" if f.decimals is not None else ""))
            print(f"  {f.name:22} {fmt:10} {f.count:5d} {f.unit:14} "
                  f"{'' if f.null is None else f.null}"
                  + (f"   [EPSG:{f.epsg}]" if f.epsg else ""))
        return

    # Everything above here runs on numpy alone, which is why --schema does.
    # Only the write needs pyarrow, and a bare ModuleNotFoundError traceback is
    # not an answer to "why did this not work".
    try:
        import pyarrow as pa
        import pyarrow.parquet as pq
    except ImportError:
        sys.exit(
            "writing Parquet needs pyarrow, which this python does not have:\n"
            f"    {sys.executable}\n"
            "  Install it:  python3 -m pip install pyarrow\n"
            "  The project's conda env has no pyarrow either, as of Nov 2026.\n"
            "  --schema works without it, if the layout is all you need.")

    if a.xy:
        xname, yname = a.xy
    elif "Longitude" in names and "Latitude" in names:
        xname, yname = "Longitude", "Latitude"
    elif "Easting" in names and "Northing" in names:
        xname, yname = "Easting", "Northing"
    else:
        sys.exit("no Longitude/Latitude or Easting/Northing field; pass --xy")
    for n in (xname, yname):
        if n not in names:
            sys.exit(f"--xy field {n!r} is not in this file. Columns: "
                     + ", ".join(names[:12]) + " ...")

    byname = {f.name: f for f in fields}
    epsg = (byname[xname].epsg if xname in byname else "") or \
           (byname[yname].epsg if yname in byname else "")
    crs_json, crs_code, exact = crs_metadata(epsg, a.crs, xname, yname, fields)

    out = a.out or (stem + ".parquet")
    try:
        A.check_width(dat, defn)
    except ValueError as e:
        sys.exit(str(e))

    bbox = None
    if a.bbox:
        bbox = bbox_pass(dat, defn, xname, yname, a.limit)

    # Column metadata from the DFN, so the parquet is self-describing.
    meta_for = {}
    kind_of: dict[str, str] = {}
    arrow_fields = []
    for f in defn.data_fields:
        for c in f.columns():
            m = {}
            if f.unit:
                m[b"unit"] = f.unit.encode()
            if f.desc:
                m[b"description"] = f.desc.encode()
            if f.null is not None:
                m[b"aseg_null"] = repr(f.null).encode()
            meta_for[c] = m or None
            kind_of[c] = f.kind
            # I-format fields stay integers. Emitting them as float64 made
            # `Date_Local` read 20220329.0 and `Line` 100001.0, which is exact
            # but wrong to look at and wrong to join on.
            t = (pa.string() if f.kind == "A"
                 else pa.int64() if f.kind == "I" else pa.float64())
            arrow_fields.append(pa.field(c, t, metadata=meta_for[c]))
    geo = {"version": "1.1.0", "primary_column": "geometry",
           "columns": {"geometry": {"encoding": "WKB",
                                    "geometry_types": ["Point"],
                                    "crs": crs_json}}}
    if bbox:
        geo["columns"]["geometry"]["bbox"] = list(bbox)
    arrow_fields.append(pa.field("geometry", pa.binary()))
    schema = pa.schema(arrow_fields, metadata={
        b"geo": json.dumps(geo).encode(),
        b"aseg_dfn": os.path.basename(dfn).encode(),
        b"aseg_source": os.path.basename(dat).encode()})

    bad: dict[str, int] = {}
    nrows = geom_nulls = 0
    writer = pq.ParquetWriter(out, schema, compression=a.compression)
    try:
        for n, block in A.iter_lines(dat, defn, a.chunk, a.limit):
            cols = decode_block(block, defn, bad)
            g, nn = wkb_points(cols[xname], cols[yname])
            geom_nulls += nn
            arrays = []
            for fl in schema:
                if fl.name == "geometry":
                    arrays.append(g)
                else:
                    arrays.append(to_arrow(cols[fl.name], kind_of[fl.name]))
            writer.write_table(pa.Table.from_arrays(arrays, schema=schema))
            nrows += n
            print(f"\r  {nrows:,} records", end="", file=sys.stderr, flush=True)
    finally:
        writer.close()
    print(file=sys.stderr)

    size = os.path.getsize(out)
    print(f"wrote {out}")
    print(f"  {nrows:,} records x {ncol + 1} columns "
          f"({size / 1e6:.1f} MB, {a.compression})")
    print(f"  geometry: WKB point from {xname}/{yname}, {crs_code}"
          f"{'' if exact else '  (EPSG id only: pyproj absent)'}")
    if geom_nulls:
        print(f"  {geom_nulls:,} records had no coordinate and carry a null "
              f"geometry")
    if bbox:
        print(f"  bbox: {bbox[0]:.6f} {bbox[1]:.6f} {bbox[2]:.6f} {bbox[3]:.6f}")
    for k, v in bad.items():
        print(f"  WARNING {v:,} unreadable values in {k}, written as null")


def bbox_pass(dat, defn, xname, yname, limit):
    """Minimum and maximum of the two coordinate columns, read on their own."""
    fx, fy = defn.by_name(xname), defn.by_name(yname)
    lo = np.array([np.inf, np.inf])
    hi = np.array([-np.inf, -np.inf])
    for _, block in A.iter_lines(dat, defn, 200_000, limit):
        for f, k in ((fx, 0), (fy, 1)):
            v = A.column(block, f)
            v = v[np.isfinite(v)]
            if v.size:
                lo[k] = min(lo[k], v.min())
                hi[k] = max(hi[k], v.max())
    if not np.isfinite(lo).all():
        return None
    return (lo[0], lo[1], hi[0], hi[1])


if __name__ == "__main__":
    main()
