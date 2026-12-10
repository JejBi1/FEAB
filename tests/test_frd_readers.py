"""The readers of the CalculiX output (.frd, .dat) against a line-by-line reading of the text (float() / int() of the
columns): fast paths for uniform blocks, fallbacks for everything else, expanded shell elements."""
import numpy as np
import pytest

from feab.backends.calculix import frd, shell as ccs


def reference_values(lines, wid, nval):
    ids = [int(ln[3:3 + wid]) for ln in lines]
    vals = [[float(ln[3 + wid + 12 * j:3 + wid + 12 * (j + 1)]) for j in range(nval)] for ln in lines]
    return np.array(ids, np.int64), np.array(vals, float)


def e125(x):
    return f"{x:12.5E}"


def test_e125_columns_equal_float_of_the_text():
    rng = np.random.default_rng(3)
    x = np.concatenate([rng.normal(size=4000) * 10.0 ** rng.integers(-30, 31, 4000), [0.0, -0.0, 1e22, 1e-22, 9.99995e21]])
    txt = [e125(v) for v in x]
    raw = np.frombuffer("".join(txt).encode("latin-1"), np.uint8).reshape(len(txt), 12)
    want = np.array([float(t) for t in txt])
    got = frd._e125(raw)
    assert got.tobytes() == want.tobytes()                                   # also the sign of zero


def test_integer_columns():
    ids = np.array([1, 12, 345, 6789012, 1234567890, 5])
    raw = np.frombuffer("".join(f"{i:10d}" for i in ids).encode(), np.uint8).reshape(len(ids), 10)
    assert np.array_equal(frd._integers(raw), ids)
    raw = np.frombuffer(b"12 3      5".ljust(20)[:20], np.uint8).reshape(2, 10)   # not right aligned: the text route decides
    with pytest.raises(ValueError):
        frd._integers(raw)


def write_frd(path, blocks):
    out = ["    1C\n"]
    for name, comps, rows, wid in blocks:
        out.append("  100CL  101 1.000000000           2                     0    1           1\n")
        out.append(f" -4  {name:<8}{len(comps):>4}    1\n")
        out += [f" -5  {c:<8}   1    2    {i + 1}    0\n" for i, c in enumerate(comps)]
        for nid, vals in rows:
            line = f" -1{nid:>{wid}d}" + "".join(e125(v) for v in vals[:6]) + "\n"
            out.append(line)
            if len(vals) > 6:
                out.append(" -2" + " " * wid + "".join(e125(v) for v in vals[6:]) + "\n")
        out.append(" -3\n")
    out.append(" 9999\n")
    path.write_text("".join(out), encoding="latin-1")


def test_frd_blocks_fast_and_line_by_line_agree(tmp_path):
    rng = np.random.default_rng(1)
    k = 50
    ids = rng.permutation(np.arange(1, 400))[:k]
    d3 = rng.normal(size=(k, 3)) * 10.0 ** rng.integers(-8, 8, (k, 3))
    s6 = rng.normal(size=(k, 6)) * 10.0 ** rng.integers(-3, 4, (k, 6))
    s8 = rng.normal(size=(k, 8))                                             # continuation lines (-2)
    f = tmp_path / "a.frd"
    write_frd(f, [("DISP", ["D1", "D2", "D3"], list(zip(ids, d3)), 10), ("STRESS", ["SXX", "SYY", "SZZ", "SXY", "SYZ", "SZX"],
                                                                      list(zip(ids, s6)), 10),
                  ("VEC8", [f"C{i}" for i in range(8)], list(zip(ids, s8)), 10)])
    b = frd.read_frd(f)
    assert [x.name for x in b] == ["DISP", "STRESS", "VEC8"]
    for blk, vals in zip(b, (d3, s6, s8)):
        assert np.array_equal(blk.node_ids, ids)
        assert blk.values.tobytes() == np.array([[float(e125(v)) for v in row] for row in vals]).tobytes()
    assert [x.name for x in frd.read_frd(f, ("STRESS",))] == ["STRESS"] and frd.blocks(f, "DISP")[0].values.shape == (k, 3)
    assert frd.blocks(f, "NOPE") == []
    # a line with trailing blanks: not uniform, read line by line
    g = tmp_path / "b.frd"
    write_frd(g, [("DISP", ["D1", "D2", "D3"], list(zip(ids, d3)), 10)])
    txt = g.read_text(encoding="latin-1")
    g.write_text(txt.replace(e125(d3[-1, 2]) + "\n", e125(d3[-1, 2]) + "   \n", 1), encoding="latin-1")
    h = frd.read_frd(g)[0]
    assert np.array_equal(h.node_ids, ids) and h.values.tobytes() == b[0].values.tobytes()


def test_frd_with_crlf_line_ends_and_blocks_on_demand(tmp_path):
    """ccx on Windows writes CRLF: the blocks equal those of the LF file and of the text route (`parse_frd`); `FrdFile`
    lists the blocks without parsing them and reads one; a line of another length goes the text route."""
    rng = np.random.default_rng(4)
    ids = np.arange(1, 31)
    rows = [list(zip(ids, rng.normal(size=(30, n)) * 10.0 ** rng.integers(-25, 25, (30, n)))) for n in (3, 6, 8)]
    f = tmp_path / "lf.frd"
    write_frd(f, [("DISP", ["D1", "D2", "D3"], rows[0], 10), ("STRESS", ["SXX", "SYY", "SZZ", "SXY", "SYZ", "SZX"], rows[1], 10),
                  ("VEC8", [f"C{i}" for i in range(8)], rows[2], 10), ("STRESS", ["SXX", "SYY", "SZZ", "SXY", "SYZ", "SZX"], rows[1], 8)])
    f.write_bytes(f.read_bytes().replace(b"\r\n", b"\n"))                     # LF (write_text gives CRLF on Windows)
    g = tmp_path / "crlf.frd"
    g.write_bytes(f.read_bytes().replace(b"\n", b"\r\n"))
    gg = tmp_path / "crcrlf.frd"                                             # CR CR LF: blank lines of the text route
    gg.write_bytes(f.read_bytes().replace(b"\n", b"\r\r\n"))
    h = tmp_path / "odd.frd"                                                 # a value line (not the first) with trailing blanks
    h.write_bytes(g.read_bytes().replace(b"\r\n -1         3", b"   \r\n -1         3", 1))
    want = frd.parse_frd(frd.read_text(f))
    for read in (frd.read_frd, lambda x: frd.parse_frd(frd.read_text(x))):    # a blank line after the header: refused alike
        with pytest.raises(ValueError, match="no ' -4' line"):
            read(gg)
    for path in (f, g, h):
        got = frd.read_frd(path)
        assert [(b.name, b.components, b.numstp, b.time) for b in got] == [(b.name, b.components, b.numstp, b.time) for b in want]
        for a, b in zip(got, want):
            assert a.node_ids.tobytes() == b.node_ids.tobytes() and a.values.tobytes() == b.values.tobytes()
    with frd.FrdFile(g) as fr:
        assert [r.name for r in fr.refs] == ["DISP", "STRESS", "VEC8", "STRESS"]
        last = fr.read([r for r in fr.refs if r.name == "STRESS"][-1])
    assert last.values.tobytes() == want[3].values.tobytes()
    g.unlink()                                                               # closed: the file can go (Windows)
    empty = tmp_path / "empty.frd"
    empty.write_bytes(b"")
    assert frd.read_frd(empty) == []


def test_frd_without_a_header_line_4_is_refused(tmp_path):
    f = tmp_path / "c.frd"
    f.write_text("  100CL  101 1.000000000           2                     0    1           1\n -3\n", encoding="latin-1")
    with pytest.raises(ValueError, match="no ' -4' line"):
        frd.read_frd(f)


DAT = """
                        S T E P       1

 displacements (vx,vy,vz) for set NALL and time  0.1000000D+01

         1  1.000000D+00 -2.500000E-01  0.000000E+00
         2  3.000000E+00  4.000000E-02  5.000000E+00
 forces (fx,fy,fz) for set NALL and time  0.1000000E+01

         1  1.0  2.0  3.0
         2  4.0  5.0 six

 displacements (vx,vy,vz) for set NALL and time  0.2000000E+01

         7  1.0  2.0  3.0
         9  1.5  2.5  3.5
"""


def test_dat_blocks(tmp_path):
    f = tmp_path / "x.dat"
    f.write_text(DAT, encoding="latin-1")
    both = frd.read_dat_blocks(f)
    d = frd.read_dat_nodes(f, "displacements")
    assert [t for t, _, _ in d] == [1.0, 2.0] and [t for t, _, _ in both["displacements"]] == [1.0, 2.0]
    assert np.array_equal(d[0][1], [1, 2]) and np.array_equal(d[0][2], [[1, -0.25, 0], [3, 0.04, 5]])
    assert np.array_equal(d[1][1], [7, 9]) and np.array_equal(d[1][2], [[1, 2, 3], [1.5, 2.5, 3.5]])
    fo = frd.read_dat_nodes(f, "forces")                                     # a malformed line ends the block
    assert len(fo) == 1 and np.array_equal(fo[0][1], [1]) and np.array_equal(fo[0][2], [[1, 2, 3]])
    assert frd.read_dat_nodes(f, "reactions") == []
    assert np.array_equal(ccs.read_dat(f, "displacements", 9, 2)[:, :, 1][[6, 8]], [[1, 2, 3], [1.5, 2.5, 3.5]])
    with pytest.raises(ccs.DeckError, match="3 expected"):
        ccs.read_dat(f, "displacements", 9, 3)


def test_dat_blocks_in_the_ccx_layout_with_crlf(tmp_path):
    """The columns of ccx (node id, 3 x E14.6) are read by position: equal to float() of the printed text also for
    exponents beyond +-22, with LF and CRLF; another layout (a 'D' exponent) goes the text route."""
    rng = np.random.default_rng(5)
    v = rng.normal(size=(200, 3)) * 10.0 ** rng.integers(-40, 40, (200, 3))
    lines = "".join(f"{i:10d}" + "".join(f"{x:14.6E}" for x in r) + "\n" for i, r in enumerate(v, 1))
    txt = f"\n displacements (vx,vy,vz) for set NALL and time  0.1000000E+01\n\n{lines}\n"
    txt += f" forces (fx,fy,fz) for set NALL and time  0.1000000E+01\n\n{lines.replace('E', 'D', 3)}\n"
    want = np.array([[float(ln[10 + 14 * j:24 + 14 * j]) for j in range(3)] for ln in lines.splitlines()])
    for name, data in (("lf.dat", txt.encode()), ("crlf.dat", txt.replace("\n", "\r\n").encode())):
        (tmp_path / name).write_bytes(data)
        d = frd.read_dat_blocks(tmp_path / name)
        assert np.array_equal(d["displacements"][0][1], np.arange(1, 201)) and d["displacements"][0][2].tobytes() == want.tobytes()
        assert d["forces"][0][2].tobytes() == want.tobytes()
        assert frd.read_dat_blocks(tmp_path / name, text=frd.read_dat_text(tmp_path / name))["forces"][0][2].tobytes() == want.tobytes()
    (tmp_path / "crcrlf.dat").write_bytes(txt.replace("\n", "\r\r\n").encode())   # CR CR LF: as a text-mode read
    d, ref = frd.read_dat_blocks(tmp_path / "crcrlf.dat"), frd.parse_dat_nodes(frd.read_text(tmp_path / "crcrlf.dat"))
    assert [(t, i.tobytes(), v.tobytes()) for t, i, v in d["forces"]] == [(t, i.tobytes(), v.tobytes()) for t, i, v in ref["forces"]]


def elem_block(rows, nodes):
    out = "    3C                         %d                                     1\n" % len(rows)
    for e in rows:
        out += f" -1{e:>10d}    5    0    1\n -2" + "".join(f"{v:>10d}" for v in nodes[e][:10]) + "\n"
        out += " -2" + "".join(f"{v:>10d}" for v in nodes[e][10:]) + "\n"
    return out + " -3\n"


def test_expansion_of_the_text(tmp_path):
    rng = np.random.default_rng(2)
    nodes = {e: list(rng.integers(1, 5000, 15)) for e in range(1, 6)}
    xyz = rng.normal(size=(7, 3))
    head = "    2C                         7                                     1\n" + "".join(
        f" -1{i + 1:>10d}" + "".join(e125(v) for v in row) + "\n" for i, row in enumerate(xyz)) + " -3\n"
    for rows in ([1, 2, 3, 4, 5], [3, 1, 2, 5, 4]):                         # in order (fast), out of order (by id)
        conn, ids, got = ccs.expansion_of_text(head + elem_block(rows, nodes), 5)
        assert np.array_equal(conn[:, 0], [nodes[e] for e in range(1, 6)]) and conn.shape == (5, 1, 15)
        assert np.array_equal(ids, np.arange(1, 8)) and np.array_equal(got, np.array([[float(e125(v)) for v in r] for r in xyz]))
    with pytest.raises(ccs.DeckError, match="missing or incomplete"):
        ccs.expansion_of_text(head + elem_block([1, 2, 3], nodes), 5)
    with pytest.raises(ccs.DeckError, match="missing or incomplete"):
        ccs.expansion_of_text(head, 5)
    f = tmp_path / "e.frd"
    f.write_text(head + elem_block([1, 2, 3, 4, 5], nodes), encoding="latin-1")
    assert np.array_equal(ccs.expansion(f, 5)[0][:, 0], [nodes[e] for e in range(1, 6)])
