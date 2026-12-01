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
