# -*- coding: utf-8 -*-
"""Run by `abaqus python odb_extract.py <job>.odb <out>.npz` (Python 2.7 of Abaqus 6.14, its numpy): the results of an
odb written by `feab_abaqus.inp` as numpy arrays, nodes in the order of the node labels (label - 1 = FEAB node).

Per step i (0-based) of the odb:
- static (perturbation): s{i}_U (n, 3), s{i}_RF (n, 3), s{i}_S (n, 6) = the element-nodal stresses (extrapolated from the
  integration points by Abaqus) averaged over the elements at a node, order S11 S22 S33 S12 S13 S23;
- frequency: s{i}_freq (k,) Hz, s{i}_eig (k,) (rad/s)^2, s{i}_shapes (n, 3, k);
- heat transfer: s{i}_time (f,) s, s{i}_NT (n, f), s{i}_RFL (n,) at the last frame.
`names` = the step names, `kinds` = 'static' | 'frequency' | 'heat'. Not part of FEAB's own Python (no f-strings)."""
import sys

import numpy as np
from odbAccess import openOdb
from abaqusConstants import ELEMENT_NODAL


def _blocks(field):
    """(node labels, data (k, ncomp)) of a field in numpy blocks (bulkDataBlocks: no Python object per value), or None
    when this Abaqus has none."""
    try:
        bl = field.bulkDataBlocks
    except AttributeError:
        return None
    if not len(bl):
        return np.zeros(0, int), np.zeros((0, 1))
    lab = np.concatenate([np.asarray(b.nodeLabels, int) for b in bl])
    dat = np.concatenate([np.asarray(b.data, float).reshape(len(b.nodeLabels), -1) for b in bl])
    return lab, dat


def nodal(field, n, ncomp):
    out = np.zeros((n, ncomp))
    b = _blocks(field)
    if b is not None:
        out[b[0] - 1, :] = b[1][:, :ncomp]
        return out
    for v in field.values:
        out[v.nodeLabel - 1, :] = v.data[:ncomp] if ncomp > 1 else v.data
    return out


def averaged(field, n, ncomp):
    acc = np.zeros((n, ncomp))
    cnt = np.zeros(n)
    sub = field.getSubset(position=ELEMENT_NODAL)
    b = _blocks(sub)
    if b is not None:
        for c in range(ncomp):
            acc[:, c] = np.bincount(b[0] - 1, weights=b[1][:, c], minlength=n)[:n]
        cnt = np.bincount(b[0] - 1, minlength=n)[:n].astype(float)
    else:
        for v in sub.values:
            acc[v.nodeLabel - 1, :] += v.data[:ncomp]
            cnt[v.nodeLabel - 1] += 1
    cnt[cnt == 0] = 1
    return acc / cnt[:, None]


def element_means(field):
    """(labels, values) of an element output: the mean over the integration points of every element."""
    acc = {}
    for v in field.values:
        d = np.atleast_1d(np.array(v.data, float))
        if v.elementLabel in acc:
            acc[v.elementLabel][0] += d
            acc[v.elementLabel][1] += 1
        else:
            acc[v.elementLabel] = [d.copy(), 1]
    labels = sorted(acc)
    width = max(len(acc[k][0]) for k in labels) if labels else 0
    out = np.zeros((len(labels), width))
    for r, k in enumerate(labels):
        out[r, :len(acc[k][0])] = acc[k][0] / acc[k][1]
    return np.array(labels), out


def main(path, out):
    odb = openOdb(path, readOnly=True)
    inst = odb.rootAssembly.instances.values()[0]
    n = max(nd.label for nd in inst.nodes)
    arrays = {}
    names, kinds = [], []
    for i, (name, step) in enumerate(odb.steps.items()):
        names.append(name)
        proc = str(step.procedure)
        frames = step.frames
        if "FREQUENCY" in proc.upper():
            kinds.append("frequency")
            modes = [f for f in frames if "Mode" in f.description]
            arrays["s%d_freq" % i] = np.array([f.frequency for f in modes])
            arrays["s%d_eig" % i] = np.array([float(f.description.split("EigVal =")[1].split()[0]) if "EigVal" in f.description
                                              else (2 * np.pi * f.frequency) ** 2 for f in modes])
            arrays["s%d_shapes" % i] = np.dstack([nodal(f.fieldOutputs["U"], n, 3) for f in modes]) if modes \
                else np.zeros((n, 3, 0))
            if modes and "UR" in modes[0].fieldOutputs.keys():
                arrays["s%d_rshapes" % i] = np.dstack([nodal(f.fieldOutputs["UR"], n, 3) for f in modes])
        elif "HEAT" in proc.upper():
            kinds.append("heat")
            arrays["s%d_time" % i] = np.array([f.frameValue for f in frames])
            arrays["s%d_NT" % i] = np.column_stack([nodal(f.fieldOutputs["NT11"], n, 1)[:, 0] for f in frames])
            last = frames[-1]
            arrays["s%d_RFL" % i] = nodal(last.fieldOutputs["RFL11"], n, 1)[:, 0] if "RFL11" in last.fieldOutputs.keys() \
                else np.zeros(n)
        elif "BUCKLE" in proc.upper():
            kinds.append("buckle")
            modes = [f for f in frames if "EigenValue" in f.description]
            arrays["s%d_eig" % i] = np.array([float(f.description.split("EigenValue =")[1].split()[0]) for f in modes])
            arrays["s%d_shapes" % i] = np.dstack([nodal(f.fieldOutputs["U"], n, 3) for f in modes]) if modes \
                else np.zeros((n, 3, 0))
        else:
            kinds.append("static")
            last = frames[-1]
            fo = last.fieldOutputs
            keys = fo.keys()
            arrays["s%d_U" % i] = nodal(fo["U"], n, 3)
            arrays["s%d_RF" % i] = nodal(fo["RF"], n, 3)
            for key in ("UR", "RM"):
                if key in keys:
                    arrays["s%d_%s" % (i, key)] = nodal(fo[key], n, 3)
            if "S" in keys and not ("SF" in keys):
                arrays["s%d_S" % i] = averaged(fo["S"], n, 6)
            for key in ("SF", "SM", "S"):
                if key in keys and ("SF" in keys):
                    lab, val = element_means(fo[key])
                    arrays["s%d_e%s_labels" % (i, key)] = lab
                    arrays["s%d_e%s" % (i, key)] = val
    arrays["names"] = np.array(names)
    arrays["kinds"] = np.array(kinds)
    arrays["n_nodes"] = np.array([n])
    np.savez(out, **arrays)
    odb.close()


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
