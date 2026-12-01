#!/usr/bin/env python3
"""Randomly subsample streamlines from a tractogram (tck), optionally per tract
of a white matter classification (wmc)."""

import json
import os
import re
import sys

import numpy as np
import nibabel as nib


def load_config(path="config.json"):
    with open(path) as f:
        return json.load(f)


def blank(v):
    return v is None or (isinstance(v, str) and v.strip() == "")


def load_classification(path):
    """Return (names, index). Accepts a classification.mat file or a directory containing one."""
    if os.path.isdir(path):
        for cand in ("classification.mat", "classification/classification.mat"):
            if os.path.exists(os.path.join(path, cand)):
                path = os.path.join(path, cand)
                break
        else:
            sys.exit("no classification.mat found in %s" % path)
    from scipy.io import loadmat
    mat = loadmat(path, squeeze_me=True, struct_as_record=False)
    c = mat["classification"]
    names = [str(n) for n in np.atleast_1d(c.names)]
    index = np.atleast_1d(c.index).astype(np.int64).ravel()
    return names, index


def parse_tract_selection(spec, names):
    """spec: comma/space separated tract IDs (1-based) or names. Returns sorted list of IDs."""
    if isinstance(spec, (list, tuple)):
        tokens = [str(t) for t in spec]
    else:
        tokens = [t for t in re.split(r"[,;]", str(spec)) if t.strip()]
    ids = []
    lower = [n.lower() for n in names]
    for tok in tokens:
        tok = tok.strip()
        if tok.isdigit():
            i = int(tok)
            if not 1 <= i <= len(names):
                sys.exit("tract ID %d out of range (1..%d)" % (i, len(names)))
        elif tok.lower() in lower:
            i = lower.index(tok.lower()) + 1
        else:
            sys.exit("unknown tract '%s'. Available: %s" % (tok, ", ".join(names)))
        if i not in ids:
            ids.append(i)
    return sorted(ids)


def n_to_sample(total, n, pct):
    if total == 0:
        return 0
    if n is not None:
        return int(min(n, total))
    return int(min(total, max(1, int(round(total * pct / 100.0)))))


def copy_wmc_extras(src, dst):
    """Copy every file of the input wmc (tract jsons, vtk surfaces, ...) except classification.mat."""
    import shutil
    if not os.path.isdir(src):
        src = os.path.dirname(os.path.abspath(src))
    if os.path.abspath(src) == os.path.abspath(dst):
        sys.exit("output directory 'classification' must differ from the input classification directory")
    os.makedirs(dst, exist_ok=True)
    for root, _, files in os.walk(src):
        rel = os.path.relpath(root, src)
        for f in files:
            if f == "classification.mat" and rel == ".":
                continue
            # per-tract coordinate files are rewritten for the subsample (write_tract_jsons), as is tracts.json
            if rel == "tracts" and (f == "tracts.json" or re.fullmatch(r"\d+\.json", f)):
                continue
            os.makedirs(os.path.join(dst, rel), exist_ok=True)
            shutil.copy2(os.path.join(root, f), os.path.join(dst, rel, f))


def write_tract_jsons(src, dst, names, ids, index, streamlines, rng, max_fibers=1000):
    """Write dst/tracts/<id>.json (visualization coordinates) for the subsampled tractogram.

    ids: selected tract IDs; other tracts are omitted from tracts/ and tracts.json.
    index: tract ID per output streamline; streamlines: the output streamlines.
    Same format as the input wmc: {"name", "color", "coords": [[ (3, N) streamline, ... ]]},
    at most max_fibers streamlines per tract, coordinates in mm rounded to 3 decimals.
    Name/color/filename come from the input tracts/tracts.json when available.
    """
    if not os.path.isdir(src):
        src = os.path.dirname(os.path.abspath(src))
    meta = []
    p = os.path.join(src, "tracts", "tracts.json")
    if os.path.exists(p):
        with open(p) as f:
            meta = json.load(f)
    colors = np.random.RandomState(0).rand(len(names), 3)
    tdir = os.path.join(dst, "tracts")
    os.makedirs(tdir, exist_ok=True)
    entries = []
    for i, name in enumerate(names, start=1):
        if i not in ids:
            continue
        m = meta[i - 1] if i - 1 < len(meta) else {}
        color = m.get("color", [round(float(c), 6) for c in colors[i - 1]])
        fname = m.get("filename", "%d.json" % i)
        members = np.where(index == i)[0]
        if len(members) > max_fibers:
            members = np.sort(rng.choice(members, max_fibers, replace=False))
        coords = [np.round(streamlines[j].T, 3).tolist() for j in members]
        with open(os.path.join(tdir, fname), "w") as f:
            json.dump({"name": name, "color": color, "coords": [coords]}, f)
        entries.append({"name": name, "color": color, "filename": fname})
    with open(os.path.join(tdir, "tracts.json"), "w") as f:
        json.dump(entries, f)


def save_tck(streamlines, path, header=None):
    tg = nib.streamlines.Tractogram(streamlines, affine_to_rasmm=np.eye(4))
    nib.streamlines.save(nib.streamlines.TckFile(tg, header=header), path)


def main():
    cfg = load_config(sys.argv[1] if len(sys.argv) > 1 else "config.json")

    n = None if blank(cfg.get("n_streamlines")) else int(cfg["n_streamlines"])
    pct = None if blank(cfg.get("percentage")) else float(cfg["percentage"])
    if n is not None and n <= 0:
        n = None
    if pct is not None and pct <= 0:
        pct = None
    if n is None and pct is None:
        sys.exit("specify n_streamlines or percentage")
    if n is not None and pct is not None:
        print("both n_streamlines and percentage given; using n_streamlines")
        pct = None
    if pct is not None and pct > 100:
        sys.exit("percentage must be <= 100")

    seed = cfg.get("seed")
    rng = np.random.RandomState(None if blank(seed) else int(seed))

    print("loading %s" % cfg["track"])
    tf = nib.streamlines.load(cfg["track"])
    streamlines = tf.streamlines
    total = len(streamlines)
    print("%d streamlines" % total)

    groups = []  # (name, original indices, selected indices)
    wmc = cfg.get("classification")
    if blank(wmc):
        idx = np.arange(total)
        k = n_to_sample(total, n, pct)
        sel = np.sort(rng.choice(idx, k, replace=False)) if k else idx[:0]
        groups.append(("all", idx, sel))
    else:
        names, index = load_classification(wmc)
        if len(index) != total:
            sys.exit("classification has %d entries but tractogram has %d streamlines"
                     % (len(index), total))
        sel_spec = cfg.get("tracts")
        ids = parse_tract_selection(sel_spec, names) if not blank(sel_spec) \
            else list(range(1, len(names) + 1))
        # group streamline indices by tract once (O(N log N)) instead of one scan per tract
        order = np.argsort(index, kind="stable")
        bounds = np.searchsorted(index[order], np.arange(len(names) + 2))
        for i in ids:
            idx = order[bounds[i]:bounds[i + 1]]
            k = n_to_sample(len(idx), n, pct)
            sel = np.sort(rng.choice(idx, k, replace=False)) if k else idx[:0]
            groups.append((names[i - 1], idx, sel))
            print("tract %d %s: %d -> %d" % (i, names[i - 1], len(idx), k))

    all_sel = np.sort(np.concatenate([g[2] for g in groups])).astype(np.int64)
    outdir = "subsampled_track"
    os.makedirs(outdir, exist_ok=True)
    save_tck(streamlines[all_sel], os.path.join(outdir, "track.tck"))
    print("wrote %d streamlines to %s/track.tck" % (len(all_sel), outdir))

    # new classification for the subsampled tractogram: same tract names/IDs as the input,
    # one entry per output streamline (0 = not in any selected tract, impossible here unless
    # the input had unclassified streamlines, which are only kept when no tract selection applies)
    if not blank(wmc):
        from scipy.io import savemat
        new_index = index[all_sel].astype(np.uint8 if len(names) < 256 else np.uint16)
        # streamlines of unselected tracts are never sampled, so they don't appear
        copy_wmc_extras(wmc, "classification")
        savemat(os.path.join("classification", "classification.mat"), {
            "classification": {"names": np.array(names, dtype=object), "index": new_index}})
        print("wrote classification/classification.mat")
        write_tract_jsons(wmc, "classification", names, ids, index[all_sel], streamlines[all_sel], rng)
        print("wrote classification/tracts/*.json")

    with open(os.path.join(outdir, "summary.json"), "w") as f:
        json.dump({
            "total_input": total,
            "total_output": int(len(all_sel)),
            "seed": None if blank(seed) else int(seed),
            "tracts": [{"name": g[0], "input": int(len(g[1])), "output": int(len(g[2]))}
                       for g in groups],
        }, f, indent=1)

    if cfg.get("save_per_tract") and not blank(wmc):
        os.makedirs("tracts_tck", exist_ok=True)
        for name, _, sel in groups:
            if len(sel):
                save_tck(streamlines[sel], os.path.join("tracts_tck", name + ".tck"))


if __name__ == "__main__":
    main()
