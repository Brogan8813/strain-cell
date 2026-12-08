"""Read PSI MusrRoot (.root) files: the decay histogram of every detector and the RunHeader record
(run number, sample temperature and field, time resolution, t0 bin of every detector).
Works for TFolder and TDirectory files (header strings are read straight from the record)."""
import re
from pathlib import Path

import numpy as np
import uproot

TO_GAUSS = {"g": 1.0, "oe": 1.0, "kg": 1e3, "mt": 10.0, "t": 1e4}
NUM = r"([-+]?\d+\.?\d*(?:[eE][-+]?\d+)?)"


def _name(o):
    try:
        return o.member("fName")
    except Exception:
        return ""


def _children(obj):
    cls = getattr(obj, "classname", "")
    if isinstance(obj, str) or cls.startswith("TH") or cls == "TObjString":
        return []
    if isinstance(obj, uproot.reading.ReadOnlyDirectory):
        return [(k.split(";")[0], obj[k]) for k in obj.keys(recursive=False, cycle=False)]
    for member in ("fFolders", "fObjects"):
        try:
            return [(_name(c), c) for c in obj.member(member)]
        except Exception:
            pass
    if cls in ("TList", "THashList", "TObjArray", "TOrdCollection"):
        try:
            return [(_name(c), c) for c in obj]
        except Exception:
            pass
    return []


def walk(obj, path=""):
    kids = _children(obj)
    if not kids:
        yield path, obj
        return
    for name, child in kids:
        yield from walk(child, f"{path}/{name}" if path else name)


def header_strings(f):
    """All printable strings inside the RunHeader record(s), in file order."""
    out = []
    cn = f.classnames()
    for k in f.keys(recursive=True, cycle=False):
        if "runheader" not in k.lower() and cn.get(k) != "TObjString":
            continue
        try:
            chunk, _ = f.key(k).get_uncompressed_chunk_cursor()
            raw = bytes(np.asarray(chunk.raw_data, dtype=np.uint8))
        except Exception:
            continue
        out += [s.decode("latin-1") for s in re.findall(rb"[\x20-\x7e]{3,}", raw)]
    return out


def parse_header(strings):
    h = {"t0": {}}
    rec, recs = None, []
    for s in strings:
        if (m := re.search(r"Run Number\s*:\s*(\d+)", s)) and "run" not in h:
            h["run"] = m.group(1)
        if (m := re.search(r"Time Resolution\s*:\s*" + NUM + r"\s*([a-zA-Z]*)", s)) and "res" not in h:
            h["res"] = float(m.group(1)) * {"ps": 1e-3, "us": 1e3, "mus": 1e3}.get(m.group(2).lower(), 1.0)  # ns
        if (m := re.search(r"Sample Temperature\s*:\s*" + NUM + r"(?:\s*\+-\s*" + NUM + r")?\s*([a-zA-Z]*)", s)) \
                and "T" not in h:
            h["T"], h["Tunit"] = float(m.group(1)), m.group(3) or "K"
        if (m := re.search(r"Sample Magnetic Field\s*:\s*" + NUM + r"(?:\s*\+-\s*" + NUM + r")?\s*([a-zA-Z]*)", s)) \
                and "B" not in h:
            h["B"], h["Bunit"] = float(m.group(1)), m.group(3) or "G"
        # detector blocks: "DetectorNNN", "Histo Number: n", "Time Zero Bin: x"
        if m := re.fullmatch(r".?Detector(\d{3})", s):
            rec = {"det": int(m.group(1))}
            recs.append(rec)
        if m := re.search(r"Histo Number\s*:\s*(\d+)", s):
            if rec is None or "hn" in rec:
                rec = {}
                recs.append(rec)
            rec["hn"] = int(m.group(1))
        if m := re.search(r"Time Zero Bin\s*:\s*" + NUM, s):
            if rec is None or "t0" in rec:
                rec = {}
                recs.append(rec)
            rec["t0"] = float(m.group(1))
    for i, r in enumerate(recs):
        if "t0" in r:
            h["t0"][r.get("hn", r.get("det", i + 1))] = r["t0"]
    return h


def load_run(path, pattern=r"hDecay(\d+)$"):
    """{'path', 'name', 'run', 'B0' (G, from the header), 'T' (K), 'res' (ns), 't0' {det: bin}, 'hists' {det: counts}}"""
    f = uproot.open(str(path))
    hists = {}
    for p, obj in walk(f):
        if getattr(obj, "classname", "").startswith("TH1"):
            m = re.search(pattern, p.split("/")[-1])
            if m:
                hists[int(m.group(1))] = obj.values(flow=False).astype(float)
    if not hists:
        raise ValueError(f"{path}: no histograms matching {pattern!r}")
    h = parse_header(header_strings(f))
    B0 = h["B"] * TO_GAUSS.get(h.get("Bunit", "G").lower(), 1.0) if "B" in h else None
    T = h.get("T")
    if T is not None and h.get("Tunit", "K").lower() == "mk":
        T *= 1e-3
    return {"path": str(path), "name": Path(path).name, "run": int(h.get("run", 0)), "B0": B0, "T": T,
            "res": h.get("res"), "t0": h["t0"], "hists": hists}
