"""Reader for PSI MusrRoot (.root) files from HAL-9500, using uproot only (no ROOT install needed).

Layout found by inspecting deltat_tdc_hifi_2026_1768.root (written by WriteMusrRoot.cpp v1.16, the
TFolder flavour of MusrRoot); see inspect_root.py, which prints this for any file:

  histos/DecayAnaModule/hDecayNNN   TH1F, 409601 bins with x in [-0.5, 409600.5], so values()[i] is the
                                    bin whose centre is i: the same index musrfit uses for t0/data ranges.
      hDecay001 = MV  veto counter ("Special Type: Junk") -> never a positron detector
      hDecay002..009 = F1..F8 positron counters (a ring around the beam/field axis)
  histos/SCAnaModule/...            slow-control histograms (temperature, rates vs run time)
  RunHeader/RunInfo                 TObjString "NNN - Key: Value -@type"   (run, T, B, time resolution, ...)
  RunHeader/DetectorInfo/DetectorNNN  Name, Histo Number, Histo Length, Time Zero Bin, First/Last Good Bin
  RunHeader/RunSummary, RunLog      free text from the DAQ

The newer TDirectory flavour of MusrRoot has the same names as keys; _children() handles both.
"""
from __future__ import annotations

import glob
import os
import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import uproot

TO_TESLA = {"t": 1.0, "kg": 0.1, "g": 1e-4, "oe": 1e-4, "mt": 1e-3}
NUM = r"([-+]?\d+(?:\.\d*)?(?:[eE][-+]?\d+)?)"


# ----------------------------------------------------------------------------------------------- tree walking
def _name(obj) -> str:
    try:
        return str(obj.member("fName"))
    except Exception:
        return ""


def _children(obj):
    """(name, child) pairs of a TFolder / TObjArray / TList / TDirectory; [] for leaves."""
    if isinstance(obj, uproot.reading.ReadOnlyDirectory):
        return [(k.split(";")[0], obj[k]) for k in obj.keys(recursive=False, cycle=False)]
    cls = getattr(obj, "classname", "")
    if cls.startswith("TH") or cls == "TObjString":
        return []
    if cls == "TFolder":
        return [(_name(c), c) for c in obj.member("fFolders")]
    if cls in ("TList", "THashList", "TObjArray", "TOrdCollection"):
        return [(_name(c), c) for c in obj]
    return []


def walk(obj, path: str = ""):
    """Yield (path, leaf) for every leaf below obj."""
    kids = _children(obj)
    if not kids:
        yield path, obj
        return
    for name, child in kids:
        yield from walk(child, f"{path}/{name}" if path else name)


def find(obj, name: str):
    """First container or leaf called `name` anywhere below obj (breadth first)."""
    queue = list(_children(obj))
    while queue:
        n, o = queue.pop(0)
        if n == name:
            return o
        queue += _children(o)
    return None


def strings(container) -> list[str]:
    """All TObjString texts in a container, in file order."""
    return [str(o) for _, o in walk(container) if getattr(o, "classname", "") == "TObjString"]


# ----------------------------------------------------------------------------------------------- header parsing
_LINE = re.compile(r"^\s*\d+\s*-\s*(?P<key>[^:]+?)\s*:\s*(?P<val>.*?)\s*-@\d+\s*$")


def parse_info_line(s: str):
    """'019 - Sample Temperature: 0.6000 +- 0.0007 K; SP: 0.6 -@3' -> ('Sample Temperature', '0.6000 +- 0.0007 K; SP: 0.6')"""
    m = _LINE.match(s)
    return (m["key"], m["val"]) if m else (None, None)


def parse_quantity(val: str):
    """'0.6000 +- 0.0007 K; ...' -> (0.6, 0.0007, 'K');  '65000 G; ...' -> (65000.0, None, 'G')."""
    m = re.match(r"\s*" + NUM + r"(?:\s*\+-\s*" + NUM + r")?\s*([A-Za-z]*)", val or "")
    if not m:
        return None, None, ""
    return float(m[1]), (float(m[2]) if m[2] else None), m[3]


@dataclass
class Detector:
    name: str
    histo: int                  # 'Histo Number' (= musrfit 'forward' index)
    t0: float                   # header 'Time Zero Bin'
    fgb: int                    # header 'First Good Bin'
    lgb: int                    # header 'Last Good Bin'
    junk: bool                  # 'Special Type: Junk' (veto)
    counts: np.ndarray = field(repr=False, default=None)


@dataclass
class Run:
    path: str
    run: int
    title: str
    sample: str
    T: float | None             # K
    T_err: float | None
    B0: float | None            # T, the header field (magnet set point, not the true field)
    bin_ns: float               # time bin width
    start: str
    stop: str
    detectors: list[Detector]
    info: dict                  # every RunInfo key -> raw value string

    def det(self, name: str) -> Detector:
        return next(d for d in self.detectors if d.name == name)


def read_header(f) -> tuple[dict, list[dict]]:
    """RunInfo key->value, and one dict per DetectorNNN entry (keys as in the file)."""
    hdr = f["RunHeader"] if "RunHeader" in f else find(f, "RunHeader")
    if hdr is None:
        raise ValueError("no RunHeader folder/directory: not a MusrRoot file?")
    info = {}
    for s in strings(find(hdr, "RunInfo") or hdr):
        k, v = parse_info_line(s)
        if k and k not in info:
            info[k] = v
    dets = []
    det_info = find(hdr, "DetectorInfo")
    for name, d in _children(det_info) if det_info is not None else []:
        rec = {"_entry": name}
        for s in strings(d):
            k, v = parse_info_line(s)
            if k:
                rec[k] = v
        dets.append(rec)
    return info, dets


def load_run(path) -> Run:
    """Read one MusrRoot file: header + every decay histogram listed in DetectorInfo."""
    path = str(path)
    f = uproot.open(path)
    info, det_recs = read_header(f)

    histos = {}
    hroot = f["histos"] if "histos" in f else f
    dam = find(hroot, "DecayAnaModule") or hroot
    for p, obj in walk(dam):
        m = re.search(r"hDecay(\d+)$", p)
        if m and getattr(obj, "classname", "").startswith("TH1"):
            histos[int(m[1])] = obj.values(flow=False).astype(np.float64)
    if not histos:
        raise ValueError(f"{path}: no hDecayNNN histograms found")

    dets = []
    for r in det_recs:
        hn = int(parse_quantity(r.get("Histo Number"))[0])
        dets.append(Detector(
            name=r.get("Name", r["_entry"]).strip(), histo=hn,
            t0=parse_quantity(r.get("Time Zero Bin"))[0],
            fgb=int(parse_quantity(r.get("First Good Bin"))[0]),
            lgb=int(parse_quantity(r.get("Last Good Bin"))[0]),
            junk="junk" in r.get("Special Type", "").lower(),
            counts=histos.get(hn)))

    res, _, res_unit = parse_quantity(info.get("Time Resolution"))
    bin_ns = res * {"ps": 1e-3, "ns": 1.0, "us": 1e3}.get(res_unit.lower(), 1.0)

    T, T_err, T_unit = parse_quantity(info.get("Sample Temperature"))
    if T is not None and T_unit.lower() == "mk":
        T, T_err = T * 1e-3, (T_err * 1e-3 if T_err is not None else None)
    B, _, B_unit = parse_quantity(info.get("Sample Magnetic Field"))
    B0 = B * TO_TESLA.get(B_unit.lower(), 1e-4) if B is not None else None

    return Run(path=path, run=int(parse_quantity(info.get("Run Number"))[0] or 0),
               title=info.get("Run Title", ""), sample=info.get("Sample Name", ""),
               T=T, T_err=T_err, B0=B0, bin_ns=bin_ns,
               start=info.get("Run Start Time", ""), stop=info.get("Run Stop Time", ""),
               detectors=dets, info=info)


def find_run_file(run, data_dir=".", pattern="*_{run:04d}.root") -> Path:
    """RUN may be a path, or a run number matched with `pattern` inside data_dir."""
    if os.path.isfile(str(run)):
        return Path(run)
    hits = sorted(glob.glob(os.path.join(str(data_dir), pattern.format(run=int(run)))))
    if not hits:
        raise FileNotFoundError(f"run {run}: nothing matches {pattern.format(run=int(run))!r} in {data_dir}")
    if len(hits) > 1:
        raise FileNotFoundError(f"run {run}: several files match: {hits}")
    return Path(hits[0])


# ----------------------------------------------------------------------------------------------- structure dump
def describe(path, max_children: int = 40) -> str:
    """Text tree of a MusrRoot file plus the parsed header: what inspect_root.py prints."""
    f = uproot.open(str(path))
    out = [f"file: {path}", f"top-level keys: {f.keys(recursive=False)}", ""]

    def rec(obj, name, depth):
        cls = getattr(obj, "classname", type(obj).__name__)
        line = "  " * depth + f"{name}  <{cls}>"
        if cls.startswith("TH1"):
            ax = obj.axis()
            v = obj.values(flow=False)
            line += f"  bins={len(v)} x=[{ax.low}, {ax.high}] sum={v.sum():.0f}  '{obj.member('fTitle')}'"
        elif cls == "TObjString":
            line += f"  {str(obj)!r}"
        kids = _children(obj)
        if name in ("RunSummary", "RunLog"):          # DAQ free text: count only
            out.append(line + f"  ({len(kids)} text lines, not shown)")
            return
        out.append(line)
        shown = kids if len(kids) <= max_children else kids[:max_children]
        for n, k in shown:
            rec(k, n, depth + 1)
        if len(kids) > len(shown):
            out.append("  " * (depth + 1) + f"... {len(kids) - len(shown)} more")

    for k in f.keys(recursive=False, cycle=False):
        rec(f[k], k.split(";")[0], 0)

    r = load_run(path)
    out += ["", "parsed header:",
            f"  run {r.run}   title '{r.title}'   sample '{r.sample}'",
            f"  T = {r.T} +- {r.T_err} K    B0 (header) = {r.B0} T    bin width = {r.bin_ns} ns",
            f"  start {r.start}   stop {r.stop}",
            f"  {len(r.detectors)} detectors ({sum(not d.junk for d in r.detectors)} positron, "
            f"{sum(d.junk for d in r.detectors)} junk/veto):"]
    for d in r.detectors:
        n = 0 if d.counts is None else d.counts.sum()
        out.append(f"    {d.name:4s} histo {d.histo}  t0 {d.t0:9.1f}  fgb {d.fgb}  lgb {d.lgb}  counts {n:12.0f}"
                   + ("   <- junk (excluded)" if d.junk else ""))
    return "\n".join(out)
