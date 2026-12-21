"""Minimal dependency-free xlsx -> csv reader (shared strings + inline, no formulas)."""
import csv
import re
import sys
import zipfile
import xml.etree.ElementTree as ET

NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"


def col_to_idx(ref):
    m = re.match(r"([A-Z]+)", ref)
    n = 0
    for ch in m.group(1):
        n = n * 26 + (ord(ch) - 64)
    return n - 1


def read_sheet(path, sheet_index=0):
    z = zipfile.ZipFile(path)
    shared = []
    if "xl/sharedStrings.xml" in z.namelist():
        root = ET.fromstring(z.read("xl/sharedStrings.xml"))
        for si in root.findall(f"{NS}si"):
            shared.append("".join(t.text or "" for t in si.iter(f"{NS}t")))
    names = [n for n in z.namelist() if re.match(r"xl/worksheets/sheet\d+\.xml$", n)]
    names.sort(key=lambda s: int(re.search(r"(\d+)", s).group(1)))
    root = ET.fromstring(z.read(names[sheet_index]))
    rows = []
    for row in root.iter(f"{NS}row"):
        cells = {}
        for c in row.findall(f"{NS}c"):
            ref = c.get("r")
            idx = col_to_idx(ref) if ref else len(cells)
            t = c.get("t")
            if t == "inlineStr":
                v = "".join(x.text or "" for x in c.iter(f"{NS}t"))
            else:
                vel = c.find(f"{NS}v")
                v = vel.text if vel is not None else ""
                if t == "s" and v != "":
                    v = shared[int(v)]
            cells[idx] = v
        if cells:
            width = max(cells) + 1
            rows.append([cells.get(i, "") for i in range(width)])
    return rows


if __name__ == "__main__":
    src, dst = sys.argv[1], sys.argv[2]
    si = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    rows = read_sheet(src, si)
    width = max(len(r) for r in rows)
    with open(dst, "w", newline="", encoding="utf8") as fh:
        w = csv.writer(fh)
        for r in rows:
            w.writerow(r + [""] * (width - len(r)))
    print(f"{dst}: {len(rows)} rows x {width} cols")
