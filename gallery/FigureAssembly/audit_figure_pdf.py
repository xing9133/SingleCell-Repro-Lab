"""独立检查 PDF 物理尺寸、实际文字字号和页边界；不能替代视觉验收。"""
import argparse
import json
import statistics
from pathlib import Path
import fitz

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("pdf")
p.add_argument("--min-pt", type=float, default=7)
p.add_argument("--width-mm", type=float, default=190)
p.add_argument("--height-mm", type=float, default=280)
p.add_argument("--out", required=True)
a = p.parse_args()
doc = fitz.open(a.pdf)
if len(doc) != 1:
    raise ValueError("Expected one page")
page = doc[0]
spans = [s for b in page.get_text("dict")["blocks"] if "lines" in b
         for l in b["lines"] for s in l["spans"] if s["text"].strip()]
if not spans:
    raise ValueError("No extractable text")
sizes = [s["size"] for s in spans]
small = [{"text":s["text"], "pt":s["size"]} for s in spans if s["size"] < a.min_pt-.02]
outside = [s["text"] for s in spans if not page.rect.contains(fitz.Rect(s["bbox"]))]
mm = [page.rect.width*25.4/72, page.rect.height*25.4/72]
size_ok = abs(mm[0]-a.width_mm)<.1 and abs(mm[1]-a.height_mm)<.1
report = {"page_mm":mm, "size_ok":size_ok, "text_spans":len(spans),
          "minimum_pt":min(sizes), "median_pt":statistics.median(sizes),
          "minimum_target_pt":a.min_pt, "small_text":small, "outside_page":outside,
          "pass":size_ok and not small and not outside,
          "limitation":"Extractable text only; no proof of absence of overlaps or graphical clipping."}
Path(a.out).write_text(json.dumps(report,indent=2),encoding="utf-8")
print(json.dumps(report,indent=2))
if not report["pass"]:
    raise SystemExit(1)
