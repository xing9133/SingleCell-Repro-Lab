"""Assemble existing one-page PDF panels without rasterizing or cropping them.
Layout is explicit millimeters from upper left. No analysis, image modification or auto layout.
"""
import argparse
import hashlib
import io
import json
import math
from pathlib import Path
from pypdf import PdfReader, PdfWriter, Transformation
from reportlab.pdfgen import canvas

MM=72/25.4


def overlaps(a,b):
    return a[0]<b[0]+b[2] and b[0]<a[0]+a[2] and a[1]<b[1]+b[3] and b[1]<a[1]+a[3]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--layout",required=True)
    p.add_argument("--input-dir",required=True)
    p.add_argument("--out",required=True)
    args=p.parse_args()
    cfg=json.loads(Path(args.layout).read_text(encoding="utf-8"))
    width,height=map(float,cfg["page_mm"])
    if not all(math.isfinite(v) for v in (width,height)) or width<=0 or height<=0: raise ValueError("Invalid page dimensions")
    label_pt=float(cfg.get("label_pt",11)); heading=str(cfg.get("figure_note",""))
    if not math.isfinite(label_pt) or label_pt<=0: raise ValueError("Invalid label font size")
    panels=cfg["panels"]
    if not panels: raise ValueError("No panels")
    labels=[str(q["label"]) for q in panels]
    if len(set(labels))!=len(labels): raise ValueError("Duplicate panel labels")
    out=Path(args.out); out.mkdir(parents=True,exist_ok=True)
    if any(out.iterdir()): raise ValueError("Choose an empty output directory")
    writer=PdfWriter()
    page=writer.add_blank_page(width*MM,height*MM)
    label_stream=io.BytesIO()
    layer=canvas.Canvas(label_stream,pagesize=(width*MM,height*MM))
    layer.setFont("Helvetica-Bold",label_pt)
    if heading:
        layer.setFont("Helvetica",8)
        if layer.stringWidth(heading,"Helvetica",8)>width*MM-12*MM:
            raise ValueError("Figure note too long; use concise note")
        layer.drawString(6*MM,(height-6)*MM,heading)
        layer.setFont("Helvetica-Bold",label_pt)
    placed=[]; report=[]
    root=Path(args.input_dir).resolve()
    for panel in panels:
        x,y,w,h=map(float,panel["rect_mm"])
        if not all(math.isfinite(v) for v in (x,y,w,h)) or min(w,h)<=0 or x<0 or y<0 or x+w>width+1e-7 or y+h>height+1e-7:
            raise ValueError(f"Panel outside page: {panel['label']}")
        if heading and y<9:
            raise ValueError("Top figure note overlaps panel; reserve at least 9 mm")
        if any(overlaps((x,y,w,h),b) for b in placed):
            raise ValueError(f"Panel rectangle overlaps another panel: {panel['label']}")
        placed.append((x,y,w,h))
        source=(root/panel["file"]).resolve()
        if not source.is_relative_to(root) or source.suffix.lower()!=".pdf":
            raise ValueError("Only PDF input paths within input-dir")
        reader=PdfReader(str(source))
        if len(reader.pages)!=1:
            raise ValueError(f"Input must have exactly one page: {source.name}")
        src=reader.pages[0]
        if src.rotation: src.transfer_rotation_to_content()
        box=src.cropbox
        sw,sh=float(box.width),float(box.height)
        if sw<=0 or sh<=0: raise ValueError("Invalid PDF crop box")
        # Panel labels consume their own top line, not placed over axes or legends.
        label_space=max(5,label_pt/MM+1.8)
        if h<=label_space: raise ValueError("Panel too short for label and source")
        fit_w,fit_h=w*MM,(h-label_space)*MM
        scale=min(fit_w/sw,fit_h/sh)
        dx=x*MM+(fit_w-sw*scale)/2
        dy=(height-y-label_space)*MM-sh*scale  # align content just below panel label
        transform=Transformation().translate(-float(box.left),-float(box.bottom)).scale(scale).translate(dx,dy)
        page.merge_transformed_page(src,transform,expand=False)
        layer.drawString(x*MM,(height-y)*MM-label_pt,str(panel["label"]))
        report.append({"label":panel["label"],"source":panel["file"],"sha256":hashlib.sha256(source.read_bytes()).hexdigest(),
                       "rect_mm":[x,y,w,h],"scale":scale,"content_mm":[sw*scale/MM,sh*scale/MM],
                       "warning":"Check final text size (scale < 0.75); regenerate source plot if needed" if scale<.75 else ""})
    layer.save(); label_stream.seek(0)
    page.merge_page(PdfReader(label_stream).pages[0])
    writer.add_metadata({"/Title":cfg.get("title","Assembled Figure"),"/Subject":"Existing PDF panels; no new inference"})
    with (out/"Figure_Combined.pdf").open("wb") as f: writer.write(f)
    (out/"assembly_manifest.json").write_text(json.dumps({"page_mm":[width,height],"figure_note":heading,"panels":report},indent=2),encoding="utf-8")
    for item in report:
        if item["warning"]: print(item["label"],item["warning"])


if __name__=="__main__":
    main()
