"""Independent vector PDF fixtures: source text, aspect ratio, bounds, no overlap."""
import json, subprocess, sys, tempfile
from pathlib import Path
from pypdf import PdfReader
from reportlab.pdfgen import canvas
script=Path(__file__).with_name("assemble_figure.py")
if not script.exists(): script=Path(__file__).resolve().parents[2]/"gallery/FigureAssembly/assemble_figure.py"
with tempfile.TemporaryDirectory() as temp:
    t=Path(temp)
    for name,sz in [("first",(360,180)),("second",(180,300))]:
        c=canvas.Canvas(str(t/(name+".pdf")),pagesize=sz)
        c.setFont("Helvetica",12); c.drawString(25,sz[1]-30,"SOURCE "+name)
        c.line(25,35,sz[0]-25,sz[1]-55); c.save()
    schema={"page_mm":[180,130],"figure_note":"SYNTHETIC VECTOR TEST","panels":[
            {"label":"A","file":"first.pdf","rect_mm":[5,11,90,110]},
            {"label":"B","file":"second.pdf","rect_mm":[97,11,78,110]}]}
    layout=t/"layout.json"; layout.write_text(json.dumps(schema))
    out=t/"out"
    cmd=[sys.executable,str(script),"--layout",str(layout),"--input-dir",str(t),"--out",str(out)]
    subprocess.run(cmd,check=True)
    read=PdfReader(out/"Figure_Combined.pdf"); assert len(read.pages)==1
    txt=read.pages[0].extract_text()
    assert "SOURCE first" in txt and "SOURCE second" in txt and "SYNTHETIC VECTOR TEST" in txt
    assert abs(float(read.pages[0].mediabox.width)-180*72/25.4)<.01
    manifest=json.loads((out/"assembly_manifest.json").read_text())
    assert abs(manifest["panels"][0]["content_mm"][0]/manifest["panels"][0]["content_mm"][1]-2)<1e-9
    assert abs(manifest["panels"][1]["content_mm"][0]/manifest["panels"][1]["content_mm"][1]-.6)<1e-9
    schema["panels"][1]["rect_mm"]=[50,11,78,110]; layout.write_text(json.dumps(schema))
    bad=subprocess.run(cmd[:-1]+[str(t/"bad")],capture_output=True,text=True)
    assert bad.returncode!=0 and "overlaps" in bad.stderr
    if len(sys.argv)>1:
        import shutil
        shutil.copytree(out,sys.argv[1])
    print("PASS vector text preserved, page sizes, aspect ratios, overlap rejection")
