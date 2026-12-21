"""Draw the dimension-free thresholds. Uses the exact enclosures in check_universal.py."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from check_universal import curve,root_bounds
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor

def draw():
    graph=canvas.Canvas("curve.pdf",pagesize=(440,138),invariant=1)
    graph.setTitle("Worst-channel errors at fixed pure-bit budgets")
    ink=HexColor("#132C47")
    teal=HexColor("#006B63")
    muted=HexColor("#466174")
    pale=HexColor("#CBD8DF")
    x=lambda j:44+53*j
    y=lambda a:28+160*a
    graph.setStrokeColor(pale)
    graph.setFillColor(muted)
    graph.setFont("Helvetica",8.2)
    for j in range(4):
        graph.setLineWidth(.6)
        graph.line(36,y(j/5),422,y(j/5))
        graph.drawRightString(29,y(j/5)-3,f"{j/5:.1f}")
    vals=[float(root_bounds(1-curve(2**w)[0]**2)[0]) for w in range(8)]
    graph.setStrokeColor(teal)
    graph.setLineWidth(1.5)
    graph.setLineCap(1)
    for i in range(7):
        graph.line(x(i),y(vals[i]),x(i+1),y(vals[i+1]))
    for i,a in enumerate(vals):
        graph.setFillColor(teal)
        graph.circle(x(i),y(a),2.7,fill=True,stroke=False)
        graph.setFillColor(ink)
        graph.setFont("Helvetica-Bold",8.8)
        graph.drawCentredString(x(i)+6,y(a)+5.4,f"{a:.4f}")
        graph.setFont("Helvetica",8.4)
        graph.drawCentredString(x(i),15,str(i))
    graph.setFillColor(muted)
    graph.setFont("Helvetica",8.4)
    graph.drawCentredString(226,2,"Pure work qubits")
    graph.drawRightString(422,129,"Supremum of infimal purified error")
    graph.showPage()
    graph.save()

if __name__=="__main__":
    draw()
