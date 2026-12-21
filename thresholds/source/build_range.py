"""Redraw the schematic comparison of the two promises with ReportLab."""
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor

c = Canvas("promises.pdf", pagesize=(454,104), invariant=True)
c.setTitle("Two distinct promises for the cost at one tolerance")
ink, teal, slate, grey = map(HexColor, ("#142E47","#006D64","#425D78","#CDDADE"))
c.setFillColor(HexColor("#F3F7F8"))
c.rect(0,0,454,104,fill=1,stroke=0)


def label(x,y,words,bold=False,center=False,color=ink,size=9):
    c.setFillColor(color)
    c.setFont("Helvetica-Bold" if bold else "Helvetica",size)
    if center:
        c.drawCentredString(x,y,words)
    else:
        c.drawString(x,y,words)


label(12,88,"Strict separation", True, size=10)
label(12,71,"Possible infima", color=slate)
label(12,37,"Equality", True, size=10)
label(12,20,"Same infimum", color=slate)
x0, x1, pivot = 127, 433, 280
left, right = 233, 327
c.setStrokeColor(grey)
c.setLineWidth(0.7)
c.line(12,53,442,53)
c.line(x0,70,x1,70)
c.line(x0,20,x1,20)
for a,b,shade in [(x0,left,teal),(right,x1,slate)]:
    c.setStrokeColor(shade)
    c.setLineWidth(3)
    c.line(a,70,b,70)
    c.setFillColor(HexColor("#F3F7F8"))
    c.setLineWidth(1.2)
    c.circle(b if a==x0 else a,70,2.95,fill=1,stroke=1)
c.setLineWidth(1)
c.setStrokeColor(ink)
c.setDash(2,1.8)
c.line(pivot,59,pivot,87)
c.setDash()
label((x0+left)/2,82,"Below the margin",True,True,teal)
label((x1+right)/2,82,"Above the margin",True,True,slate)
label(left,58,"r",True,True)
label(right,58,"s",True,True)
label(pivot,92,"Tolerance",True,True)
label(189,30,"Finite optimizer",True,True,teal)
label(371,30,"No finite optimizer",True,True,slate)
c.setLineWidth(.9)
c.setStrokeColor(teal)
c.line(180,20,276,20)
c.setStrokeColor(slate)
c.setDash(3,2)
c.line(284,20,380,20)
c.setDash()
c.setFillColor(ink)
c.circle(pivot,20,3.4,fill=1,stroke=0)
label(pivot,6,"Tolerance",True,True)
c.showPage()
c.save()
