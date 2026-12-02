"""Render the computed classical benchmark using ReportLab vector charts."""
from pathlib import Path
import json
from reportlab.lib import colors
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.enums import TA_LEFT
from reportlab.platypus import SimpleDocTemplate,Paragraph,Spacer,Table,TableStyle,PageBreak
from reportlab.graphics.shapes import Drawing,Line,String
from reportlab.graphics.charts.lineplots import LinePlot

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
OUT=ROOT/"output/pdf/classical_reference_radion_benchmark.pdf"
data=json.loads((HERE/"radion_messenger_result.json").read_text())
assert data["status"]=="PASS_DIRECTED_CLASSICAL_BENCHMARK"
ink=colors.HexColor("#172b36");teal=colors.HexColor("#087f8c")
gold=colors.HexColor("#bd7917");muted=colors.HexColor("#526572")
light=colors.HexColor("#edf3f5");rule=colors.HexColor("#d7e1e6")
styles=getSampleStyleSheet()
styles.add(ParagraphStyle(name="TitleX",fontName="Helvetica-Bold",fontSize=23,leading=27,textColor=ink,spaceAfter=12))
styles.add(ParagraphStyle(name="Deck",fontName="Helvetica",fontSize=11,leading=15,textColor=muted,spaceAfter=14))
styles.add(ParagraphStyle(name="BodyX",fontName="Helvetica",fontSize=9.5,leading=13,textColor=ink,spaceAfter=8))
styles.add(ParagraphStyle(name="SmallX",fontName="Helvetica",fontSize=8,leading=11,textColor=muted,spaceAfter=6))
styles.add(ParagraphStyle(name="HeadX",fontName="Helvetica-Bold",fontSize=12,leading=15,textColor=ink,spaceBefore=12,spaceAfter=7))
styles.add(ParagraphStyle(name="Metric",fontName="Helvetica-Bold",fontSize=22,leading=27,textColor=teal))
styles.add(ParagraphStyle(name="CodeX",fontName="Courier",fontSize=8,leading=12,textColor=ink,backColor=light,borderPadding=8,spaceAfter=10))
P=lambda s,style="BodyX":Paragraph(s,styles[style])


def table(rows,widths,head=True):
    rows=[[P(str(v),"SmallX") for v in row] for row in rows]
    t=Table(rows,colWidths=widths,hAlign="LEFT")
    spec=[("VALIGN",(0,0),(-1,-1),"TOP"),("LEFTPADDING",(0,0),(-1,-1),8),
          ("RIGHTPADDING",(0,0),(-1,-1),8),("TOPPADDING",(0,0),(-1,-1),7),
          ("BOTTOMPADDING",(0,0),(-1,-1),5),("LINEBELOW",(0,0),(-1,0),.7,rule)]
    if head:spec.append(("BACKGROUND",(0,0),(-1,0),light))
    t.setStyle(TableStyle(spec));return t


def chart():
    d=Drawing(480,208)
    plot=LinePlot();plot.x=46;plot.y=40;plot.width=415;plot.height=139
    rows=data["source_sensitivity"]
    val=lambda row,key:(float(row[key]["lower"])+float(row[key]["upper"]))/2
    xs=[float(r["symmetric_source_amplitude"]) for r in rows]
    plot.data=[list(zip(xs,[.6]*len(xs))),
               list(zip(xs,[val(r,"adiabatic_mass_L0") for r in rows])),
               list(zip(xs,[val(r,"full_mass_L0") for r in rows]))]
    plot.xValueAxis.valueMin=0;plot.xValueAxis.valueMax=2;plot.xValueAxis.valueStep=.5
    plot.yValueAxis.valueMin=.35;plot.yValueAxis.valueMax=.65;plot.yValueAxis.valueStep=.1
    for axis in [plot.xValueAxis,plot.yValueAxis]:
        axis.labels.fontName="Helvetica";axis.labels.fontSize=8;axis.strokeColor=rule
    plot.yValueAxis.visibleGrid=True;plot.yValueAxis.gridStrokeColor=rule
    for i,col in enumerate([muted,gold,teal]):
        plot.lines[i].strokeColor=col;plot.lines[i].strokeWidth=1.8 if i==2 else 1.3
    plot.lines[0].strokeDashArray=[3,3];plot.lines[1].strokeDashArray=[6,3]
    d.add(plot)
    d.add(String(8,185,"mass x L0",fontName="Helvetica",fontSize=8,fillColor=muted))
    d.add(String(164,12,"equal endpoint source J x L0^(5/2)",fontName="Helvetica",fontSize=8,fillColor=muted))
    legends=[(48,"Potential curvature",muted),(208,"Adiabatic",gold),(332,"Full tower",teal)]
    for x,label,col in legends:
        d.add(Line(x,199,x+18,199,strokeColor=col,strokeWidth=1.8))
        d.add(String(x+24,196,label,fontName="Helvetica",fontSize=8,fillColor=ink))
    return d


def footer(c,doc):
    c.setStrokeColor(rule);c.line(48,47,547,47)
    c.setFont("Helvetica",8);c.setFillColor(muted)
    c.drawString(48,33,"METRIC-BUNDLE PROGRAMME  /  SELECTED CLASSICAL S2  /  8 SEPTEMBER 2026")
    c.drawRightString(547,33,str(doc.page))


story=[P("From potential curvature<br/>to a physical scalar pole","TitleX"),
       P("A worked response benchmark for the selected radion and sourced messenger action. All model inputs are declared; the full interval tower is retained.","Deck")]
cards=Table([[P("0.514267","Metric"),P("14.29%","Metric"),P("0.721238","Metric")],
             [P("Light mass x L0","SmallX"),P("Below the curvature input","SmallX"),P("Canonical radion weight","SmallX")]],
            colWidths=[166,166,166])
cards.setStyle(TableStyle([("BACKGROUND",(0,0),(-1,-1),light),("LEFTPADDING",(0,0),(-1,-1),12),
                          ("TOPPADDING",(0,0),(-1,0),12),("BOTTOMPADDING",(0,-1),(-1,-1),10)]))
story += [cards,Spacer(1,8),P("What was calculated","HeadX"),
          P("The supplied parameter m<sub>r</sub> fixes the static potential curvature. A changing radius also moves the messenger profile, adding inertia and mixing the radion with its interval modes. The measured frequency in a weak source-response experiment is the pole of that coupled system."),
          table([["Declared input","Value in L0 units"],["M L0; messenger m L0","1; 2"],
                 ["Potential-curvature m<sub>r</sub> L0","0.6"],["J0 L0<super>5/2</super>; J1 L0<super>5/2</super>","1; 1"],
                 ["Reference configuration","b = 1; flat Einstein metric; exact aligned real profile"]],[235,263]),
          P("How the source changes the response","HeadX"),chart(),
          P("Lines connect eight calculated source amplitudes. M L0 = 1, m L0 = 2 and m<sub>r</sub> L0 = 0.6 are fixed; each point uses its prescribed static source-energy matching. The uncertainty intervals are much narrower than the line widths.","SmallX"),
          PageBreak(),P("What is controlled - and what is supplied","TitleX"),
          P("The output is a classical linear-response result in one specified action. It does not supply an observed radion mass or select L0.","Deck"),
          P("Three different masses","HeadX"),
          table([["Quantity","Value x L0"],["Potential-curvature parameter","0.60000000000"],
                 ["Static profile plus its leading kinetic term","0.51878838392 to 0.51878838394"],
                 ["Full dynamical light pole","0.514267004452 to 0.514267004465"]],[273,225]),
          P("The leading adiabatic approximation overestimates the full mass by about 0.879%. The canonical radion spectral weight lies between 0.721238276187 and 0.721238276207. The remaining weight belongs to other coupled modes; the original degree of freedom is counted once."),
          P("Full-tower error budget","HeadX"),
          table([["Source of uncertainty","Control"],
                 ["Omitted interval modes after n = 1024","Analytic positive tail; light mass enclosure width &lt; 1.2 x 10<super>-11</super>/L0"],
                 ["Arithmetic and root search","72-digit outward-rounded intervals; squared-mass cutoff bracket width &lt; 7.7 x 10<super>-23</super>/L0<super>2</super>"],
                 ["Inputs","Exact selected decimal values; no measured-input uncertainty is asserted"],
                 ["Omitted physics","Loops, higher derivatives, finite-amplitude effects and global stability are outside this error budget"]],[211,287]),
          P("The equation and the boundary condition","HeadX"),
          P("D(s) = A (m_r^2 - s)<br/>       - L0 s sum_n [w_n^2 nu_n / (nu_n - s)]","CodeX"),
          P("Here A = 3 M<super>2</super>/2, s is frequency squared minus spatial momentum squared, and w is the radius derivative of the exact messenger profile at fixed interval coordinate. The physical pole satisfies D(s) = 0. Homogeneous Neumann conditions apply to z = q - beta w; imposing them directly on the messenger perturbation q would change the problem."),
          P("Reproduce and extend","HeadX"),
          P("Run <font name='Courier'>python radion_messenger.py</font> in <font name='Courier'>benchmarks/classical_reference</font>. The adjacent input JSON, result JSON, README and derivation note specify the calculation. NumPy, when available, supplies independent finite-matrix and profile checks; the main enclosed solver uses only Python's standard library.","SmallX")]
OUT.parent.mkdir(parents=True,exist_ok=True)
doc=SimpleDocTemplate(str(OUT),pagesize=(595,842),rightMargin=48,leftMargin=48,topMargin=46,bottomMargin=61)
doc.build(story,onFirstPage=footer,onLaterPages=footer)
print(str(OUT))
