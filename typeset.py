"""Add running folios to the LaTeX pages, preserving links and outlines."""
from io import BytesIO
from pathlib import Path
from pypdf import PdfReader, PdfWriter
from reportlab.pdfgen.canvas import Canvas

directory = Path(__file__).resolve().parent
source = PdfReader(directory / "tmp/pdfs/PC1963.pdf")
result = PdfWriter(clone_from=source)
target = directory / "output/pdf/PC1963.pdf"
target.parent.mkdir(parents=True,exist_ok=True)
for i,page in enumerate(result.pages,1):
    buffer = BytesIO()
    canvas = Canvas(buffer,pagesize=(612,792))
    canvas.setStrokeColorRGB(.70,.77,.79)
    canvas.setLineWidth(.55)
    canvas.line(65.5,740,546.5,740)
    canvas.setFillColorRGB(.09,.23,.31)
    canvas.setFont("Helvetica-Bold",8.5)
    canvas.drawString(65.5,750,"PC-1963")
    canvas.setFont("Helvetica",8.5)
    canvas.drawRightString(546.5,750,"OUTGOING MAXWELL LANDSCAPES")
    canvas.setFont("Helvetica",9)
    canvas.drawRightString(546.5,36,f"{i}  /  {len(result.pages)}")
    canvas.save()
    page.merge_page(PdfReader(buffer).pages[0])
result.add_metadata({"/Title":"Polarization landscapes for outgoing Maxwell fields"})
result.write(target)
