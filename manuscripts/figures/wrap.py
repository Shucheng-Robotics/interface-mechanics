"""Make cropped high-resolution figure PDFs for XeLaTeX from the supplied PNGs."""
from pathlib import Path
from reportlab.pdfgen import canvas
from reportlab.lib.units import mm
from reportlab.lib.utils import ImageReader

for source in sorted(Path(__file__).parent.glob('*-??.png')):
    im=ImageReader(str(source))
    w,h=im.getSize()
    width=155*mm
    height=width*h/w
    pdf=canvas.Canvas(str(source.with_suffix('.pdf')), pagesize=(width,height),invariant=1)
    pdf.setTitle(source.stem)
    pdf.setAuthor('')
    pdf.drawImage(im,0,0,width=width,height=height,mask='auto')
    pdf.showPage()
    pdf.save()

