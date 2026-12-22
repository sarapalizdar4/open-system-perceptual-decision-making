import fitz
from PIL import Image,ImageDraw
from pathlib import Path
pdf=fitz.open('Kiani_Recovery.pdf')
assert len(pdf)==17
def page(i,scale):
    p=pdf[i].get_pixmap(matrix=fitz.Matrix(scale,scale))
    return Image.frombytes('RGB',(p.width,p.height),p.samples)
canvas=Image.new('RGB',(4*405,5*290),'#d9dfe5')
for i,p in enumerate(pdf):
    canvas.paste(page(i,.43),(4+(i%4)*405,4+(i//4)*290))
    assert len(p.get_text())>200
canvas.save('overview.png')
for i,k in [(3,'Kiani_Rate_Recovery'),(12,'Kiani_Recency_Uncertainty')]:
    page(i,2).save(k+'.png')
