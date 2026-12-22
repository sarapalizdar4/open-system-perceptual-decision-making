"""Verify the five Fig. 2A observed marker positions against the project PDF.
Optional. Usage: python markers.py Kiani_2013.pdf
"""
import sys, io
from PIL import Image
import fitz
import numpy as np
from model import C, Y
with fitz.open(sys.argv[1]) as doc:
    image=next(info for info in doc[2].get_images() if info[2:4]==(985,1771))
    img=np.asarray(Image.open(io.BytesIO(doc.extract_image(image[0])['image'])).convert('RGB'))[:500,:560]
xs=[207,286,365,444,522]
ys=[389,387,241,167,113]
for i,(x,guess) in enumerate(zip(xs,ys)):
    start=guess-14
    black=img[start:guess+15,x-10:x+11].max(axis=2)<100
    rows=np.flatnonzero(black.sum(axis=1)>=13)
    y=start+0.5*(rows[0]+rows[-1])
    val=0.5+0.5*(453-y)/(453-111.5)
    print(C[i],y,val)
    assert abs(val-Y[i])<1e-14
