"""Reproduce the six bar heights from the project's Kiani 2013 PDF, Figure 3.
Optional. Usage: python observations.py path/to/Kiani_2013.pdf
"""
import sys
import io
import csv
from pathlib import Path
import numpy as np
from PIL import Image
import fitz

# First and second coherence, x coordinate away from the error bar, and an approximate row
BARS=[(3.2,6.4,204,467),(6.4,3.2,279,415),(3.2,12.8,407,217),
      (12.8,3.2,470,316),(6.4,12.8,610,152),(12.8,6.4,676,206)]
def digitize(path):
    with fitz.open(path) as paper:
        image=next(info for info in paper[3].get_images() if info[2:4]==(750,959))
        fig=np.asarray(Image.open(io.BytesIO(paper.extract_image(image[0])['image'])).convert('L'))
    result=[]
    for c1,c2,x,approx in BARS:
        k=approx-7
        pixels=np.flatnonzero(fig[k:k+15,x]<100)+k
        top=(pixels[0]+pixels[-1])/2
        # The 50% and 90% y-axis ticks are at rows 792.5 and 11.5.
        accuracy=50+40*(792.5-top)/(792.5-11.5)
        result.append([c1,c2,'0, 120, 360, 1080',x,top,accuracy])
    return result
if __name__=='__main__':
    with open(Path(__file__).with_name('kiani_fig3.csv'),'w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['first_pct','second_pct','gaps_pooled_ms','bar_x_px','bar_y_px','correct_pct'])
        writer.writerows(digitize(sys.argv[1]))
