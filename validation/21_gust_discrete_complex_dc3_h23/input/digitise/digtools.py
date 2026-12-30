import numpy as np
from PIL import Image
from scipy import ndimage as ndi

def load(p): return np.array(Image.open(p).convert("RGB")).astype(int)

def gridlines(im, frac=0.5):
    """pixel positions (centres) of the light-grey grid lines: returns (cols, rows)"""
    r,g,b=im[:,:,0],im[:,:,1],im[:,:,2]
    grey=(abs(r-g)<5)&(abs(g-b)<5)&(r>160)&(r<225)
    H,W=grey.shape
    def runs(cnt,lim):
        idx=[i for i,c in enumerate(cnt) if c>lim]
        out=[];cur=[]
        for i in idx:
            if cur and i-cur[-1]>1: out.append(np.mean(cur)); cur=[]
            cur.append(i)
        if cur: out.append(np.mean(cur))
        return out
    return runs(grey.sum(0),frac*H*0.5), runs(grey.sum(1),frac*W*0.5)

def blue_markers(im, rad=4, color=(100,149,237), tol=40):
    d=np.abs(im-np.array(color)).sum(2)
    m=d<tol
    se=np.zeros((2*rad+1,2*rad+1),bool)
    yy,xx=np.mgrid[-rad:rad+1,-rad:rad+1]; se[(yy**2+xx**2)<=rad*rad]=True
    e=ndi.binary_erosion(m,structure=se)
    lab,n=ndi.label(e)
    cs=ndi.center_of_mass(e,lab,range(1,n+1))
    sz=ndi.sum(e,lab,range(1,n+1))
    return [(c[1],c[0],s) for c,s in zip(cs,sz)]

def red_markers(im, rad=3):
    m=(im[:,:,0]>220)&(im[:,:,1]<40)&(im[:,:,2]<40)
    se=np.zeros((2*rad+1,2*rad+1),bool)
    yy,xx=np.mgrid[-rad:rad+1,-rad:rad+1]; se[(yy**2+xx**2)<=rad*rad]=True
    e=ndi.binary_erosion(m,structure=se)
    lab,n=ndi.label(e)
    cs=ndi.center_of_mass(e,lab,range(1,n+1))
    return [(c[1],c[0]) for c in cs]

def lin(p0,v0,p1,v1):
    k=(v1-v0)/(p1-p0)
    return lambda p: v0+(p-p0)*k, k
