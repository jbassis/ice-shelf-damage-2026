"""
Plot MODIS Image
"""
from importlib import reload
import pylab as plt
plt.ion()
plt.isinteractive()
import numpy as np
import numpy.ma as ma
from netCDF4 import Dataset
import matplotlib.cm as cm


import rasterio
from rasterio.plot import show
from rasterio.windows import from_bounds
xoff1 = 1.235e6+3e3
yoff1 = 2.2e6-13e3
xoff = 1838250*0
yoff = 880250*0

# Change this to the directory where this lives for you

img=rasterio.open("/Users/jbassis/Downloads/moa125_2014_hp1_v01.tif")

# Set domain that we want to plot (the MOA is all of the Antarctic Ice Sheet)
left = -3.1e6+xoff; right = -2.6e6+xoff;bottom = -3e6+yoff;top=-2.e6+yoff
left = -1.85e6; right = -1.4e6;bottom = -0.8e6+yoff;top=-0.2e6

rst = img.read(1, window=from_bounds(left, bottom, right, top, img.transform))
plt.imshow(rst,cmap='Greys_r',extent=(left, right, bottom, top),rasterized=True,vmin=15000,vmax=17000)
