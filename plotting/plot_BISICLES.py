"""
Plot BISICLES output
"""
from importlib import reload
import pylab as plt
plt.ion()
plt.isinteractive()
import numpy as np
import numpy.ma as ma
from netCDF4 import Dataset
import matplotlib.cm as cm




fname = '../Data/passdam_totNye_timestep.nc'
date = '2100'
fname = '../Data/passdam_totNye_noMuCoeff_'+date+'_500m.nc'
try:
    nc_file = Dataset(fname, 'r')
except FileNotFoundError:
    print(f"Error: File not found at {fname}")
    exit()


print("\nVariables:")
for var_name in nc_file.variables:
    var = nc_file.variables[var_name]
    print(f"\tVariable: {var_name}")
    print(f"\t\tShape: {var.shape}")
    print(f"\t\tDimensions: {var.dimensions}")
    print(f"\t\tAttributes:")
    for attr in var.ncattrs():
        print(f"\t\t\t{attr}: {var.getncattr(attr)}")



x = nc_file.variables['x'][:];y=nc_file.variables['y'][:]
vx = nc_file.variables['xVel'][:];vy=nc_file.variables['yVel'][:]
S0 = nc_file.variables['s0_principal_stress'][:]
S_tran = nc_file.variables['s0_principal_stress_transverse'][:]
Exx = nc_file.variables['strain_rate_xx'][:]
Eyy = nc_file.variables['strain_rate_yy'][:]
Exy = nc_file.variables['strain_rate_xy'][:]
E =  (Exx + Eyy)/2 +np.sqrt( ((Exx-Eyy))**2/ 4 + Exy**2 )
dam = nc_file.variables['dam'][:]
float_mask = nc_file.variables['float_mask'][:]
pg = nc_file.variables['pig_mask'][:]
tw = nc_file.variables['thw_mask'][:]
melt = nc_file.variables['melt_rate'][:]
thick = nc_file.variables['thk'][:]

mask=float_mask

S = ma.masked_array(S0, mask=(mask==0))
S_tran = ma.masked_array(S_tran, mask=(mask==0))
melt = ma.masked_array(melt, mask=(mask==0))
vx = ma.masked_array(vx, mask=(mask==0))
vy = ma.masked_array(vy, mask=(mask==0))
dam = ma.masked_array(dam, mask=(mask==0))

S_buck = np.maximum(S_tran,2)
Buck =  (1 - np.sqrt((S_buck - 2)/S_buck))

S_nye = np.maximum(S_tran,1)
Nye  = 1/S_nye

Nye = 1/nc_file.variables['s0_principal_stress_transverse'][:]
Nye = np.minimum(np.maximum(ma.masked_array(Nye,mask=(mask==0)),0),1.0)


import rasterio
from rasterio.plot import show
from rasterio.windows import from_bounds
xoff1 = 1.235e6+3e3
yoff1 = 2.2e6-13e3
xoff = 1838250*0
yoff = 880250*0

img=rasterio.open("/Users/jbassis/Downloads/moa125_2014_hp1_v01.tif")
left = -3.1e6+xoff; right = -2.6e6+xoff;bottom = -3e6+yoff;top=-2.e6+yoff
left = -1.85e6; right = -1.4e6;bottom = -0.8e6+yoff;top=-0.2e6

rst = img.read(1, window=from_bounds(left, bottom, right, top, img.transform))
plt.imshow(rst,cmap='Greys_r',extent=(left, right, bottom, top),rasterized=True,vmin=15000,vmax=17000)

cmap = cm.Reds
cmap.set_bad('black', alpha=None)
plt.contourf(x+xoff,y+yoff,Nye,levels = np.linspace(0,1,101),cmap=cmap,alpha=0.7)

