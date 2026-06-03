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

import sys
sys.path.append("../Code/")
import amp_equation_tools;reload(amp_equation_tools);import amp_equation_tools as amp
import stress_stream;reload(stress_stream);import stress_stream as stream

rho_i=stream.rho_i
rho_w=stream.rho_w
g=9.81

fname = '../Data/passdam_totNye_timestep.nc'
# For 2100 data
date = '2010'
ISMIP='ISMIP'
#ISMIP='' 
fname = '../Data/passdam_totNye_noMuCoeff_'+date+'_500m.nc'
try:
    nc_file = Dataset(fname, 'r')
except FileNotFoundError:
    print(f"Error: File not found at {fname}")
    exit()

import pickle
#with open('../Data/ASE_weakly_melt3.pck', 'wb') as handle:
#    pickle.dump(dam_crit1,handle)
order = 5
k0 = np.pi/2
data_name = '../Data/ASE_weakly2'+ISMIP+date+'.pck'
data_name = '../Data/ASE_weakly'+ISMIP+date+'_order_'+str(order)+'_k0_'+str(np.round(k0,4))+'.pck'
print(data_name)

with open(data_name, 'rb') as f:
    data = pickle.load(f)
# Print variable information
#""" 
print("\nVariables:")
for var_name in nc_file.variables:
    var = nc_file.variables[var_name]
    print(f"\tVariable: {var_name}")
    print(f"\t\tShape: {var.shape}")
    print(f"\t\tDimensions: {var.dimensions}")
    print(f"\t\tAttributes:")
    for attr in var.ncattrs():
        print(f"\t\t\t{attr}: {var.getncattr(attr)}")
#"""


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
sigma_max = 150e3/(rho_i*g*thick)*rho_w/(rho_w-rho_i)
Slater =  (1 - sigma_max - np.sqrt((S_buck - 2)/S_buck+sigma_max**2))

S_nye = np.maximum(S_tran,1)
Nye  = 1/S_nye

Nye = 1/nc_file.variables['s0_principal_stress_transverse'][:]
Nye = np.minimum(np.maximum(ma.masked_array(Nye,mask=(mask==0)),0),1.0)


Medium=0.5*(Buck+Nye)

# Calculate damage from weakly-nonlinear approximation
k = np.pi/4
Scrit,funcs,amp_eqn=amp.solveAmpEqn(k,ms=0.0,mb=0.0,n=3)
Acrit= amp_eqn.Acrit(S,order=5)
(n,m)=np.shape(Acrit[1])
dam_crit1 = np.zeros((n,m))
dam_crit2 = np.zeros((n,m))
dam_crit = np.zeros((n,m))
dam_crit1 = ma.masked_array(dam_crit1, mask=(mask==0))
"""
for nn in range(0,n):
    for mm in range(0,m):
        A1 = Acrit[1][nn,mm]
        A2 = Acrit[2][nn,mm]
        A3 = 0.0
        if ma.is_masked(A1)==0:
            if (np.isnan(A1)) and (np.isnan(A2)):
                A = 1.0
            elif (np.isnan(A1)==0) and (np.isnan(A2)==0):
                A = np.minimum(A1,A2)
            elif np.isnan(A1)==0:
                A = A1
            elif np.isnan(A2)==0:
                A = A2
            else:
                A = 0.0

            dam1 = np.array(stream.amp2dam(k,[A],funcs))
            
            #if dam>1.0:
            #    dam = 1.0
            dam_crit1[nn,mm]=dam1
            
            #dam2 = np.array(stream.amp2dam(k,[A2],funcs))
            #dam_crit2[nn,mm]=dam2
            #dam_crit[nn,mm]=np.maximum(dam1,dam2)
            #print(nn/n,mm/m,A1,A2,A,dam1)
"""


xlines = data["xs"]
damlines = data['damage']
damlines_linear = data['damage_linear']
#filter1 = dam<dam_crit1
#filter2 = dam>=dam_crit1
#dam_crit1 = 1-dam_crit1
#dam_crit1[filter2]=1.0
#dam_crit1[filter1]=np.NaN


speed=np.sqrt(vx**2+vy**2)
cmap = cm.Reds
cmap.set_bad('black', alpha=None)
plt.close()
column_width_pt = 240*4  # Two olumn width in points
column_width_in = column_width_pt / 72.27 # Convert to inches
fig, ax = plt.subplots(1,3,figsize=(column_width_in, 1.618*5))  # Create figure
plt.subplots_adjust(hspace=0.0, wspace=0.0) 
ax[0].set_title('(a) HFB '+date,loc='left')
ax[1].set_title('(b) Linear '+date,loc='left')
ax[2].set_title('(c) Weakly nonlinear '+date+' order '+str(order),loc='left')
# Read MOA image and plot


#c=plt.contourf(x,y,Buck,levels = np.linspace(0,1,101),cmap=cmap)

#fname='../Data/PIG_MOA.tif'
#I1=plt.imread(fname)
#xmin = -1553000 ;xmax = -1687000;ymin = -222000;ymax=-370000
#plt.imshow(I1,cmap='Greys_r',extent=(xmin, xmax, ymin, ymax))


#fname='../Data/THWTS_MOA.tif'  
#I2=plt.imread(fname)
#xmin = -1453000 ;xmax = -1637000;ymin = -370000;ymax= -522000
#plt.imshow(I2,cmap='Greys_r',extent=(xmin, xmax, ymin, ymax))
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
ax[0].imshow(rst,cmap='Greys_r',extent=(left, right, bottom, top),rasterized=True,vmin=15000,vmax=17000)
ax[1].imshow(rst,cmap='Greys_r',extent=(left, right, bottom, top),rasterized=True,vmin=15000,vmax=17000)
ax[2].imshow(rst,cmap='Greys_r',extent=(left, right, bottom, top),rasterized=True,vmin=15000,vmax=17000)
#show(img,cmap='Greys_r')
#c=plt.contourf(x+1.235e6,y+2.2e6,speed,levels = np.linspace(0,3e3,101),cmap=cmap,alpha=0.5,extend='both');
#plt.colorbar(c)

#c=plt.contourf(x+xoff,y+yoff,dam_crit1,levels = np.linspace(0,1,101),cmap=cmap,alpha=1.0)
#c1=ax[0].contourf(x+xoff,y+yoff,Nye,levels = np.linspace(0,1,101),cmap=cmap,alpha=0.7)
#c1=ax[0].contourf(x+xoff,y+yoff,Slater,levels = np.linspace(0,1,101),cmap=cmap,alpha=0.7)
c1=ax[0].contourf(x+xoff,y+yoff,Buck,levels = np.linspace(0,1,101),cmap=cmap,alpha=0.7)

#c3=ax[2].contourf(x,y,dam_crit1,levels = np.linspace(0,1,101),cmap=cmap,alpha=0.7)
for x_array,dams_weakly,dam in zip(xlines,damlines,damlines_linear):
    dams_weakly = np.array(dams_weakly)
    dam = np.maximum(np.array(dam),0.0)
    x_array=np.array(x_array)
    filter = (~np.isnan(dams_weakly)) & (~np.isnan(dam))
    xs =x_array[:,0]
    ys =x_array[:,1]
    if len(dam)>1:
        c2=ax[1].scatter(xs[filter],ys[filter],s=dam[filter]/5,c=dam[filter],cmap=cmap, vmin=0, vmax=1,alpha=dam[filter],rasterized=True)
   
    if len(dams_weakly)>1:
        c3=ax[2].scatter(xs[filter],ys[filter],s=dams_weakly[filter]/5,c=dams_weakly[filter],cmap=cmap, vmin=0, vmax=1,alpha=dams_weakly[filter],rasterized=True)
cs=[c1,c2,c3]

from mpl_toolkits.axes_grid1 import make_axes_locatable


divider = make_axes_locatable(ax[0])
cax = divider.append_axes('right', size='5%', pad=0.05)
cbar=fig.colorbar(c2,cax=cax,ticks=[],shrink=0.7)
cbar.outline.set_visible(False)
#cbar.set_alpha(0)
cbar.solids.set(alpha=0)
#cbar=fig.colorbar(c1,cax=cax,ticks=[0,0.5,1],shrink=0.7)
#cbar.set_alpha(1)

#cbar.set_label('Damage')

divider = make_axes_locatable(ax[1])
cax = divider.append_axes('right', size='5%', pad=0.05)
cbar=fig.colorbar(c2,cax=cax,ticks=[],shrink=0.7)
cbar.outline.set_visible(False)
cbar.solids.set(alpha=0)


#cbar.solids.set(alpha=1)
#cbar.set_label('Damage')

divider = make_axes_locatable(ax[2])
cax = divider.append_axes('right', size='5%', pad=0.05)
cbar=fig.colorbar(c3,cax=cax,ticks=[0,0.5,1],shrink=0.7)
cbar.set_alpha(1)
cbar.solids.set(alpha=1)
cbar.set_label('Damage')


# Create scale bar
barx=[left+50e3,left+50e3+200e3]
bary=[bottom+25e3,bottom+25e3]

for a in ax:
    a.set_xlim([left,right])
    a.set_ylim([bottom,top])
    a.plot(barx,bary,'w',linewidth=3)
    a.text(np.mean(barx),np.mean(bary)+1e4,'100 km',horizontalalignment='center',color='w')
    a.spines['right'].set_visible(False)
    a.spines['top'].set_visible(False)
    a.spines['left'].set_visible(False)
    a.spines['bottom'].set_visible(False)
    a.set_xticklabels([]) 
    a.set_yticklabels([]) 
    a.set_xticks([])
    a.set_yticks([])



#cbar.ax.set_title('Damage')
#Nye = np.minimum(1/nc_file.variables['s0_principal_stress_transverse'][:],1.0)
plt.savefig('ASE_damage_ISMIPmelt'+date+'.png',bbox_inches='tight',dpi=300)