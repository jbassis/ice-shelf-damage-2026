import numpy as np
import rasterio

def rgb2gs(rgbtiff):
    """Extract rgb(a) channel geotiff as greyscale.
    """
    assert rgbtiff.count >=3, 'Input must have at least 3 channels'
    return 0.2989*rgbtiff.read(1)+0.5870*rgbtiff.read(2)+0.1140*rgbtiff.read(3)

class MODISimage(object):
    def __init__(self, fname):
        self.fname = fname
        self.modis = rasterio.open(fname)

    @property
    def x(self):
        return self.modis.left + np.arange(self.modis.width)

    @property
    def y(self):
        return self.modis.bottom + np.arange(self.modis.height)