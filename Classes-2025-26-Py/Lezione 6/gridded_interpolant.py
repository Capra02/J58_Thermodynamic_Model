"""
Custom GriddedInterpolant implementation for bilinear interpolation.
This mimics MATLAB's griddedInterpolant with linear interpolation.
"""

import numpy as np


class GriddedInterpolant:
    """
    Bilinear interpolation on a regular grid.
    
    Similar to MATLAB's griddedInterpolant with 'linear' method.
    
    Parameters:
        x: 1D array of x coordinates (must be monotonically increasing)
        y: 1D array of y coordinates (must be monotonically increasing)
        z: 2D array of values at grid points (shape: len(x) x len(y))
    
    Usage:
        interp = GriddedInterpolant(x, y, z)
        result = interp(x_query, y_query)  # Can be scalar or array
    """
    
    def __init__(self, x, y, z):
        self.x = np.asarray(x)
        self.y = np.asarray(y)
        self.z = np.asarray(z)
        
        # Validate inputs
        if self.x.ndim != 1:
            raise ValueError("x must be 1-dimensional")
        if self.y.ndim != 1:
            raise ValueError("y must be 1-dimensional")
        if self.z.ndim != 2:
            raise ValueError("z must be 2-dimensional")
        if self.z.shape != (len(self.x), len(self.y)):
            raise ValueError(f"z shape {self.z.shape} doesn't match x,y lengths {(len(self.x), len(self.y))}")
    
    def __call__(self, x_query, y_query):
        """
        Evaluate the interpolant at query points.
        
        Parameters:
            x_query: scalar or array of x coordinates
            y_query: scalar or array of y coordinates
        
        Returns:
            Interpolated values at query points
        """
        x_query = np.asarray(x_query)
        y_query = np.asarray(y_query)
        
        # Handle scalar inputs
        scalar_input = False
        if x_query.ndim == 0 and y_query.ndim == 0:
            scalar_input = True
            x_query = x_query.reshape(1)
            y_query = y_query.reshape(1)
        
        result = np.zeros_like(x_query, dtype=float)
        
        for i in range(len(x_query.flat)):
            x = x_query.flat[i]
            y = y_query.flat[i]
            result.flat[i] = self._interpolate_single(x, y)
        
        if scalar_input:
            return result.item()
        return result
    
    def _interpolate_single(self, x, y):
        """
        Bilinear interpolation at a single point (x, y).
        """
        # Find indices for x
        x_idx = np.searchsorted(self.x, x) - 1
        x_idx = max(0, min(x_idx, len(self.x) - 2))
        
        # Find indices for y
        y_idx = np.searchsorted(self.y, y) - 1
        y_idx = max(0, min(y_idx, len(self.y) - 2))
        
        # Get the four corner values
        x0, x1 = self.x[x_idx], self.x[x_idx + 1]
        y0, y1 = self.y[y_idx], self.y[y_idx + 1]
        
        z00 = self.z[x_idx, y_idx]
        z01 = self.z[x_idx, y_idx + 1]
        z10 = self.z[x_idx + 1, y_idx]
        z11 = self.z[x_idx + 1, y_idx + 1]
        
        # Handle edge cases where x or y is outside the grid
        if x <= x0:
            x1 = x0
            z10 = z00
            z11 = z01
        elif x >= x1:
            x0 = x1
            z00 = z10
            z01 = z11
            
        if y <= y0:
            y1 = y0
            z01 = z00
            z11 = z10
        elif y >= y1:
            y0 = y1
            z00 = z01
            z10 = z11
        
        # Bilinear interpolation
        if x1 == x0 and y1 == y0:
            return z00
        elif x1 == x0:
            # Linear interpolation in y only
            return z00 + (z01 - z00) * (y - y0) / (y1 - y0)
        elif y1 == y0:
            # Linear interpolation in x only
            return z00 + (z10 - z00) * (x - x0) / (x1 - x0)
        else:
            # Full bilinear interpolation
            return (z00 * (x1 - x) * (y1 - y) +
                    z10 * (x - x0) * (y1 - y) +
                    z01 * (x1 - x) * (y - y0) +
                    z11 * (x - x0) * (y - y0)) / ((x1 - x0) * (y1 - y0))
