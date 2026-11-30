"""Constant-kernel endpoint evaluation for a complete decaying radiative past."""
from math import comb

import numpy as np

from .consistent_tail import RadiativeLogHistory


class EndpointLogHistory(RadiativeLogHistory):
    """Carry the constant part of each polynomial tail kernel to its exact end jet."""

    def __init__(self, history, lag, reference_time, *,finite_boundary=False):
        if not np.isfinite(reference_time) or reference_time <= 0:
            raise ValueError("The logarithmic reference must be a finite positive time.")
        super().__init__(history, lag,finite_boundary=finite_boundary)
        self.reference_time = reference_time
        self.endpoint = None

    def jet(self, name, grade, time, terms, order, count, *, parts=4):
        if self.endpoint is None or self.endpoint[0]!=time:
            raise ValueError('The constant-kernel identity requires a canonical endpoint on this cut.')
        # log(tau/s) = log(tau/reference) + log(reference/s).
        coefficients=np.zeros(1+max(power for _,_,power in terms))
        for weight,scale,power in terms:
            offset=np.log(self.reference_time/scale)
            for k in range(power+1):
                coefficients[k]+=weight*comb(power,k)*offset**(power-k)
        jets=self.endpoint[1][name][grade]
        boundary=coefficients[0]*self._constant_jet(name,grade,order,count,jets)
        kernels=tuple((v,self.reference_time,k) for k,v in enumerate(coefficients) if k and v)
        if kernels:
            boundary=boundary+self._log_jet(name,grade,time,kernels,order,count,parts)
        return boundary

    def _constant_jet(self,name,grade,order,count,jets):
        return jets[order-1:order-1+count]

    def _log_jet(self,name,grade,time,terms,order,count,parts):
        return super().jet(name,grade,time,terms,order,count,parts=parts)
