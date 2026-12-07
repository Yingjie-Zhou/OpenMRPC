"""Scalar RC recurrence from the accepted NINO runtime."""

import math
import numpy as np
DT_NS=.025
SAMPLES=800

def _rc_inplace(trace, tau_ns, initial=None):
    """Exact sampled one-pole relaxation, with bounded exponential factors."""
    ratio=DT_NS/tau_ns
    if ratio>=36.:
        return
    a=math.exp(-ratio)
    b=-math.expm1(-ratio)
    width=min(SAMPLES,max(1,int(40./ratio)))
    for start in range(0,trace.shape[-1],width):
        stop=min(start+width,trace.shape[-1])
        block=trace[...,start:stop]
        log_scale=np.arange(stop-start,dtype=np.float64)*ratio
        np.multiply(block,(b*np.exp(log_scale)).astype(trace.dtype),out=block)
        np.cumsum(block,axis=-1,out=block)
        if start:
            block += (a*trace[...,start-1])[...,None]
        elif initial is not None:
            block += (a*initial)[...,None]
        np.multiply(block,np.exp(-log_scale).astype(trace.dtype),out=block)
