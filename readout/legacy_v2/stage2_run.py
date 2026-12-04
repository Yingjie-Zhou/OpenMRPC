"""Unchanged quantization and terminal physical summaries from v1."""
import math

DT_PS = 25.

def quantize(np, v):
    if v.ndim!=4 or v.shape[1:]!=(9,2,800) or not np.isfinite(v).all():
        raise ValueError("nonfinite or mis-sized native readout wave slab")
    peak=np.max(np.abs(v),axis=(1,2,3))
    scale=np.where(peak>0.,peak/32767.,1.)
    q=np.rint(v/scale[:,None,None,None])
    if np.max(np.abs(q))>32767.:
        raise ValueError("signed waveform quantization overflow")
    wire=q.astype("<i2")
    error=float(np.max(np.abs(wire*scale[:,None,None,None]-v)))
    if error>float(np.max(.5*scale))+1e-12:
        raise ValueError("waveform quantization violates half-LSB")
    return wire,scale,error


def physical_rows(np, v, x, match):
    center=np.clip(np.floor((x-.004)/.010).astype(np.intp),0,8)
    wave=v[np.arange(len(x)),center]
    z_eq=100. if math.isinf(match) else 100.*match/(100.+match)
    integral=np.trapz(wave,dx=DT_PS*.001,axis=-1)*1000.
    return np.column_stack((np.max(wave,axis=-1),np.max(np.abs(wave),axis=-1),
                            integral/z_eq,integral/100.)).astype("<f8")


