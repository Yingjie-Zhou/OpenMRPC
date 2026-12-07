"""Portable oblique per-gap modal injection from the accepted v3.3 runtime."""

def configured_arrivals(np, mode, hits, weights, gap_current, *, normalized):
    """Launch all gap currents without collapsing longitudinal modes into hubs.

    With normalized weights, gap_current is the reference induced current in A.
    With physical weights, gap_current supplies a per-gap charge-velocity
    moment in A m. This function does not select donors or certify their domain.
    """
    if (hits["basis_signature"]!=mode.line.basis_signature or type(normalized) is not bool
            or mode.gamma_per_m is None):
        raise ValueError("PORT_BASIS_MISMATCH or unsupported configured source branch")
    shape=hits["active"].shape
    n=mode.line.port_count
    x=np.asarray(weights)
    u=np.asarray(gap_current)
    if x.shape!=shape+(n,) or u.shape!=shape or not np.isfinite(x).all() or not np.isfinite(u).all():
        raise ValueError("weight and current must follow every explicit gap and conductor")
    length=mode.line.length_m
    if np.any((hits["z_m"][hits["active"]]<-1.e-13)|(hits["z_m"][hits["active"]]>length+1.e-13)):
        raise ValueError("active source lies beyond the finite uniform line")
    pos=hits["z_m"].clip(0.,length)
    source=u*hits["active"]*np.exp(-mode.s*hits["tof_s"])
    projected=(x.reshape(-1,n) @ mode.to_modes.T).reshape(x.shape)
    projected *= source[...,None]
    prop=pos[...,None]*mode.gamma_per_m
    return (np.sum(np.exp(-prop)*projected,axis=1),
            np.sum(np.exp(-length*mode.gamma_per_m+prop)*projected,axis=1))
