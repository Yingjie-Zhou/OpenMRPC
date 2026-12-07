"""Binary64 zero-risk modal product and guarded propagation from v3.3."""

def _propagate(np, z, length, gamma, far_at_length):
    distance = z * gamma
    near = np.exp(-distance)
    far = (np.exp(distance - length * gamma) if far_at_length is None
           else far_at_length / near)
    return near, far


def _factor_arrivals(np, modal, near, far, current):
    """BLAS batch: n equally sized [90,24] matrices by n [24,arm] matrices."""
    n, gaps, ports = modal.shape
    factors = np.empty((n, 2, ports, gaps), dtype=np.complex128)
    modal = modal.transpose(0, 2, 1)
    np.multiply(modal, near.transpose(0, 2, 1), out=factors[:, 0])
    np.multiply(modal, far.transpose(0, 2, 1), out=factors[:, 1])
    return (factors.reshape(n, 2 * ports, gaps) @ current).reshape(n, 2, ports, -1)
