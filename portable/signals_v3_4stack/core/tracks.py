"""Portable compiled ray intersections from the accepted v3.3 runtime."""

C_LIGHT = 299792458.
def configured_intersections(np, cohort, geometry, topology, *,
                             body_to_world, center_world_m, gap_y_m,
                             clock_origin_y_m=None):
    """Ray intersections in the actual occupied gap planes and shared MTL frame.

    The event origin is a physical world point at the epoch of the track.
    Phase 1E centre-plane rows may be converted to this representation once.
    The returned time is relative to that same epoch, even if an individual
    gap is before the stack anchor. A fixed reference plane can be supplied
    to translate the epoch without moving the detector instance.
    """
    matrix=np.asarray(body_to_world,dtype=float)
    center=np.asarray(center_world_m,dtype=float)
    pos=np.asarray(cohort["world_origin_m"],dtype=float)
    angle,azimuth=(np.asarray(cohort[k],dtype=float) for k in ("theta_rad","phi_rad"))
    y=np.asarray(gap_y_m,dtype=float)
    if (matrix.shape!=(3,3) or center.shape!=(3,) or pos.ndim!=2 or pos.shape[1]!=3
            or angle.shape!=(len(pos),) or azimuth.shape!=angle.shape
            or y.shape!=(len(geometry.gaps),) or not np.isfinite(matrix).all()
            or not np.isfinite(center).all() or not np.isfinite(pos).all()
            or not np.isfinite(angle).all() or not np.isfinite(azimuth).all()
            or not np.isfinite(y).all() or np.any((angle<0.)|(angle>=np.pi/2))
            or np.max(np.abs(matrix.T@matrix-np.eye(3)))>1.e-12
            or abs(np.linalg.det(matrix)-1.)>1.e-12):
        raise ValueError("invalid centre-plane beam ray or proper detector rotation")
    frame=geometry.require_uniform_mtl()
    if not set(topology.conductor_ids).issubset(frame.intervals_by_id):
        raise ValueError("missing compiled conductor interval")
    u=np.column_stack((np.sin(angle)*np.cos(azimuth),-np.cos(angle),np.sin(angle)*np.sin(azimuth)))
    r=(pos-center)@matrix
    r[:,1]+=geometry.copper_center_y_m
    v=u@matrix
    if np.any(np.abs(v[:,1])<1.e-15):
        raise ValueError("ray lies parallel to the gap planes")
    path=(y[None,:]-r[:,1,None])/v[:,1,None]
    hit=r[:,None,:]+path[...,None]*v[:,None,:]
    surface=hit[...,[0,2]]
    if clock_origin_y_m is not None:
        if not np.isfinite(clock_origin_y_m):
            raise ValueError("nonfinite reference plane")
        path=path-((float(clock_origin_y_m)-r[:,1])/v[:,1])[:,None]
    # The three physical outlines stay distinct. Convex polygon membership
    # tests the actual gas footprint even where a strip physically extends.
    poly=np.asarray(geometry.active_area,dtype=float)
    edge=np.roll(poly,-1,axis=0)-poly
    inside=np.ones(path.shape,dtype=bool)
    twice_area=np.sum(poly[:,0]*np.roll(poly[:,1],-1)-poly[:,1]*np.roll(poly[:,0],-1))
    for a,e in zip(poly,edge):
        inside &= (np.sign(twice_area)*(e[0]*(surface[...,1]-a[1])-e[1]*(surface[...,0]-a[0]))>=-1.e-16)
    return dict(point_xz_m=surface,transverse_m=surface@np.asarray(frame.normal),
                z_m=surface@np.asarray(frame.axis)-frame.longitudinal_m[0],
                tof_s=path/C_LIGHT,active=inside,basis_signature=topology.basis_signature)
