"""Post-cap differential-loop input. Stage 18, noiseless, ns / uA / fC."""
# tau_integrator, recovery, current limit, reset sink, gate, hold.
# ITOF055 ch6 uses hypothesis A (12.1 fC). Its threshold is not a measurement.
PARAMETERS = {
    "usenko2018_u18": (1.35, .45, 450., 0., 6.217366995280509, 9.35),
    "itof055_bench_diag": (.8228115516722292, .9738955170091275, 578.1039384115696,
                           25.932587217005004, 4.7059444298222655, 8.49575574733031)
}


def response(np, current, model):
    """Last axis sampled every 25 ps, RK4 at 5 ps. Keep first union only."""
    tp, down, imax, reset, gate, hold = PARAMETERS[model]
    if current.shape[-1]!=800 or not np.isfinite(current).all():
        raise ValueError("expected 20 ns of finite differential input")
    shape=current.shape[:-1]
    raw=current.reshape(-1,800)
    th=np.tanh
    x=np.zeros((8,len(raw)))
    x[7]=-5.
    for _ in range(18):
        x[4]=5.*th(-1.)
        x[5]=5.*th(x[4])
        x[6]=5.*th(x[5]+.875*(1.+th(.8*x[7])))
        x[7]=5.*th(x[6])

    def rhs(state, drive):
        a,b,z,f,p,q,r,v=state
        cg=imax*th(b/(imax*.22))
        vc=200.*th(z/200.)
        d=np.empty_like(state)
        d[0]=(drive-a)/.16
        d[1]=a-cg
        d[2]=cg-(z+.25*f)/tp-reset*np.maximum(0.,v)/5.
        d[3]=.1*(vc-f)
        d[4]=vc/gate-1.
        d[5]=p
        d[6]=q+.875*(1.+th(.8*v))
        d[7]=r
        diff=5.*th(d[4:])-state[4:]
        d[4:]=diff*(1./down+.5*(1./.16-1./down)*(1.+th(4.*diff)))
        return d

    dt=.005
    leading=np.full(len(raw),np.nan)
    stop=np.full(len(raw),-np.inf)
    active=np.zeros(len(raw),bool)
    for k in range(4000):
        drive=raw[:,k//5]
        a=rhs(x,drive)
        b=rhs(x+.5*dt*a,drive)
        c=rhs(x+.5*dt*b,drive)
        d=rhs(x+dt*c,drive)
        prev=x[7].copy()
        x+=dt/6.*((a+d)+2.*(b+c))
        now=x[7]
        for i in np.flatnonzero((prev>=0.)!=(now>=0.)):
            t=dt*(k+prev[i]/(prev[i]-now[i]))
            if now[i]>=0.:
                if np.isnan(leading[i]):
                    leading[i]=t
                    active[i]=True
                elif t<=stop[i]:
                    active[i]=True
            elif active[i]:
                stop[i]=t+hold
                active[i]=False
    if not np.isfinite(x).all():
        raise ValueError("nonfinite U18 state")
    valid=np.isfinite(stop)&~active
    return dict(leading_ns=leading.reshape(shape),threshold_hit=np.isfinite(leading).reshape(shape),
                tot_ns=np.where(valid,stop-leading,np.nan).reshape(shape),tot_valid=valid.reshape(shape))


def frontend(np, sampled_mV, spec, impedance):
    if impedance!=99.2 or spec.amp_scale!=1. or spec.rext_ohm!=28.:
        raise ValueError("unit-gain circuit requires 99.2 ohm differential input, Rext 28 ohm")
    model=spec.model
    tp,down,imax,reset,gate,hold=PARAMETERS[model]
    result=response(np,sampled_mV*(1000./impedance),model)
    return result,dict(model=model, diagnostic_only=spec.diagnostic_only,
        low_charge_below_200fC_uncalibrated=spec.low_charge_below_200fC_uncalibrated,
        reference="ch6 200-2000 fC, Q50 hypothesis A 12.10 fC" if spec.diagnostic_only else "U18_ASYM_04",
        source_amplitude=1.,charge_gain=1.,rext_ohm=28.,zin_diff_ohm=impedance,nominal_threshold_mV=130.,
        gate_fC=gate,hold_ns=hold,tau_pre_ns=tp,tau_down_ns=down,imax_uA=imax,reset_uA=reset,
        noise=False,jitter=False,threshold_fitted_to_detector=False,
        independent_bare_charge_spectrum_available=False,
        right_edge="open analog pulse censored at 20 ns, known digital hold retained")
