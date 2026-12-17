"""Portable generalized EM and MTL synthesis context."""

class ConfiguredSynthesis:
    """A checked EM-to-waveform path for a compiled, uniform detector.

    propagate_test_current uses external charge-velocity moments. Real
    micro-library ingestion is allowed only after the verified source contract.
    A test input never gets a real-avalanche qualification from this class.
    """

    def __init__(self,config,operation,*,portable_library=None):
        from em4 import Model
        from copper import CopperLine4
        from geometry_compile import compile_geometry
        from port_topology import compile_topology
        from source_contract import require_operation

        self.config = config
        self.operation = operation
        self.geometry = compile_geometry(config.geometry,config.operating)
        require_operation(config,operation,self.geometry,portable_library=portable_library)
        self.topology = compile_topology(self.geometry,config.experiment.network)
        self.model = Model.from_compiled(self.geometry,self.topology,config.operating,
            config.simulation.numerical,source_contract=config.simulation.source_contract,
            compatibility=config.simulation.compatibility)
        self.reference = self.model.reference()
        self.line = None
        self.pins = self.lead = None
        if operation != "solve_em":
            network = config.experiment.network
            roughness="causal_ed" if config.simulation.compatibility.startswith("itof_4stack_v12_") else "smooth"
            self.line = CopperLine4.from_compiled(self.geometry,self.topology,self.reference,roughness)
            if network.pin_model=="itof_4stack_twin_pins_v1":
                from lead_line import LeadLine4
                from twin_pins import VerticalTwinPins4
                self.pins = VerticalTwinPins4.from_network(self.model.geometry,network,self.topology)
                self.lead = LeadLine4.from_network(network,self.topology)
            elif (network.pin_model not in ("ideal_end_fuse","itof_4stack_radial_pins_v1") or network.lead_model!="none"):
                raise ValueError("UNSUPPORTED_PIN_OR_LEAD_MODEL: explicit supported combination required")

    def mode(self,s,solution):
        if self.line is None:
            raise ValueError("EM-only context cannot propagate a source")
        return self.line.frequency(s,shunt_per_m=solution.shunt)

    def terminal(self,mode):
        from mtl4 import TopologyTermination
        if mode.line is not self.line or mode.line.basis_signature!=self.topology.basis_signature:
            raise ValueError("PORT_BASIS_MISMATCH: mode and synthesis context")
        network=self.config.experiment.network
        if self.pins is None and network.pin_model=="ideal_end_fuse":
            return TopologyTermination(mode,self.topology,network.frontend_input_impedance_ohm)
        r = network.r_match_ohm
        r = float("inf") if r is None else r
        if self.pins is None:
            if network.frontend_input_impedance_ohm!=100.:
                raise ValueError("legacy radial load requires the frozen symmetric 50 ohm shunts")
            return mode.terminate(r,**dict(network.pin_parameters))
        return self.pins.terminate(mode,self.lead,r)

    def ray_hits(self,np,cohort,instance):
        from tracks import configured_intersections
        if instance.anchor_plane!="stack_center" or instance.geometry!=self.config.geometry:
            raise ValueError("configured uniform synthesis requires the declared detector stack centre")
        return configured_intersections(np,cohort,self.geometry,self.topology,
            body_to_world=instance.rigid_transform.rotation,
            center_world_m=instance.rigid_transform.translation_m,
            gap_y_m=self.model.geometry.gap_y_m)

    def gap_weights(self,np,s,hits):
        """Return tagged gap-specific coefficients from resolved transverse coordinates."""
        if hits["basis_signature"]!=self.topology.basis_signature:
            raise ValueError("PORT_BASIS_MISMATCH: gap samples and EM")
        x = self.model.probe_coordinate(hits["point_xz_m"])
        shape = x.shape
        positions = x.ravel()
        gaps = np.arange(positions.size)%shape[1]
        data = np.empty((positions.size,len(self.topology.conductor_ids)),dtype=np.complex128)
        field = None
        for start in range(0,len(positions),128):
            end=min(start+128,len(positions))
            field=self.model.solve(s,x_m=positions[start:end],interpolate=False)
            data[start:end]=field.weights[np.arange(end-start),gaps[start:end]]
        if field is None:
            raise ValueError("empty source cohort")
        return field,data.reshape(shape+(data.shape[-1],))

    def propagate(self,np,s,hits,source):
        """Declared test-current or admitted reference-current spectrum."""
        from inclined import configured_arrivals
        field,w = self.gap_weights(np,s,hits)
        mode = self.mode(s,field)
        term = self.terminal(mode)
        norm = self.model.reference_weighting_field_per_m
        if self.operation=="propagate_test_current" and norm is not None:
            source = np.asarray(source)*norm
        a,b = configured_arrivals(np,mode,hits,w,source,normalized=(norm is not None))
        if hasattr(term,"observe"):
            return term.observe(a,b)
        cross = (term.to_diff_V@term.return_path).T
        direct = term.to_diff_V.T
        return a@direct+b@cross,b@direct+a@cross

    def waveform(self,np,hits,source_spectrum):
        """Propagate and invert a full Laplace spectral grid with explicit units."""
        policy = self.config.simulation.numerical
        n,dt,shift = policy.fft_length,policy.sample_period_s,policy.laplace_shift_per_s
        frequency=shift+2j*np.pi*np.fft.rfftfreq(n,dt)
        a=np.asarray(source_spectrum)
        if a.shape!=(len(frequency),)+hits["active"].shape or not np.isfinite(a).all():
            raise ValueError("external spectrum must contain a finite current for every point/gap")
        ends=[self.propagate(np,s,hits,current) for s,current in zip(frequency,a)]
        waveforms=[]
        real_nyquist=[]
        for rows in zip(*ends):
            freq=np.stack(rows,axis=-1)
            # Real time data require a single real Nyquist coefficient.
            peak=max(float(np.max(np.abs(freq))),np.finfo(float).tiny)
            real_nyquist.append(float(np.max(np.abs(freq[...,-1].imag))/peak))
            freq[...,-1]=freq[...,-1].real
            freq[...,0]=freq[...,0].real
            waveforms.append(np.fft.irfft(freq,n=n,axis=-1)*np.exp(shift*np.arange(n)*dt))
        return dict(voltage_V=tuple(waveforms),dt_s=dt,basis_signature=self.topology.basis_signature,
                    nyquist_relative_imaginary_discarded=real_nyquist,
                    source_representation=("external_test_charge_velocity_moment" if
                        self.operation=="propagate_test_current" else "qualified_reference_current"))
