"""Build relative-3PN radiation on an accepted chart trajectory and its own orbital past."""
from dataclasses import dataclass,replace
import numpy as np

from .conventions import Accuracy
from .finite_phasing import FinitePhasingPast
from .incoming_waveform import IncomingWaveform
from .ordinary_single_field import reduced_state
from .waveform_history import build_canonical_history


@dataclass
class PhasingWaveformView:
    trajectory: object
    accuracy: object
    _canonical_history: object
    state: object
    source_derivatives: int

    @property
    def binary(self):
        return self.trajectory.binary

    @property
    def history(self):
        return self.trajectory.history

    @property
    def time_span(self):
        return self.trajectory.time_span

    def recoil(self,times):
        return self.trajectory.recoil(times)


def incoming_partition(binary,orbit,length,spin,nodes,accepted,evolved_state):
    # Integrating the far kernel by parts introduces inverse powers of
    # delay. Resolve the last part of the actual incoming solution in
    # panels so the original join is an interior radiation cut, including
    # when a caller requests the join itself or its neighboring floats.
    join=orbit.cutoff
    prior=join-(orbit.time_origin-join)/2
    remote=IncomingWaveform(binary,replace(orbit,cutoff=prior),length,length,spin,6,nodes,join)
    duration=join-prior
    # Match the first accepted step on both sides of the switch from
    # prescribed to evolved samples. A broad final prefix panel would
    # estimate derivatives on a different scale from the recent source.
    minimum=min(duration/(max(8,nodes//2)),accepted[1]-accepted[0])
    count=max(8,nodes//2,int(np.ceil(np.log(duration/minimum)/np.log(1.5)))+1)
    offsets=np.geomspace(duration,minimum,count)
    cuts=np.r_[join-offsets,accepted]
    cuts[0]=prior
    def state(times):
        times=np.asarray(times,dtype=float)
        if np.all(times>=join):
            return evolved_state(times)
        shape=times.shape
        flat=times.ravel()
        old=flat<join
        x=np.empty((len(flat),3));v=np.empty_like(x)
        x[old],v[old]=map(np.asarray,zip(*(orbit.state_at(binary,t) for t in flat[old])))
        if np.any(~old):
            x[~old],v[~old]=evolved_state(flat[~old])
        return x.reshape(shape+(3,)),v.reshape(shape+(3,))
    return remote,cuts,state


def waveform_view(tr,request,executor,*,stop=None,samples=()):
    b=tr.binary
    orbit=tr.orbit
    length=orbit.harmonic_scale
    unit=b.G*b.mass/b.c**3
    from .matched_incoming import MatchedIncoming
    finite=isinstance(orbit,FinitePhasingPast)
    physical_incoming=isinstance(tr.history.incoming,MatchedIncoming)
    if request is None:
        request=Accuracy(waveform_pn=3.,harmonic_scales=(length,length),incoming_infrared_scale=length,
                         incoming_waveform_nodes=max(8,tr.history.incoming.nodes),
                         radiative_scale=unit,radiative_tail_split_time=7680*unit)
    if (not isinstance(request,Accuracy) or request.waveform_pn!=3. or request.retain_memory_excess
            or request.harmonic_scales!=(length,length) or request.incoming_infrared_scale!=length):
        raise ValueError('Request grade-six radiation at the same harmonic and IR length.')
    if request.radiative_tail_split_time is None:
        request=replace(request,radiative_tail_split_time=7680*unit)
    accepted=tr.boundaries
    if stop is not None:
        if not np.isfinite(stop) or not accepted[0]<=stop<=accepted[-1]:
            raise ValueError("The radiation cuts must be covered by the accepted phasing trajectory.")
        idx=max(1,np.searchsorted(accepted,stop))
        accepted=accepted[:idx+1]
    probes=np.asarray(samples)
    if np.any(probes<tr.time_span[0]) or np.any(probes>tr.time_span[1]):
        raise ValueError("Every requested radiation cut must follow the joined initial state.")
    if finite:
        if orbit.current_dipole is None:
            raise ValueError("A finite orbit requires its conserved Newtonian current dipole for canonical radiation.")
        mass={0:b.mass,2:orbit.adm_mass_correction}
        spin={0:np.asarray(orbit.current_dipole)}
        incoming=None
        cuts = np.r_[orbit.sample_grid(request.incoming_waveform_nodes)[:-1], accepted]
        # The supplied y,w and the evolved y,w are one source coordinate
        # throughout. The ordinary-tail map to the readout starts at c^-8,
        # beyond the fixed-history waveform through c^-6.
        def state(times):
            times=np.asarray(times,dtype=float)
            samples=[]
            for t in times.ravel():
                if t<=orbit.cutoff:
                    samples.append(np.concatenate(orbit.state(float(t))))
                else:
                    samples.append(reduced_state(b,tr._solution([t])[:,0])[:6])
            array=np.stack(samples).reshape(times.shape+(6,))
            return array[...,:3],array[...,3:]
    else:
        mass,spin=orbit.conserved_charges(b)
        incoming,cuts,state=incoming_partition(b,orbit,length,spin,request.incoming_waveform_nodes,
                                               accepted,tr.state if physical_incoming else tr.state_in_reduced_chart)
    history=build_canonical_history(b,cuts,state,mass,spin,length,length,6,incoming,executor=executor)
    # On a physically matched incoming orbit, sample the same SH coordinates
    # on both sides of its join. The canonical flux supplies M^(order-1) at
    # every sample. Differentiate its common causal interpolant for H and N.
    return PhasingWaveformView(tr,request,history,state,1 if physical_incoming else 2)
