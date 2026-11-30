"""Restart the specified direct radiation chart with its entire accepted source orbit."""
from dataclasses import asdict, replace
from functools import partial
from pathlib import Path
from tempfile import NamedTemporaryFile
import json
import os

import numpy as np

from .conventions import Binary
from .hereditary import AcceptedHistory, HereditarySolution, integrate_hereditary
from .history import PanelHistory, SourcePanel
from .compressed_history import CompressedPanelHistory
from .incoming import IncomingOrbit, ParabolicOrbit, incoming_identity
from .local_reaction_chart import LocalReactionChart
from .matched_incoming import MatchedIncoming, make_matched_outer
from .ordinary_single_field import (ChartPanels, LowerOuter, LowerPanels, OneFieldTrajectory,
                                    chart_rhs, source_at)
from .scalar_clock_scattering import clock_coefficient


def resume_3pn_phasing(trajectory, stop, *, rtol=3e-10, atol=None, max_step=None,parallel_orbit=False):
    """Append accepted steps and preserve dense positions and all 68 sources back to the original join."""
    tr=trajectory
    if not isinstance(tr,OneFieldTrajectory) or not isinstance(tr.local_chart,LocalReactionChart):
        raise TypeError("Resume a trajectory from evolve_3pn_phasing.")
    previous=tr._solution
    cp=previous.checkpoint
    unit=tr.binary.G*tr.binary.mass/tr.binary.c**3
    max_step=1.e5*unit if max_step is None else max_step
    atol=rtol/100 if atol is None else atol
    outer=cp.history.incoming
    panels=LowerPanels(tr.binary,True,True,True,True,outer.adm_ratio)
    equation=partial(chart_rhs,tr.binary,tr.scale,tr.tail_of_tail,False,tr.tt_scale,
                     dict(local_chart=tr.local_chart),tr.scattering_clock_factor)
    extension=integrate_hereditary(equation,partial(source_at,tr.binary,panels),cp,stop,rtol,atol,max_step,
                                  interpolate_source=ChartPanels(tr.binary,panels),parallel_orbit=parallel_orbit)
    full=HereditarySolution(extension.checkpoint,np.r_[previous.boundaries,extension.boundaries[1:]],
                            np.concatenate((previous.dense,extension.dense)),
                            previous.rejected_steps+extension.rejected_steps)
    return replace(tr,_solution=full)


def save_3pn_phasing(tr,path):
    """Write a complete accepted history and problem definition to a new .npz file."""
    if not isinstance(tr,OneFieldTrajectory) or not isinstance(tr.local_chart,LocalReactionChart):
        raise TypeError("Save a direct phasing trajectory with an explicit chart.")
    sol=tr._solution
    cp=sol.checkpoint
    physical=isinstance(tr.orbit,(IncomingOrbit,ParabolicOrbit))
    origin = ("physical_sh" if isinstance(cp.history.incoming,MatchedIncoming)
              else "legacy_asymptotic" if physical else "finite_emitter")
    meta=dict(version=2,origin=origin,binary=asdict(tr.binary),orbit_type=type(tr.orbit).__name__,
              orbit=asdict(tr.orbit) if physical else None,identity=cp.history.identity,
              chart=asdict(tr.local_chart),scale=tr.scale,tt_scale=tr.tt_scale,
              nodes=cp.history.incoming.nodes,rejected=sol.rejected_steps,next_step=cp.next_step)
    if not physical:
        meta['finite_source_sha256']=cp.history.incoming.fingerprint
    with NamedTemporaryFile(dir=Path(path).parent) as stream:
        np.savez_compressed(stream,metadata=json.dumps(meta,allow_nan=False),boundaries=sol.boundaries,
                            dense=sol.dense,endpoint=cp.state,
                            source=np.stack([p.coefficients for p in cp.history.panels]))
        stream.flush()
        os.link(stream.name,path)


def load_3pn_phasing(path, *, finite_past=None):
    """Restore accepted dense output and the complete analytic or caller-specified exterior history."""
    with np.load(path,allow_pickle=False) as f:
        meta=json.loads(f['metadata'].item())
        cuts,dense,endpoint,coeff=(f[k] for k in ('boundaries','dense','endpoint','source'))
    if (meta['version'] not in (1,2) or cuts.ndim!=1 or len(cuts)<2 or not np.all(np.diff(cuts)>0)
            or dense.shape!=(len(cuts)-1,4,38) or endpoint.shape!=(38,)
            or coeff.shape!=(len(cuts)-1,3,68) or not all(np.isfinite(v).all() for v in (cuts,dense,endpoint,coeff))):
        raise ValueError('The archive must contain adjacent accepted states and all 68 source channels.')
    binary=Binary(**meta['binary'])
    chart=LocalReactionChart(**meta['chart'])
    cls={'ParabolicOrbit':ParabolicOrbit,'IncomingOrbit':IncomingOrbit}.get(meta['orbit_type'])
    origin = meta.get("origin") if meta["version"] == 2 else (
        "legacy_asymptotic" if cls is not None else "finite_emitter")
    if origin not in ("physical_sh","legacy_asymptotic","finite_emitter") or (
            (origin=="finite_emitter") != (cls is None)) or (origin=="physical_sh" and not chart.uses_matched_tail_map):
        raise ValueError("The checkpoint's source origin must agree with its chart and orbit.")
    if cls is None:
        from .finite_phasing import finite_outer
        orbit,outer=finite_outer(binary,finite_past,meta['nodes'],meta['scale'])
        identity=orbit.identity
        if outer.fingerprint!=meta['finite_source_sha256']:
            raise ValueError('The supplied finite history or inherited recoil differs from its checkpoint.')
    else:
        orbit=cls(**meta['orbit'])
        identity=incoming_identity(binary,orbit)
        if origin=="physical_sh":
            outer=make_matched_outer(binary,orbit,meta['nodes'],meta['scale'],chart)
        else:
            outer=LowerOuter(binary,orbit,meta['nodes'],meta['scale'],chart.ordinary_tail,True,True,True,True,True)
    if identity!=meta['identity'] or cuts[0]!=orbit.cutoff or meta['tt_scale']!=2*orbit.harmonic_scale/binary.c:
        raise ValueError('The supplied incoming data, IR cut, or start differs from the accepted trajectory.')
    panels=tuple(SourcePanel(a,b,s) for a,b,s in zip(cuts,cuts[1:],coeff))
    history=CompressedPanelHistory.from_history(PanelHistory(cuts[0],(68,),identity,panels,outer))
    cp=AcceptedHistory(endpoint,history,meta['next_step'])
    sol=HereditarySolution(cp,cuts,dense,meta['rejected'])
    return OneFieldTrajectory(binary,orbit,meta['scale'],chart.cubic_tail,False,meta['tt_scale'],True,True,
                              False,False,False,sol,-clock_coefficient(binary) if chart.cubic_tail else 0.,chart)
