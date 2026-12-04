# coding: utf-8

"""
Column production methods related to generic event weights.
"""

from __future__ import annotations

import re
import copy
import functools

import law

from columnflow.production import Producer, producer
from columnflow.production.normalization import stitched_normalization_weights

from columnflow.production.cms.electron import electron_weights
from columnflow.production.cms.muon import muon_weights
from columnflow.production.cms.pileup import pu_weight
from columnflow.production.cms.pdf import pdf_weights
from columnflow.production.cms.scale import murmuf_weights
from columnflow.production.cms.parton_shower import ps_weights

from columnflow.util import maybe_import, safe_div, load_correction_set
from columnflow.columnar_util import set_ak_column, flat_np_view
from columnflow.types import Any

from zttpol.production.tau import tau_weights
#from zttpol.production.muon import muon_weights

ak = maybe_import("awkward")
np = maybe_import("numpy")

logger = law.logger.get_logger(__name__)

# helper
set_ak_column_f32 = functools.partial(set_ak_column, value_type=np.float32)

# ------------------------------------- #
#     Scale MC Weight : -1 or +1        #
# ------------------------------------- #
@producer(
    uses={"mc_weight"},
    produces={"mc_weight"},
    mc_only=True,
)
def scale_mc_weight(self: Producer, events: ak.Array, **kwargs) -> ak.Array:
    mc_weight = np.sign(events.mc_weight)
    events = set_ak_column(events, "mc_weight", mc_weight, value_type=np.float32)

    return events



# ------------------------------------- #
#            Electron Weight            #
# ------------------------------------- #
electron_id_weights = electron_weights.derive(
    "electron_id_weights",
    cls_dict={
        "get_electron_file": (lambda self, external_files: external_files.electron_sf),
        "get_electron_config": (lambda self: self.config_inst.x.electron_id_sf),
        "use_supercluster_eta": True,
        "weight_name": "electron_id_weight",
    },
)
electron_reco_weights = electron_weights.derive(
    "electron_reco_weights",
    cls_dict={
        "get_electron_file": (lambda self, external_files: external_files.electron_sf),
        "get_electron_config": (lambda self: self.config_inst.x.electron_reco_sf),
        "use_supercluster_eta": True,
        "weight_name": "electron_reco_weight",
    },
)
# ------------------------------------- #
#              Muon Weight              #
# ------------------------------------- #
muon_id_weights = muon_weights.derive(
    "muon_id_weights",
    cls_dict={
        "get_muon_file": (lambda self, external_files: external_files.muon_sf),
        "get_muon_config": (lambda self: self.config_inst.x.muon_id_sf),
        "weight_name": "muon_id_weight",
    },
)
muon_iso_weights = muon_weights.derive(
    "muon_iso_weights",
    cls_dict={
        "get_muon_file": (lambda self, external_files: external_files.muon_sf),
        "get_muon_config": (lambda self: self.config_inst.x.muon_iso_sf),
        "weight_name": "muon_iso_weight",
    },
)
muon_IsoMu24_trigger_weights = muon_weights.derive(
    "muon_single_trigger_weights",
    cls_dict={
        "get_muon_file": (lambda self, external_files: external_files.muon_sf),
        "get_muon_config": (lambda self: self.config_inst.x.muon_single_trigger_sf),
        "weight_name": "mutau_single_trigger_weight"
    }
)
#muon_cross_trigger_muleg_weights = muon_weights.derive(
#    "muon_cross_trigger_leg_1_weights",
#    cls_dict={
#        "get_muon_file": (lambda self, external_files: external_files.muleg_cross_trigger_sf),
#        "get_muon_config": (lambda self: self.config_inst.x.muon_single_trigger_sf),
#        "weight_name": "muon_cross_trigger_leg_1_weight"
#    }
#)

# Use muon_IsoMu24_trigger_weights in the func below
# to use the pt and trigger_id condition
@producer(
    uses={
        "Muon.{pt,eta,phi,mass}",
        "single_triggered",
        muon_IsoMu24_trigger_weights,
    },
    produces={
        muon_IsoMu24_trigger_weights,
    },
)
def muon_single_trigger_weights(
    self: Producer,
    events: ak.Array,
    **kwargs,
) -> ak.Array:
    """
    Calculate the single-muon trigger SF weight.
    """

    # Trigger SF is only defined for pT >= 26 GeV.
    # Clamp pT only in the temporary array used for SF evaluation.
    trigger_sf_events = set_ak_column_f32(
        events,
        "Muon.pt",
        ak.where(events.Muon.pt >= 26.0, events.Muon.pt, 26.0),
    )

    flat_muon_pt = ak.Array(flat_np_view(events.Muon.pt[:,0:1]))
    
    trigger_sf_events = self[muon_IsoMu24_trigger_weights](
        trigger_sf_events,
        **kwargs,
    )

    for route in self[muon_IsoMu24_trigger_weights].produced_columns:
        events = set_ak_column_f32(
            events,
            route,
            ak.where(
                (flat_muon_pt >= 26.0) & events.single_triggered,
                route.apply(trigger_sf_events),
                1.0,
            ),
        )

    del trigger_sf_events

    return events



@producer(
    uses={
        "Muon.{pt,eta,phi,mass}",
        "Tau.{pt,eta,phi,mass,decayMode}",
        "cross_triggered",
    },
    produces={
        "mutau_cross_trigger_weight",
        "mutau_cross_trigger_weight_{mu,tau}_{up,down}",
        "mutau_cross_trigger_weight_tau_dm{0,1,10,11}_{up,down}",
    },
)
def muon_cross_trigger_weights(
    self: Producer,
    events: ak.Array,
    **kwargs,
) -> ak.Array:
    """
    Calculate the single-muon trigger SF weight.
    """
    ak_mupt = ak.where(events.Muon.pt >= 200.0, 199.9, events.Muon.pt)
    muon_pt = flat_np_view(ak_mupt[:,0:1])
    muon_abseta = np.abs(flat_np_view(events.Muon.eta[:,0:1]))

    tau_pt = flat_np_view(ak.where(events.Tau.pt <= 39.598, 39.6, events.Tau.pt))
    logger.warning("For trigger SF in 2018, tau leg eff is measured for tau pt starting from 39.598")
    tau_dm = flat_np_view(events.Tau.decayMode)
    tau_trigtype = 'mutau'
    tau_wp = self.config_inst.x.tauIDWPs_config[self.config_inst.x.deep_tau_tagger]['vs_j'][self.config_inst.x.channel]
    tau_corrtype = 'sf'
    #from IPython import embed; embed()
    cross_trig_mask = events.cross_triggered & ak.Array(muon_pt < 26.0)
    
    mu_leg_sf = self.xtrig_leg1_corrector(muon_pt, muon_abseta, 'nom')
    mu_leg_sf = ak.where(cross_trig_mask, mu_leg_sf, 1.0)
    tau_leg_sf = self.xtrig_leg2_corrector(tau_pt, tau_dm, tau_trigtype, tau_wp, tau_corrtype, 'nom')
    tau_leg_sf = ak.where(cross_trig_mask, tau_leg_sf, 1.0)
    
    mutau_trig_sf = mu_leg_sf * tau_leg_sf
    events = set_ak_column_f32(events, 'mutau_cross_trigger_weight', mutau_trig_sf)
    
    
    for shift in ['up','down']:
        mu_leg_sf_shifted = self.xtrig_leg1_corrector(muon_pt, muon_abseta, shift)
        mu_leg_sf_shifted = ak.where(cross_trig_mask, mu_leg_sf_shifted, 1.0)
        events = set_ak_column_f32(events,
                                   f'mutau_cross_trigger_weight_mu_{shift}',
                                   mu_leg_sf_shifted*tau_leg_sf)
        tau_leg_sf_shifted = self.xtrig_leg2_corrector(tau_pt, tau_dm, tau_trigtype, tau_wp, tau_corrtype, shift)
        tau_leg_sf_shifted = ak.where(cross_trig_mask, tau_leg_sf_shifted, 1.0)
        events = set_ak_column_f32(events,
                                   f'mutau_cross_trigger_weight_tau_{shift}',
                                   mu_leg_sf*tau_leg_sf_shifted)
        
        for dm in [0,1,10,11]:
            dm_mask = cross_trig_mask & ak.Array(tau_dm == dm)
            events = set_ak_column_f32(events,
                                       f'mutau_cross_trigger_weight_tau_dm{dm}_{shift}',
                                       ak.where(dm_mask, mu_leg_sf*tau_leg_sf_shifted, 1.0))
            
    #from IPython import embed; embed()
    
    return events


@muon_cross_trigger_weights.requires
def muon_cross_trigger_weights_requires(self: Producer,
                                        task: law.Task,
                                        reqs: dict) -> None:
    if "external_files" in reqs:
        return
    
    from columnflow.tasks.external import BundleExternalFiles
    reqs["external_files"] = BundleExternalFiles.req(task)

    
@muon_cross_trigger_weights.setup
def muon_cross_trigger_weights_setup(
        self: Producer,
        task: law.Task,
        reqs: dict,
        inputs: dict,
        reader_targets: law.util.InsertableDict,
) -> None:
    bundle = reqs["external_files"]
    leg1_file = bundle.files.muleg_cross_trigger_sf
    leg2_file = bundle.files.tau_sf
    leg1_path = leg1_file.path
    leg2_path = leg2_file.path
    
    import correctionlib

    # retrieve leg-1 correctionset
    
    if leg1_path.endswith('root'):

        from correctionlib import schemav2 as s
        import uproot

        def load_trigger_sf(path):
            with uproot.open(path) as f:
                data_hist = f["data_trg_eff"]
                mc_hist = f["ZLL_trg_eff"]

                data, pt_edges, eta_edges = data_hist.to_numpy(flow=False)
                mc, mc_pt_edges, mc_eta_edges = mc_hist.to_numpy(flow=False)

                if not (
                        np.array_equal(pt_edges, mc_pt_edges)
                        and np.array_equal(eta_edges, mc_eta_edges)
                ):
                    raise ValueError("Data and MC trigger histograms have different binning")

                # Require stored bin errors for the efficiency histograms.
                if not (data_hist.weighted and mc_hist.weighted):
                    raise ValueError("Both trigger efficiency histograms need stored bin errors")

                data_err = data_hist.errors(flow=False)
                mc_err = mc_hist.errors(flow=False)

            invalid = ~np.isfinite(mc) | (mc <= 0)
            if np.any(invalid):
                raise ValueError(
                    f"Undefined trigger SF in {np.count_nonzero(invalid)} bins "
                    "with nonpositive or nonfinite MC efficiency"
                )

            sf = data / mc
            sf_err = np.hypot(data_err / mc, sf * mc_err / mc)
            if not (np.all(np.isfinite(sf)) and np.all(np.isfinite(sf_err))):
                raise ValueError("Trigger SF or uncertainty contains nonfinite values")

            variations = {
                "nom": sf,
                "up": sf + sf_err,
                "down": np.maximum(sf - sf_err, 0.0),
            }

            correction = s.Correction(
                name="trigger_sf",
                version=1,
                inputs=[
                    s.Variable(name="pt", type="real"),
                    s.Variable(name="abseta", type="real"),
                    s.Variable(name="variation", type="string"),
                ],
                output=s.Variable(name="weight", type="real"),
                data=s.Category(
                    nodetype="category",
                    input="variation",
                    content=[
                        s.CategoryItem(
                            key=variation,
                            value=s.MultiBinning(
                                nodetype="multibinning",
                                inputs=["pt", "abseta"],
                                edges=[pt_edges.tolist(), eta_edges.tolist()],
                                content=values.ravel(order="C").tolist(),
                                flow="error",
                            ),
                        )
                        for variation, values in variations.items()
                    ],
                ),
            )

            schema = s.CorrectionSet(schema_version=2, corrections=[correction])
            return correctionlib.CorrectionSet.from_string(
                schema.model_dump_json(exclude_none=True)
            )["trigger_sf"]


        self.xtrig_leg1_corrector = load_trigger_sf(leg1_path)

    else:
        correctionlib.highlevel.Correction.__call__ = correctionlib.highlevel.Correction.evaluate
        correction_set = correctionlib.CorrectionSet.from_string(
            zpt_file.load(formatter="gzip").decode("utf-8"),
        )
        self.xtrig_leg1_corrector    = correction_set["DY_pTll_reweighting"]
            
    # retrieve leg-2 correctionset
    correctionlib.highlevel.Correction.__call__ = correctionlib.highlevel.Correction.evaluate
    correction_set = correctionlib.CorrectionSet.from_string(
        leg2_file.load(formatter="gzip").decode("utf-8"),
    )
    self.xtrig_leg2_corrector    = correction_set["tau_trigger"]
    
    

@producer(
    uses={
        "Muon.pt",
        "single_triggered",
        #"cross_triggered",
        muon_single_trigger_weights,
        #muon_cross_trigger_weights,
    },
    produces={
        muon_single_trigger_weights,
        #muon_cross_trigger_weights,
        "trigger_weight",
        "trigger_weight_mu_{up,down}",
        #"trigger_weight_tau_dm{0,1,10,11}_{up,down}",
    },
)
def muon_trigger_weights(
    self: Producer,
    events: ak.Array,
    **kwargs,
) -> ak.Array:

    events = self[muon_single_trigger_weights](events, **kwargs)
    use_cross_trigger = self.config_inst.x("use_muon_cross_trigger", True)

    if use_cross_trigger:
        events = self[muon_cross_trigger_weights](events, **kwargs)

    trigger_weight = events.mutau_single_trigger_weight
    if use_cross_trigger:
        trigger_weight = events.mutau_single_trigger_weight * events.mutau_cross_trigger_weight

    events = set_ak_column_f32(events,
                               "trigger_weight",
                               trigger_weight)
    
    for shift in ["up","down"]:
        trigger_weight_mu_shift = events[f"mutau_single_trigger_weight_{shift}"]
        if use_cross_trigger:
            trigger_weight_mu_shift = trigger_weight_mu_shift * events[f"mutau_cross_trigger_weight_mu_{shift}"]

        events = set_ak_column_f32(events,
                                   f"trigger_weight_mu_{shift}",
                                   trigger_weight_mu_shift)
        if use_cross_trigger:
            for dm in [0,1,10,11]:
                trigger_weight_tau_shift = events["mutau_single_trigger_weight"] * events[f"mutau_cross_trigger_weight_tau_dm{dm}_{shift}"]
                events = set_ak_column_f32(events,
                                           f"trigger_weight_tau_dm{dm}_{shift}",
                                           trigger_weight_tau_shift)
            


    #from IPython import embed; embed()
    return events


@muon_trigger_weights.init
def muon_trigger_weights_init(self: Producer) -> None:
    if self.config_inst.x("use_muon_cross_trigger", True):
        self.uses |= {"cross_triggered", muon_cross_trigger_weights}
        self.produces |= {
            muon_cross_trigger_weights,
            "trigger_weight_tau_dm{0,1,10,11}_{up,down}",
        }


"""
@producer(
    uses={
        "Muon.{pt,eta,phi,mass}",
        "single_triggered",
        muon_IsoMu24_trigger_weights,
    },
    produces={
        *[f"trigger_weight{tag}" for tag in ["", "_up", "_down"]],
    },
)
def muon_trigger_weights(self: Producer,
                         events: ak.Array,
                         **kwargs) -> ak.Array:
    # compute muon trigger SF weights (NOTE: trigger SFs are only defined for muons with
    # pt > 26 GeV, so create a copy of the events array with with all muon pt < 26 GeV set to 26 GeV)
    trigger_sf_events = set_ak_column_f32(events, "Muon.pt", ak.where(events.Muon.pt >= 26., events.Muon.pt, 26.))
    trigger_sf_events = self[muon_IsoMu24_trigger_weights](trigger_sf_events, **kwargs)
    for route in self[muon_IsoMu24_trigger_weights].produced_columns:
        events = set_ak_column_f32(events, route, ak.where(events.single_triggered,
                                                           route.apply(trigger_sf_events),
                                                           1.0))
    # memory cleanup
    del trigger_sf_events

    return events
"""

# ----------------------------------------------------- #
#              Electron-Muon Trigger Weight             #
# ----------------------------------------------------- #

@producer(
    uses={
        "Muon.{pt,eta,phi,mass}", "Electron.{pt,eta,phi,mass}",
        "cross_e_mu_triggered",
    },
    # produces defined in init
    mc_only=True,
    get_file=(lambda self, external_files: external_files.emu_xtrig_eff),
    get_sf_config=(lambda self: self.config_inst.x.emu_xtrig_sf),
)
def emu_xtrigger_weights(self: Producer, events: ak.Array, **kwargs) -> ak.Array:

    LEGS = ("mu8", "mu23", "el12", "el23")

    mu_pt, mu_eta = events.Muon.pt, abs(events.Muon.eta)
    el_pt, el_eta = events.Electron.pt, abs(events.Electron.eta)

    emu = events.cross_e_mu_triggered

    # kinematics of the selected events only
    kin = {
        "mu8": (mu_pt[emu], mu_eta[emu]), "mu23": (mu_pt[emu], mu_eta[emu]),
        "el12": (el_pt[emu], el_eta[emu]), "el23": (el_pt[emu], el_eta[emu]),
    }

    # per-leg efficiency
    def leg_eff(leg, sample, syst):
        pt_jagged, eta_jagged = kin[leg]
        counts = ak.num(pt_jagged)
        pt_flat = ak.flatten(pt_jagged)
        eta_flat = ak.flatten(eta_jagged)
        corr = self.correctors[leg][sample]
        eff = ak.unflatten(
            corr.evaluate(syst, pt_flat, eta_flat),
            counts=counts,
        )
        return eff

    effs = {
        (leg, sample, syst): leg_eff(leg, sample, syst)
        for leg in LEGS for sample in ("data", "mc") for syst in ("nominal", "systup", "systdown")
    }

    # OR of Mu23_Ele12 and Mu8_Ele23; `shift` replaces one efficiency by its variation
    def sf_value(shift=None):
        def or_eff(sample):
            e = {leg: effs[(leg, sample, "nominal")] for leg in LEGS}
            if shift is not None and shift[1] == sample:
                e[shift[0]] = effs[shift]
            return e["mu23"] * e["el12"] + e["mu8"] * e["el23"] - e["mu23"] * e["el23"]

        data, mc = or_eff("data"), or_eff("mc")
        return ak.where(mc > 0, data / mc, ak.ones_like(data))

    nom = sf_value()

    # 8 independent sources (4 legs x data/MC), added in quadrature
    up_sq, down_sq = ak.zeros_like(nom), ak.zeros_like(nom)
    for leg in LEGS:
        for sample in ("data", "mc"):
            plus, minus = sf_value((leg, sample, "systup")), sf_value((leg, sample, "systdown"))
            up_sq = up_sq + np.maximum(np.maximum(plus, minus) - nom, 0.0) ** 2
            down_sq = down_sq + np.maximum(nom - np.minimum(plus, minus), 0.0) ** 2

    sf_up = nom + np.sqrt(up_sq)
    sf_down = ak.where((nom - np.sqrt(down_sq) > 0), nom - np.sqrt(down_sq), 0.0)

    weights = {"": nom, "_up": sf_up, "_down": sf_down}

    for postfix in ["", "_up", "_down"]:
        events = set_ak_column_f32(events, f"trigger_weight{postfix}", weights[postfix])

    return events


@emu_xtrigger_weights.init
def emu_xtrigger_weights_init(self: Producer, **kwargs) -> None:
    super(emu_xtrigger_weights, self).init_func(**kwargs)

    # add the product of nominal and up/down variations to produced columns
    self.produces.add("trigger_weight")
    self.produces.add("trigger_weight_up")
    self.produces.add("trigger_weight_down")


@emu_xtrigger_weights.requires
def emu_xtrigger_weights_requires(self: Producer, task: law.Task, reqs: dict, **kwargs) -> None:
    super(emu_xtrigger_weights, self).requires_func(task=task, reqs=reqs, **kwargs)
    if "external_files" in reqs:
        return
    from columnflow.tasks.external import BundleExternalFiles
    reqs["external_files"] = BundleExternalFiles.req(task)


@emu_xtrigger_weights.setup
def emu_xtrigger_weights_setup(
    self: Producer, task: law.Task, reqs: dict, inputs: dict,
    reader_targets: law.util.InsertableDict, **kwargs,
) -> None:
    super(emu_xtrigger_weights, self).setup_func(
        task=task, reqs=reqs, inputs=inputs, reader_targets=reader_targets, **kwargs,
    )
    bundle = reqs["external_files"]
    correction_set = load_correction_set(self.get_file(bundle.files))

    self.sf_config = self.get_sf_config()
    self.correctors = {
        leg: {sample: correction_set[name] for sample, name in samples.items()}
        for leg, samples in self.sf_config["correctors"].items()
    }

# ------------------------------------- #
#              TauID Weight             #
# ------------------------------------- #
tau_id_weights = tau_weights.derive(
    "tau_id_weights",
    cls_dict={
        "get_tau_file": (lambda self, external_files: external_files.tau_sf),
        "get_tau_config": (lambda self: self.config_inst.x.tau_id_sf),
        "weight_name": "tau_id_weight",
    },
)




# ------------------------------------- #
#       Normalized PileUp Weight        #
# ------------------------------------- #
@producer(
    uses={
        pu_weight.PRODUCES,
        "process_id"
    },
    mc_only=True,
)
def normalized_pu_weight(self: Producer, events: ak.Array, **kwargs) -> ak.Array:
    for weight_name in self.pu_weight_names:
        # create a weight vector starting with ones
        norm_weight_per_pid = np.ones(len(events), dtype=np.float32)

        # fill weights with a new mask per unique process id (mostly just one)
        for pid in self.unique_process_ids:
            pid_mask = events.process_id == pid
            norm_weight_per_pid[pid_mask] = self.ratio_per_pid[weight_name][pid]

        # multiply with actual weight
        norm_weight_per_pid = norm_weight_per_pid * events[weight_name]

        # store it
        norm_weight_per_pid = ak.values_astype(norm_weight_per_pid, np.float32)
        events = set_ak_column_f32(events, f"normalized_{weight_name}", norm_weight_per_pid)

    return events


@normalized_pu_weight.post_init
def normalized_pu_weight_post_init(self: Producer, task: law.Task, **kwargs) -> None:
    super(normalized_pu_weight, self).post_init_func(task=task, **kwargs)

    # remember pu columns to read and produce
    self.pu_weight_names = {
        weight_name
        for weight_name in map(str, self[pu_weight].produced_columns)
        if (
            weight_name.startswith("pu_weight") and
            (task.global_shift_inst.is_nominal or not weight_name.endswith(("_up", "_down")))
        )
    }
    # adjust columns
    self.uses -= {pu_weight.PRODUCES}
    self.uses |= self.pu_weight_names
    self.produces |= {f"normalized_{weight_name}" for weight_name in self.pu_weight_names}


@normalized_pu_weight.requires
def normalized_pu_weight_requires(self: Producer, task: law.Task, reqs: dict, **kwargs) -> None:
    super(normalized_pu_weight, self).requires_func(task=task, reqs=reqs, **kwargs)

    from columnflow.tasks.selection import MergeSelectionStats
    reqs["selection_stats"] = MergeSelectionStats.req_different_branching(
        task,
        branch=-1 if task.is_workflow() else 0,
    )


@normalized_pu_weight.setup
def normalized_pu_weight_setup(self: Producer, task: law.Task, inputs: dict, **kwargs) -> None:
    super(normalized_pu_weight, self).setup_func(task=task, inputs=inputs, **kwargs)

    
    # load the selection stats
    #selection_stats = task.cached_value(
    #    key="selection_stats",
    #    func=lambda: inputs["selection_stats"]["collection"][0]["stats"].load(formatter="json"),
    #)
    selection_stats = task.cached_value(
        key="selection_stats",
        func=lambda: inputs["selection_stats"]["stats"].load(formatter="json"),
    )

    # get the unique process ids in that dataset
    key = "sum_mc_weight_pu_weight_per_process"
    self.unique_process_ids = list(map(int, selection_stats[key].keys()))

    # helper to get numerators and denominators
    def numerator_per_pid(pid):
        key = "sum_mc_weight_per_process"
        return selection_stats[key].get(str(pid), 0.0)

    def denominator_per_pid(weight_name, pid):
        key = f"sum_mc_weight_{weight_name}_per_process"
        return selection_stats[key].get(str(pid), 0.0)

    # extract the ratio per weight and pid
    self.ratio_per_pid = {
        weight_name: {
            pid: safe_div(numerator_per_pid(pid), denominator_per_pid(weight_name, pid))
            for pid in self.unique_process_ids
        }
        for weight_name in (str(route) for route in self[pu_weight].produced_columns)
        if weight_name.startswith("pu_weight")
    }


# ------------------------------------- #
#         Normalized Pdf Weight         #
# ------------------------------------- #
@producer(
    uses={
        pdf_weights.PRODUCES
    },
    mc_only=True,
)
def normalized_pdf_weight(self: Producer, events: ak.Array, **kwargs) -> ak.Array:
    for weight_name in self.pdf_weight_names:
        # create the normalized weight
        avg = self.average_pdf_weights[weight_name]
        normalized_weight = events[weight_name] / avg

        # store it
        events = set_ak_column_f32(events, f"normalized_{weight_name}", normalized_weight)

    return events


@normalized_pdf_weight.post_init
def normalized_pdf_weight_post_init(self: Producer, task: law.Task, **kwargs) -> None:
    super(normalized_pdf_weight, self).post_init_func(task=task, **kwargs)

    # remember pdf columns to read and produce
    self.pdf_weight_names = {
        weight_name
        for weight_name in map(str, self[pdf_weights].produced_columns)
        if (
            weight_name.startswith("pdf_weight") and
            (task.global_shift_inst.is_nominal or not weight_name.endswith(("_up", "_down")))
        )
    }
    # adjust columns
    self.uses.clear()
    self.uses |= self.pdf_weight_names
    self.produces |= {f"normalized_{weight_name}" for weight_name in self.pdf_weight_names}


@normalized_pdf_weight.requires
def normalized_pdf_weight_requires(self: Producer, task: law.Task, reqs: dict, **kwargs) -> None:
    super(normalized_pdf_weight, self).requires_func(task=task, reqs=reqs, **kwargs)

    from columnflow.tasks.selection import MergeSelectionStats
    reqs["selection_stats"] = MergeSelectionStats.req_different_branching(
        task,
        branch=-1 if task.is_workflow() else 0,
    )


@normalized_pdf_weight.setup
def normalized_pdf_weight_setup(self: Producer, task: law.Task, inputs: dict, **kwargs) -> None:
    super(normalized_pdf_weight, self).setup_func(task=task, inputs=inputs, **kwargs)

    # load the selection stats
    selection_stats = task.cached_value(
        key="selection_stats",
        func=lambda: inputs["selection_stats"]["stats"].load(formatter="json"),
    )
    
    # save average weights
    self.average_pdf_weights = {
        weight_name: safe_div(selection_stats[f"sum_{weight_name}"], selection_stats["num_events"])
        for weight_name in self.pdf_weight_names
    }


# variation of the pdf weights producer that does not store up and down shifted weights
# but that stores all available pdf weights for the full treatment based on histograms
all_pdf_weights = pdf_weights.derive("all_pdf_weights", cls_dict={"store_all_weights": True})


# ------------------------------------- #
#    Normalized renorm and fact scale   #
# ------------------------------------- #
@producer(
    uses={murmuf_weights.PRODUCES},
    mc_only=True,
)
def normalized_murmuf_weight(self: Producer, events: ak.Array, **kwargs) -> ak.Array:
    for weight_name in self.mu_weight_names:
        # create the normalized weight
        avg = self.average_mu_weights[weight_name]
        normalized_weight = events[weight_name] / avg

        # store it
        events = set_ak_column_f32(events, f"normalized_{weight_name}", normalized_weight)

    return events


@normalized_murmuf_weight.post_init
def normalized_murmuf_weight_post_init(self: Producer, task: law.Task, **kwargs) -> None:
    super(normalized_murmuf_weight, self).post_init_func(task=task, **kwargs)

    # remember mur/muf columns to read and produce
    self.mu_weight_names = {
        weight_name
        for weight_name in map(str, self[murmuf_weights].produced_columns)
        if (
            weight_name.startswith("murmuf_weight") and
            (task.global_shift_inst.is_nominal or not weight_name.endswith(("_up", "_down")))
        )
    }
    # adjust columns
    self.uses.clear()
    self.uses |= self.mu_weight_names
    self.produces |= {f"normalized_{weight_name}" for weight_name in self.mu_weight_names}


@normalized_murmuf_weight.requires
def normalized_murmuf_weight_requires(self: Producer, task: law.Task, reqs: dict, **kwargs) -> None:
    super(normalized_murmuf_weight, self).requires_func(task=task, reqs=reqs, **kwargs)

    from columnflow.tasks.selection import MergeSelectionStats
    reqs["selection_stats"] = MergeSelectionStats.req_different_branching(
        task,
        branch=-1 if task.is_workflow() else 0,
    )


@normalized_murmuf_weight.setup
def normalized_murmuf_weight_setup(self: Producer, task: law.Task, inputs: dict, **kwargs) -> None:
    super(normalized_murmuf_weight, self).setup_func(task=task, inputs=inputs, **kwargs)

    # load the selection stats
    selection_stats = task.cached_value(
        key="selection_stats",
        func=lambda: inputs["selection_stats"]["stats"].load(formatter="json"),
    )
    
    # save average weights
    self.average_mu_weights = {
        weight_name: safe_div(selection_stats[f"sum_{weight_name}"], selection_stats["num_events"])
        for weight_name in self.mu_weight_names
    }



# ------------------------------------- #
#            isr and fsr weights        #
# ------------------------------------- #
@producer(
    uses={ps_weights.PRODUCES},
    mc_only=True,
)
def normalized_ps_weight(self: Producer, events: ak.Array, **kwargs) -> ak.Array:
    for weight_name in self.ps_weight_names:
        # create the normalized weight
        avg = self.average_ps_weights[weight_name]
        normalized_weight = events[weight_name] / avg

        # store it
        events = set_ak_column_f32(events, f"normalized_{weight_name}", normalized_weight)

    return events


@normalized_ps_weight.post_init
def normalized_ps_weight_post_init(self: Producer, task: law.Task, **kwargs) -> None:
    super(normalized_ps_weight, self).post_init_func(task=task, **kwargs)

    # remember ps weight columns to read and produce
    self.ps_weight_names = {
        weight_name
        for weight_name in map(str, self[ps_weights].produced_columns)
        if (
            "weight" in weight_name and
            (task.global_shift_inst.is_nominal or not weight_name.endswith(("_up", "_down")))
        )
    }
    # adjust columns
    self.uses.clear()
    self.uses |= self.ps_weight_names
    self.produces |= {f"normalized_{weight_name}" for weight_name in self.ps_weight_names}


@normalized_ps_weight.requires
def normalized_ps_weight_requires(self: Producer, task: law.Task, reqs: dict, **kwargs) -> None:
    super(normalized_ps_weight, self).requires_func(task=task, reqs=reqs, **kwargs)

    from columnflow.tasks.selection import MergeSelectionStats
    reqs["selection_stats"] = MergeSelectionStats.req_different_branching(
        task,
        branch=-1 if task.is_workflow() else 0,
    )


@normalized_ps_weight.setup
def normalized_ps_weight_setup(self: Producer, task: law.Task, inputs: dict, **kwargs) -> None:
    super(normalized_ps_weight, self).setup_func(task=task, inputs=inputs, **kwargs)

    # load the selection stats
    selection_stats = task.cached_value(
        key="selection_stats",
        func=lambda: inputs["selection_stats"]["stats"].load(formatter="json"),
    )

    # save average weights
    self.average_ps_weights = {
        weight_name: safe_div(selection_stats[f"sum_{weight_name}"], selection_stats["num_events"])
        for weight_name in self.ps_weight_names
    }


# ------------------------------------------------ #
# Z-Pt reweighting (from ROOT for 2018UL, using    #
# JSON for Run 3                                   #
# ------------------------------------------------ #

@producer(
    uses={
        "GenZ.pt", "GenZ.mass",
    },
    produces={
        "z_pt_weight", "z_pt_weight_up", "z_pt_weight_down",
    },
    mc_only=True,
)
def zpt_reweight(
        self: Producer,
        events: ak.Array,
        **kwargs,
) :
    # if no gen particle found, all fields of GenZ will be zero
    # Those events will have nominal zpt rewt = 1.0
    # the same will be applied also for the evnts outside the range

    is_outside_range = (
        ((events.GenZ.pt == 0.0) & (events.GenZ.mass == 0.0))
        | ((events.GenZ.pt >= 1000.0) | (events.GenZ.mass >= 1500.0))
    )

    # for safety
    zm  = ak.where(events.GenZ.mass > 1500.0, 1499.99, events.GenZ.mass)
    zpt = ak.where(events.GenZ.pt > 1000.0, 999.99, events.GenZ.pt)

    sf_nom = ak.where(is_outside_range,
                      1.0,
                      self.zpt_corrector.evaluate(zm,zpt))

    events = set_ak_column(events, "z_pt_weight", sf_nom, value_type=np.float32)

    sf_up   = ak.where(is_outside_range, 1.0, 1.67 * sf_nom)
    events = set_ak_column(events, "z_pt_weight_up", sf_up, value_type=np.float32)
    sf_down = ak.where(is_outside_range, 1.0, 0.33 * sf_nom)
    events = set_ak_column(events, "z_pt_weight_down", sf_down, value_type=np.float32)    
    
    return events


@zpt_reweight.requires
def zpt_reweight_requires(self: Producer,
                          task: law.Task,
                          reqs: dict) -> None:
    if "external_files" in reqs:
        return
    
    from columnflow.tasks.external import BundleExternalFiles
    reqs["external_files"] = BundleExternalFiles.req(task)

@zpt_reweight.setup
def zpt_reweight_setup(
        self: Producer,
        task: law.Task,
        reqs: dict,
        inputs: dict,
        reader_targets: law.util.InsertableDict,
) -> None:
    bundle = reqs["external_files"]
    zpt_file = bundle.files.zpt_rewt_corr
    path = zpt_file.path
    
    import correctionlib

    if path.endswith('root'):
        import uproot
        from correctionlib import schemav2
        
        with uproot.open(path) as root_file:
            values, pt_edges, mass_edges = root_file["zptmass_weight"].to_numpy(
                flow=False,
            )

        correction = schemav2.Correction(
            name="zptreweight",
            version=1,
            inputs=[
                schemav2.Variable(name="mass", type="real"),
                schemav2.Variable(name="pt", type="real"),
            ],
            output=schemav2.Variable(name="weight", type="real"),
            data=schemav2.MultiBinning(
                nodetype="multibinning",
                inputs=["mass", "pt"],
                edges=[mass_edges.tolist(), pt_edges.tolist()],
                content=values.T.ravel().tolist(),
                flow="clamp",
            ),
        )
        schema = schemav2.CorrectionSet(schema_version=2, corrections=[correction])
        correction_set = correctionlib.CorrectionSet.from_string(
            schema.model_dump_json(exclude_none=True),
        )
        self.zpt_corrector    = correction_set["zptreweight"]

    else:
        correctionlib.highlevel.Correction.__call__ = correctionlib.highlevel.Correction.evaluate
        correction_set = correctionlib.CorrectionSet.from_string(
            zpt_file.load(formatter="gzip").decode("utf-8"),
        )
        self.zpt_corrector    = correction_set["DY_pTll_reweighting"]
            
    
    #correction_set = correctionlib.CorrectionSet.from_string(
    #    bundle.files.zpt_rewt_v2_sf.load(formatter="gzip").decode("utf-8"),
    #)
