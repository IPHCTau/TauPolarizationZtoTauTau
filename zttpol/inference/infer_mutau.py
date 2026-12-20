# coding: utf-8

from columnflow.inference import ParameterType, ParameterTransformation, inference_model


# The muon–tau producer fills omegabar_2 for these decay modes.
DECAY_MODES = {
    "pi"  : "pi_2",
    "rho" : "rho_2",
    "a1"  : "a1dm10_2",
}
VARIABLES = {
    "pi"  : "omegabar_2",
    "rho" : "omegavis_2",
    "a1"  : "omegabar_2",
}

# Datacard process name -> (config process, input datasets).
BACKGROUND_PROCESSES = {
    "Top": ("top", [
        "tt_sl_powheg", "tt_dl_powheg", "tt_fh_powheg",
        "st_tchannel_t_powheg", "st_tchannel_tbar_powheg",
        "st_tw_t_powheg", "st_tw_tbar_powheg",
    ]),
    "multiboson": ("multiboson", [
        "ww_dl_powheg", "ww_sl_powheg",
        "wz_wlnu_zll_powheg", "wz_wqq_zll_powheg", "wz_wlnu_zqq_powheg",
        "zz_zqq_zll_powheg", "zz_zll_zll_powheg",
        "www_amcatnlo", "wwz_amcatnlo", "wzz_amcatnlo", "zzz_amcatnlo",
        "ewk_wp_lnu_madgraph", "ewk_wm_lnu_madgraph",
        "ewk_z_ll_madgraph",
    ]),
    "W": ("w_lnu", ["wj_incl_madgraph"]),
    "Higgs": ("higgs", ["h_ggf_htt_powheg", "zh_htt_powheg", "wph_htt_powheg", "wmh_htt_powheg"]),
    "DY_ll": ("dy_2e_or_2mu_m50toinf_nj", ["dy_lep_m50_amcatnlo"]),
}

SIGNAL_PROCESSES = {
    "DY_2tau_minus": "dy_2tau_m50toinf_nj_LHEspin_minus",
    "DY_2tau_plus": "dy_2tau_m50toinf_nj_LHEspin_plus",
}



@inference_model
def infer_mutau(self):
    """Build one signal-region card per decay mode. Run with --hist-hooks qcd."""
    config_inst, = self.config_insts
    config_name = config_inst.name
    variable = "omegabar_2"
    data_datasets = [f"data_single_mu_{era}" for era in "ABCD"]

    for mode, category_suffix in DECAY_MODES.items():
        variable = VARIABLES.get(mode)
        config_inst.get_variable(variable)
        category = f"mutau__real_2__SR__{category_suffix}"
        config_inst.get_category(category)
        self.add_category(
            f"mutau_{mode}",
            config_data={
                config_name: self.category_config_spec(
                    category=category,
                    variable=variable,
                    data_datasets=data_datasets,
                ),
            },
            mc_stats=True,
        )

    def add_process(name, config_process, datasets, **kwargs):
        self.add_process(
            name,
            config_data={
                config_name: self.process_config_spec(
                    process=config_process,
                    mc_datasets=datasets,
                ),
            },
            **kwargs,
        )

    for name, (process, datasets) in BACKGROUND_PROCESSES.items():
        add_process(name, process, datasets)
    for name, process in SIGNAL_PROCESSES.items():
        add_process(name, process, ["dy_2tau_m50_amcatnlo"], is_signal=True)
    add_process("qcd", "qcd", [], is_dynamic=True)

    # Read the correlated luminosity components from the analysis config.
    mc_processes = [*BACKGROUND_PROCESSES, *SIGNAL_PROCESSES]
    lumi = config_inst.x.luminosity
    for name in lumi.uncertainties:
        self.add_parameter(
            name,
            type=ParameterType.rate_gauss,
            effect=lumi.get(names=name, direction=("down", "up"), factor=True),
            process=mc_processes,
        )

    # Baseline normalization uncertainties from the existing Z→ττ model.
    for name, effect, processes in (
        ("xs_DY", 1.056, ["DY_ll", *SIGNAL_PROCESSES]),
        ("xs_TT", 1.042, ["TT"]),
        ("xs_VV_ST", 1.05, ["VV", "ST"]),
        ("xs_EWKZ", 1.04, ["EWKZ"]),
        ("norm_W", 1.20, ["W"]),
        ("xs_W", 1.04, ["W"]),
        ("norm_qcd", 1.10, ["qcd"]),
    ):
        self.add_parameter(
            name,
            type=ParameterType.rate_gauss,
            effect=effect,
            process=processes,
        )

    # Pileup uncertainty (correlated across all processes).
    self.add_parameter(
        "PU",
        type=ParameterType.shape,
        config_data={config_name: self.parameter_config_spec(shift_source="minbias_xs")},
        process="!qcd",
    ) 

    # Muon corrections
    self.add_parameter(
        "muon_id",
        type=ParameterType.shape,
        config_data={config_name: self.parameter_config_spec(shift_source="mu_id")},
        process="!qcd",
    )

    self.add_parameter(
        "muon_iso",
        type=ParameterType.shape,
        config_data={config_name: self.parameter_config_spec(shift_source="mu_iso")},
        process="!qcd",
    )


    # Tau ID and energy scale uncertainties
    tau_id_sources = [f"tau_{uncertainty}" for uncertainty in config_inst.x.tau_unc_names]

    # Tau energy scale uncertainties
    # todo: add tau energy scale uncertainties

    # trigger efficiency uncertainties
    use_cross_trigger = config_inst.x("use_muon_cross_trigger", True)
    trigger_sources = []
    for leg in config_inst.x.trigger_legs:
        if leg == "mu" or use_cross_trigger:
            trigger_sources.append(f"trigger_{leg}")

    tau_shape_sources = tau_id_sources + trigger_sources

    for shift_source in tau_shape_sources:
        self.add_parameter(
            shift_source,
            type=ParameterType.shape,
            config_data={
                config_name: self.parameter_config_spec(
                    shift_source=shift_source,
                ),
            },
            process="!qcd",
        )

