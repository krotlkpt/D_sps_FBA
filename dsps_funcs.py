import cobra
import pandas as pd

def aggregate_costs(model: cobra.Model, met: str):
    with model:
        model.add_boundary(model.metabolites.get_by_id(met), type="demand")
        model.objective = "EX_photon_e1_e"
        model.reactions.get_by_id(f"DM_{met}").lower_bound = 1
        
        FNOR_var = cobra.flux_analysis.variability.flux_variability_analysis(
            model,
            reaction_list=["FNOR", "EX_o2_e"],
            loopless="cycleFreeFlux"
        )
        min_FNOR = FNOR_var.loc["FNOR", "minimum"]
        max_FNOR = FNOR_var.loc["FNOR", "maximum"]

        if FNOR_var.loc["EX_o2_e", "minimum"]-FNOR_var.loc["EX_o2_e", "maximum"] > 1e-6:
            print(f"Warning: EX_o2_e has a range of {FNOR_var.loc['EX_o2_e', 'minimum']} to {FNOR_var.loc['EX_o2_e', 'maximum']} for {met}")
            quit()

        sol = model.optimize()

        model.reactions.FNOR.bounds = (-1000, FNOR_var.loc["FNOR", "minimum"])
        sol_1 = model.optimize()

        model.reactions.FNOR.bounds = (FNOR_var.loc["FNOR", "maximum"], 1000)
        sol_2 = model.optimize()

        
        if sol_1.status != "optimal" or sol_2.status != "optimal":
            print(f"Optimization failed for {met}")
            return pd.Series({
                "metabolite": model.metabolites.get_by_id(met).name,
                "photon_cost": None,
                "atp_cost": None,
                "nadph_cost_min": None,
                "nadph_cost_max": None,
                "electron pairs (O₂)": None,
                "electron pairs (H₂O splitting)": None,
                # "atp_nadph_ratio_min": None,
                # "atp_nadph_ratio_max": None
                "atp/e pairs ratio": None
            })

    atp_cost = (sol.fluxes['ATPSu'] + sol.fluxes['ATPS4rpp_1'])*3



    atp_nadph_ratios = sorted([
        atp_cost / nadph if nadph != 0 else float('inf') for nadph in [min_FNOR, max_FNOR]
    ])
    

    photon_cost = sol.fluxes['EX_photon_e1_e']

    electrons = 4.0 * sol.fluxes['EX_o2_e']/2
    electrons_from_water = 4.0 * sol.fluxes['PR0043']/2

    atp_e_ratio = atp_cost / electrons if electrons != 0 else float('inf')
    
    met_row = pd.Series({
        "metabolite": model.metabolites.get_by_id(met).name,
        "photon_cost": -photon_cost,
        "atp_cost": atp_cost,
        "nadph_cost_min": min_FNOR,
        "nadph_cost_max": max_FNOR,
        "electron pairs (O₂)": electrons,
        "electron pairs (H₂O splitting)": electrons_from_water,
        # "atp_nadph_ratio_min": atp_nadph_ratios[0],
        # "atp_nadph_ratio_max": atp_nadph_ratios[1]
        "atp/e pairs ratio": atp_e_ratio
    })
    # print(f"ATP for {met}:")
    # print(model.metabolites.atp_c.summary(solution=sol))

    return met_row


def table2_stats(model: cobra.Model, met: str):
    with model:
        model.add_boundary(model.metabolites.get_by_id(met), type="demand")
        model.reactions.get_by_id(f"DM_{met}").lower_bound = 1/model.metabolites.get_by_id(met).elements.get("C", 1)  # normalize to C-mol
        model.objective = "EX_biomass_e"

        sol = model.optimize()
        if sol.status != "optimal":
            print(f"Optimization failed for {met}")
            return pd.Series({
                "metabolite": model.metabolites.get_by_id(met).name,
                "growth": None,
                "rel. ATP demand": None,
                "tot. ATP demand": None,
                "nadph_cost_min": None,
                "nadph_cost_max": None,
                "electron pairs (O₂)": None,
                "electron pairs (H₂O splitting)": None,
                "atp/e pairs ratio": None,
                # "atp_nadph_ratio_min": None,
                # "atp_nadph_ratio_max": None,
                "ATP per C rel. BM": None,
                "electron pairs (O₂) per C rel. BM": None,
                # "NADPH per C rel. BM (min)": None,
                # "NADPH per C rel. BM (max)": None,
                "Photon cost": None,
                "CO₂ uptake": None
            })
        FNOR_var = cobra.flux_analysis.variability.flux_variability_analysis(
            model,
            reaction_list=[
                "FNOR",
                "ATPSu",
                "ATPS4rpp_1",
                "PR0035",
                "PR0043"
            ],
            loopless="cycleFreeFlux"
        )
        
    with model:
        model.objective = "EX_photon_e1_e"
        model.reactions.EX_biomass_e.lower_bound = sol.objective_value
        sol_no_prod = model.optimize()
        
        
    min_FNOR = FNOR_var.loc["FNOR", "minimum"]
    max_FNOR = FNOR_var.loc["FNOR", "maximum"]

    atp_cost = (sol.fluxes['ATPSu'] + sol.fluxes['ATPS4rpp_1'])*3

    electrons_from_water = 4.0 * sol.fluxes['PR0043']/2
    electrons = 4.0 * sol.fluxes['EX_o2_e']/2
    atp_per_e_pair = atp_cost / electrons if electrons != 0 else float('inf')

    atp_nadph_ratio = atp_cost / min_FNOR if min_FNOR != 0 else float('inf')
    atp_nadph_ratios = sorted([
        atp_cost / nadph if nadph != 0 else float('inf')
        for nadph in [min_FNOR, max_FNOR]
    ])

    atp_per_C = atp_cost / sol.fluxes["EX_co2_e"] * -1000
    nadph_per_C_min = min_FNOR / sol.fluxes["EX_co2_e"] * -1000
    nadph_per_C_max = max_FNOR / sol.fluxes["EX_co2_e"] * -1000
    electrons_per_C = electrons / sol.fluxes["EX_co2_e"] * -1000
    electrons_from_water_per_C = electrons_from_water / sol.fluxes["EX_co2_e"] * -1000
    cyc_flux = 2*FNOR_var.loc["PR0035", "minimum"]/(4*FNOR_var.loc["PR0043", "minimum"]) * 100

    photons = -sol.fluxes['EX_photon_e1_e']
    photons_no_prod = -sol_no_prod.fluxes['EX_photon_e1_e']


    met_row = pd.Series({
        "metabolite": model.metabolites.get_by_id(met).name,
        "growth": sol.objective_value,
        "rel. ATP demand": atp_per_e_pair,
        "tot. ATP demand": atp_cost,
        "nadph_cost_min": min_FNOR,
        "nadph_cost_max": max_FNOR,
        "electron pairs (O₂)": electrons,
        "electron pairs (H₂O splitting)": electrons_from_water,
        "atp/e pairs ratio": atp_per_e_pair,
        # "atp_nadph_ratio_min": atp_nadph_ratios[0],
        # "atp_nadph_ratio_max": atp_nadph_ratios[1],
        "ATP per C rel. BM": atp_per_C,
        # "NADPH per C rel. BM (min)": nadph_per_C_min,
        # "NADPH per C rel. BM (max)": nadph_per_C_max,
        "atp/e pairs ratio per C rel. BM": atp_per_e_pair,
        "electron pairs (O₂) per C rel. BM": electrons_per_C,
        "Photon cost": photons - photons_no_prod,
        "CO₂ uptake": -sol.fluxes["EX_co2_e"]
    })

    return met_row
