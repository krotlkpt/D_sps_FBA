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


def binary_find_photons(model, growth):
    """
    Find the photon uptake rate that results in the specified growth rate using binary search.
    """
    low = 0
    high = 1000  # Set a reasonable upper limit for photon uptake
    tolerance = 1e-6

    while high - low > tolerance:
        mid = (low + high) / 2
        model.reactions.get_by_id("EX_photon_e1_e").lower_bound = -mid
        solution = model.optimize()
        if solution.objective_value < growth:
            low = mid
        else:
            high = mid

    return (low + high) / 2


def binary_find_rate(model, growth, reaction_id):
    """
    Find the reaction rate that results in the specified growth rate using binary search.
    """
    low = 0
    high = 1000  # Set a reasonable upper limit for the reaction rate
    tolerance = 1e-6

    while high - low > tolerance:
        mid = (low + high) / 2
        model.reactions.get_by_id(reaction_id).lower_bound = mid
        obj_val = model.slim_optimize()
        # print(f"Testing {reaction_id} rate: {mid:.6f}, resulting growth: {obj_val:.6f}")
        if obj_val < growth or model.solver.status != 'optimal':
            high = mid
        else:
            low = mid

    return (low + high) / 2


def add_BM10(model):
    try:
        glycogen = model.metabolites.C00182_cyt
        bigg = False
    except AttributeError:
        glycogen = model.metabolites.glycogen_c
        bigg = True
    if not bigg:
        bm_glyc = cobra.Metabolite("B10_cyt", "R")
    else:
        bm_glyc = cobra.Metabolite("bm_glycogen_c", "R")
    bm_glyc.name = 'Glycogen component of biomass_cyt'
    bm_glyc.compartment = "cyt"
    model.add_metabolites([bm_glyc])

    bm10 = cobra.Reaction('BM0010')
    bm10.name = 'Glycogen component of biomass reaction'
    bm10.subsystem = 'biomass'
    bm10.lower_bound = 0
    bm10.upper_bound = 1000

    if not bigg:
        bm10.add_metabolites({
            model.metabolites.get_by_id('C00182_cyt'): -0.210311/.0345,
            model.metabolites.get_by_id('B10_cyt'): 1.0,
        })
    else:
        bm10.add_metabolites({
            model.metabolites.get_by_id('glycogen_c'): -0.210311/.0345,
            model.metabolites.get_by_id('bm_glycogen_c'): 1.0,
        })

    model.add_reactions([bm10])

    # glycogen = model.metabolites.C00182_cyt
    bof = model.reactions.BM0009
    bof.subtract_metabolites({
        glycogen: -0.21031
    })
    bof.add_metabolites({
        bm_glyc: -0.0345
    })

    return model


def update_glycogen(model, percent=3.45):
    try:
        model.reactions.get_by_id("BM0010")
    except KeyError:
        model = add_BM10(model)
    bof = model.reactions.BM0009
    try:
        _ = model.metabolites.C00182_cyt
        bigg = False
    except AttributeError:
        _ = model.metabolites.glycogen_c
        bigg = True
    if not bigg:
        glyc_component = model.metabolites.get_by_id("B10_cyt")
        extra_mets = [
            "C00002_cyt", "C00001_cyt", "B10_cyt"
        ]
    else:
        glyc_component = model.metabolites.get_by_id("bm_glycogen_c")
        extra_mets = [
            "atp_c", "h2o_c", "bm_glycogen_c"
        ]

    dif = (percent/100 + bof.metabolites[glyc_component]) * -1
    bof.subtract_metabolites({
        met: dif*bof.metabolites[met]/sum(
            [
                bof.get_coefficient(met)
                for met in bof.reactants
                if met.id not in extra_mets
            ]
        )
        for met in bof.reactants
        if met not in [
            model.metabolites.get_by_id(metid)
            for metid in extra_mets
        ]
    })
    bof.add_metabolites({
        glyc_component: dif
    })

    return model
