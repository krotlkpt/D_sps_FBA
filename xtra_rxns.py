import cobra


syn6803 = cobra.io.read_sbml_model(
    "models/Synechocystis_6803_constrained.xml"
)
universal = cobra.io.read_sbml_model(
    "models/universal_model_io.sbml"
)

# Add the EFE reaction and the guanidine hydrolase reaction

(gua := universal.metabolites.get_by_id("M02035_c")).formula = "CH6N3"
gua.charge = 1
(ethe:= universal.metabolites.get_by_id("ethe_c")).formula = "C2H4"

efe_tomas = cobra.core.Reaction("EFE")
efe_tomas.name = "Ethylene Forming Enzyme (Tomas)"
efe_tomas.add_metabolites({
    syn6803.metabolites.get_by_id("akg_c"): -10,
    syn6803.metabolites.get_by_id("arg__L_c"): -3,
    syn6803.metabolites.get_by_id("o2_c"): -10,
    syn6803.metabolites.get_by_id("h_c"): -11,
    syn6803.metabolites.get_by_id("co2_c"): 24,
    universal.metabolites.get_by_id("ethe_c"): 7,
    syn6803.metabolites.get_by_id("succ_c"): 3,
    universal.metabolites.get_by_id("M02035_c"): 3,  # guanidine
    syn6803.metabolites.get_by_id("1pyr5c_c"): 3,
    syn6803.metabolites.get_by_id("h2o_c"): 10
})

gdmh = cobra.core.Reaction("GDMH")
gdmh.name = "Guanidine hydrolase"
gdmh.add_metabolites({
    syn6803.metabolites.get_by_id("h2o_c"): -1,
    universal.metabolites.get_by_id("M02035_c"): -1,  # Guanidine
    syn6803.metabolites.get_by_id("nh4_c"): 1,
    syn6803.metabolites.get_by_id("urea_c"): 1
})

sll1077 = cobra.core.Gene("sll1077")
sll1077.name = "G_sll1077"
sll1077.annotation["uniprot"] = "P73270"
sll1077.annotation["kegg.genes"] = "sll1077"
sll1077.annotation["sbo"] = "SBO:0000243"

gdmh.gene_reaction_rule = "sll1077"

ethe_rxns = [efe_tomas, gdmh]

# cyanophycin polymer sink:
skprecyanphy = cobra.Reaction("SK_precyanphy")
skprecyanphy.name = "Sink for pre-cyanophycin"
skprecyanphy.add_metabolites({
    syn6803.metabolites.get_by_id("precyanphy_c"): -1
})
skprecyanphy.bounds = (-1000, 0)

cyanphy_rxns = [skprecyanphy]

# create Isoprene Metabolite:
isp = cobra.Metabolite(
    id="isp_c",
    formula="C5H8",
    name="Isoprene",
    compartment="cyt"
)

# create isoprene synthetase:
IspS = cobra.Reaction(
    "ISPS",
    name="dimethylallyl-diphosphate diphosphate-lyase (isoprene-forming)"
)
IspS.add_metabolites({
    isp: 1,
    syn6803.metabolites.get_by_id("ppi_c"): 1,
    syn6803.metabolites.get_by_id("dmpp_c"): -1
})
IspS.gene_reaction_rule = '(BAF02831)'

isop_rxns = [IspS]

# Create limonene forming diphosphate-lyase:

universal.metabolites.get_by_id("limnen_c").formula = "C10H16"
limsyn = cobra.Reaction(
    "LIMSYN",
    name="limonene synthase"
)
limsyn.add_metabolites({
    syn6803.metabolites.get_by_id("grdp_c"): -1,
    syn6803.metabolites.get_by_id("ppi_c"): 1,
    universal.metabolites.get_by_id("limnen_c"): 1
})

limnene_rxns = [limsyn]

# Create 3-hydroxypropionate synthesis:

universal.metabolites.get_by_id("3hpp_c").formula = "C3H5O3"
universal.metabolites.get_by_id("3hpp_c").charge = -1

mcr = cobra.Reaction(
    "MCR",
    name="malonyl-CoA reductase"
)
mcr.add_metabolites({
    syn6803.metabolites.get_by_id("malcoa_c"): -1,
    syn6803.metabolites.get_by_id("nadph_c"): -2,
    syn6803.metabolites.get_by_id("h_c"): -2,
    syn6803.metabolites.get_by_id("nadp_c"): 2,
    universal.metabolites.get_by_id("3hpp_c"): 1,
    syn6803.metabolites.get_by_id("coa_c"): 1
})

threehpp_rxns = [mcr]

# create Bisabolene synthase:

bisab = cobra.Metabolite(
    id="bisab_c",
    formula="C15H24",
    name="Bisabolene",
    compartment="cyt"
)

mrbbs = cobra.Reaction(
    "MRBBS",
    name="bisabolene synthase"
)
mrbbs.add_metabolites({
    syn6803.metabolites.get_by_id("frdp_c"): -1,
    syn6803.metabolites.get_by_id("ppi_c"): 1,
    bisab: 1
})

bisab_rxns = [mrbbs]

# reactions for 1,2-Propanediol:
universal.reactions.get_by_id("LCADi_D").bounds = (-1000, 0)
universal.metabolites.lald__D_c.formula = "C3H6O2"
universal.metabolites.get_by_id("12ppd__R_c").formula = "C3H8O2"

prop_rxns = [
    universal.reactions.get_by_id("LCADi_D"),
    universal.reactions.get_by_id("PPDOy"),
]

# reactions for 2-Phenylethanol:
universal.metabolites.get_by_id("pacald_c").formula = "C8H8O"
universal.metabolites.get_by_id("2phetoh_c").formula = "C8H10O"

phe_rxns = [
    universal.reactions.get_by_id("PPYRDC"),
    universal.reactions.get_by_id("ALCD25yi"),
]

# Add p-Coumaric acid:
universal.metabolites.get_by_id("T4hcinnm_c").formula = "C9H7O3"
universal.metabolites.get_by_id("T4hcinnm_c").charge = -1
TyrAL = cobra.Reaction("TyrAL")
TyrAL.name = "Tyrosine ammonia-lyase"
TyrAL.add_metabolites({
    syn6803.metabolites.get_by_id("tyr__L_c"): -1,
    syn6803.metabolites.get_by_id("nh3_c"): 1,
    universal.metabolites.get_by_id("T4hcinnm_c"): 1
})

TyrAL_rxns = [TyrAL]

# reactions for isobutanol:
universal.metabolites.get_by_id("ibutoh_c").formula = "C4H10O"
universal.metabolites.get_by_id("iamoh_c").formula = "C5H12O"
universal.metabolites.get_by_id("2mppal_c").formula = "C4H8O"
universal.metabolites.get_by_id("ibutac_c").formula = "C6H12O2"

iso_rxns = [
    universal.reactions.get_by_id("3MOBDC"),
    universal.reactions.get_by_id("ALCD23yi"),
    universal.reactions.get_by_id("ACHLE2"),
]

# reactions for 3-Methyl-1-butanol:
universal.metabolites.get_by_id("3mbald_c").formula = "C5H10O"

iso_rxns += [
    universal.reactions.get_by_id("4MOPDC"),
    universal.reactions.get_by_id("ALCD24yi"),
]

# reactions for laurate:
universal.metabolites.get_by_id("ddca_c").formula = "C12H23O2"
universal.metabolites.get_by_id("ddca_c").charge = -1

lau_rxns = [
    universal.reactions.get_by_id("FA120ACPHi"),
]

# reactions for cetyl alcohol:
universal.metabolites.get_by_id("hdca_c").formula = "C16H31O2"
universal.metabolites.get_by_id("hdca_c").charge = -1
universal.metabolites.get_by_id("pmtcoa_c").formula = "C37H62N7O17P3S"
universal.metabolites.get_by_id("pmtcoa_c").charge = -4

palmoh = cobra.Metabolite(
    id="palmoh_c",
    formula="C16H34O",
    name="Palmityl alcohol",
    compartment="cyt"
)

far = cobra.Reaction("FAR", name="fatty acyl-CoA reductase")
far.add_metabolites({
    universal.metabolites.get_by_id("pmtcoa_c"): -1,
    syn6803.metabolites.get_by_id("nadph_c"): -2,
    syn6803.metabolites.get_by_id("h_c"): -2,
    syn6803.metabolites.get_by_id("nadp_c"): 2,
    syn6803.metabolites.get_by_id("coa_c"): 1,
    palmoh: 1
})
    


pal_rxns = [
    universal.reactions.get_by_id("FA160ACPHi"),
    universal.reactions.get_by_id("FACOAL160"),
    far
]

# reactions for C15 Alkane:
aar = cobra.Reaction("AAR", name="acyl-ACP reductase")
ado = cobra.Reaction("ADO", name="aldehyde-deformylating oxygenase")

universal.metabolites.get_by_id("hxdcal_c").formula = "C16H32O"

pentadec = cobra.Metabolite(
    id="pentadec_c",
    formula="C15H32",
    name="Pentadecane",
    compartment="cyt"
)

aar.add_metabolites({
    syn6803.metabolites.get_by_id("palmACP_c"): -1,
    syn6803.metabolites.get_by_id("nadph_c"): -1,
    syn6803.metabolites.get_by_id("h_c"): -1,
    syn6803.metabolites.get_by_id("nadp_c"): 1,
    syn6803.metabolites.get_by_id("ACP_c"): 1,
    universal.metabolites.get_by_id("hxdcal_c"): 1
})

ado.add_metabolites({
    universal.metabolites.get_by_id("hxdcal_c"): -1,
    syn6803.metabolites.get_by_id("h_c"): -1,
    syn6803.metabolites.get_by_id("o2_c"): -1,
    syn6803.metabolites.get_by_id("nadph_c"): -2,
    syn6803.metabolites.get_by_id("for_c"): 1,
    syn6803.metabolites.get_by_id("h2o_c"): 1,
    syn6803.metabolites.get_by_id("nadp_c"): 2,
    pentadec: 1
})

pentadec_rxns = [aar, ado]

# phosphate for 3pg:
phos_rxn = cobra.Reaction("SK_pi_c", name="Sink for phosphate")
phos_rxn.add_metabolites({
    syn6803.metabolites.get_by_id("pi_c"): -1
})
phos_rxn.bounds = (-1000, 0)

threepg_rxns = [phos_rxn]


# syn6803.add_reactions(
#     ethe_rxns + 
#     [IspS] +
#     prop_rxns +
#     [TyrAL] +
#     phe_rxns +
#     iso_rxns +
#     lau_rxns +
#     pal_rxns +
#     [limsyn] +
#     [mcr] +
#     [mrbbs]
# )



met_dict = {
    "Glycogen": ("glycogen_c", []),
    "Glycerol": ("glyc_c", []),
    "1,2-Propanediol": ("12ppd__R_c", prop_rxns),
    "Sucrose": ("sucr_c", []),
    "Glucosylglycerol": ("glcglyc_c", []),
    "p-Coumaric acid": ("T4hcinnm_c", TyrAL_rxns),
    "2-Phenylethanol": ("2phetoh_c", phe_rxns),
    "Pyruvic acid": ("pyr_c", []),
    "D-Lactate": ("lac__D_c", []),
    "Ethanol": ("etoh_c", []),
    "Isobutanol": ("ibutoh_c", iso_rxns),
    "3-Methyl-1-butanol": ("iamoh_c", iso_rxns),
    "Laurate": ("ddca_c", lau_rxns),
    "Alkane C15": ("pentadec_c", pentadec_rxns),
    "Cetyl alcohol": ("palmoh_c", pal_rxns),
    "PHB": ("phb_c", []),
    "3-Hydroxypropionate": ("3hpp_c", threehpp_rxns),
    "Citric acid": ("cit_c", []),
    "Oxoglutaric acid": ("akg_c", []),
    "Succinic acid": ("succ_c", []),
    "Fumaric acid": ("fum_c", []),
    "Malic acid": ("mal__L_c", []),
    "Ethylene": ("ethe_c", ethe_rxns),
    "Cyanophycin": ("cyanphy_c", cyanphy_rxns),
    "Isoprene": ("isp_c", isop_rxns),
    "Limonene": ("limnen_c", limnene_rxns),
    "Bisabolene": ("bisab_c", bisab_rxns),
    # "Guanidine": "M02035_c",
    "4-Aminobutanoic acid": ("4abut_c", []),
    "3-phosphoglycerate": ("3pg_c", threepg_rxns),
    "H2": ("h2_c", []),
}

syn6803.repair()
