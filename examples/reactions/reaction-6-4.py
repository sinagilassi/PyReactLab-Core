# import libs
from pyreactlab_core.models.reaction import Reaction
from pythermodb_settings.models import Component
# ! print
from examples.utils.tools import print_reaction_analysis

# NOTE: NaCl dissolution reaction
component_nacl_s = Component(
    name="Sodium Chloride",
    formula="NaCl",
    state="s"
)
component_na_ion = Component(
    name="Sodium Ion",
    formula="Na{+}",
    state="aq"
)
component_cl_ion = Component(
    name="Chloride Ion",
    formula="Cl{-}",
    state="aq"
)

components_nacl = [
    component_nacl_s,
    component_na_ion,
    component_cl_ion,
]

reaction_nacl = Reaction(
    name="NaCl Dissolution",
    reaction="NaCl(s) => Na{+}(aq) + Cl{-}(aq)",
    components=components_nacl,
)

# NOTE: print analysis
print_reaction_analysis(reaction_nacl)
