import argparse
from os import makedirs, listdir
import numpy as np

# Goal: Create command line strings to run simulations with different plasticity rules

# seed = "Tim3Hz"
# rule = [0.1, 0.1, 0, 0, 0, 0,
#         0.1, 0.1, 0, 0, 0, 0,
#         0.02, 0.02, -0.12, 0, 1, 1,
#         0.1, 0.1, 0, 0, 0, 0]

# seed = "2e6e68ea9934dc24b17bcab02be3aa5f"
# rule = [0.0867743, 0.03522846, 0.61008406, -0.50498402, -0.64973915, -0.11445756,
# 0.09257689,  0.07672118,  0.76202708, -0.52310228,  0.79630494, -0.78929722,
# 0.04566715,  0.05600375, -0.9496876,   1.12539899, 1.54418397,  1.87142873,
# 0.06828202,  0.09471198, -0.91968691,  0.50658,     0.80093318,  0.98172873,
# 5.79173517]

seed = "Tim3Hz_tau40ms"
rule = [0.1, 0.1, 0, 0, 0, 0,
        0.1, 0.1, 0, 0, 0, 0,
        0.04, 0.04, -0.12, 0, 0.5, 0.5,
        0.1, 0.1, 0, 0, 0, 0]

# seed = "Tim3Hz_halfHebb"
# rule = [0.1, 0.1, 0, 0, 0, 0,
#         0.1, 0.1, 0, 0, 0, 0,
#         0.02, 0.02, -0.12, 0.06, 0.5, 0.5,
#         0.1, 0.1, 0, 0, 0, 0]
        
call_string = "path_to_file/sim_seqHysteresis_IF_EEEIIEII_6pPol --ID " + str(seed) 

rule_string = " --ruleEE a" + "{}" + "a" + "{}"
rule_string += "a" + "{}" + "a" + "{}" + "a" + "{}" + "a" + "{}" + "a"
rule_string += " --ruleEI a" + "{}" + "a" + "{}"
rule_string += "a" + "{}" + "a" + "{}" + "a" + "{}" + "a" + "{}" + "a"
rule_string += " --ruleIE a" + "{}" + "a" + "{}"
rule_string += "a" + "{}" + "a" + "{}" + "a" + "{}" + "a" + "{}" + "a"
rule_string += " --ruleII a" + "{}" + "a" + "{}"
rule_string += "a" + "{}" + "a" + "{}" + "a" + "{}" + "a" + "{}" + "a"

rule_str = rule_string.format(*list(rule))
print(call_string + rule_str)