# -*- coding: utf-8 -*-
"""Optional: turn the generated Job-####.inp into a .cae to inspect it in Abaqus/CAE.

    abaqus cae noGUI=inp_to_cae.py -- Job-XXXX.inp model-XXXX.cae
(`python -m pfj cae "<patient folder path>"` runs this for you.)
"""
import os
import sys
from abaqus import mdb

args = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else sys.argv[-2:]
inp, cae = args[0], args[1]
name = "Model-" + os.path.splitext(os.path.basename(inp))[0].replace("Job-", "")
mdb.ModelFromInputFile(name=name, inputFileName=inp)
if "Model-1" in mdb.models.keys() and len(mdb.models.keys()) > 1:
    del mdb.models["Model-1"]
mdb.saveAs(pathName=cae)
print("saved " + cae)
