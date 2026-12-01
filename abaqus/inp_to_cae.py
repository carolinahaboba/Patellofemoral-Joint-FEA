# -*- coding: utf-8 -*-
"""Optional: turn the generated Job-####.inp into a .cae to inspect (and run) it in Abaqus/CAE.

    abaqus cae noGUI=inp_to_cae.py -- Job-XXXX.inp model-XXXX.cae [cpus] [single|double]
(`python -m pfj cae "<patient folder path>"` runs this for you.)

The .cae holds the model imported from the .inp and a job with the same name as the .inp
(Job-XXXX), the same number of CPUs and the same precision as `python -m pfj run`.
"""
import os
import sys
from abaqus import mdb
from abaqusConstants import ANALYSIS, SINGLE, DOUBLE_PLUS_PACK, DEFAULT

args = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else sys.argv[-2:]
inp, cae = args[0], args[1]
cpus = int(args[2]) if len(args) > 2 else 1
double = len(args) > 3 and args[3].lower() == "double"
job = os.path.splitext(os.path.basename(inp))[0]
name = "Model-" + job.replace("Job-", "")
mdb.ModelFromInputFile(name=name, inputFileName=inp)
if "Model-1" in mdb.models.keys() and len(mdb.models.keys()) > 1:
    del mdb.models["Model-1"]
try:
    mdb.Job(name=job, model=name, type=ANALYSIS, numCpus=cpus, numDomains=cpus,
            explicitPrecision=DOUBLE_PLUS_PACK if double else SINGLE,
            nodalOutputPrecision=DEFAULT if not double else DEFAULT)
    print("job %s created (%d CPUs, %s precision)" % (job, cpus, "double" if double else "single"))
except Exception as e:                       # the model is still saved without a job
    print("job not created (%s) - create it in the Job module" % e)
mdb.saveAs(pathName=cae)
print("saved " + cae)
