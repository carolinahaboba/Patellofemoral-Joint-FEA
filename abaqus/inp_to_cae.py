# -*- coding: utf-8 -*-
"""Optional: turn the generated Job-####.inp into a .cae to inspect (and run) it in Abaqus/CAE.

    abaqus cae noGUI=inp_to_cae.py -- Job-XXXX.inp model-XXXX.cae [cpus] [single|double]
(`python -m pfj cae "<patient folder path>"` runs this for you.)

The .cae holds the model imported from the .inp (named Model-XXXX) and a job with the same
name as the .inp (Job-XXXX), with the same number of CPUs and precision as `pfj run`.
Everything that happens is also written to inp_to_cae.log next to the .cae.
"""
import os
import sys
import traceback

LOG = []


def log(msg):
    print(msg)
    LOG.append(str(msg))


# Abaqus does not always pass the "--" separator on, so recognise the arguments by what they
# are instead of by their position: the .inp, the .cae, a CPU count and single/double.
argv = [a for a in sys.argv[1:] if a != "--"]
inp = [a for a in argv if a.lower().endswith(".inp")]
cae = [a for a in argv if a.lower().endswith(".cae")]
if not inp or not cae:
    raise SystemExit("usage: abaqus cae noGUI=inp_to_cae.py -- Job-XXXX.inp model-XXXX.cae "
                     "[cpus] [single|double]   (got %s)" % sys.argv)
inp, cae = os.path.abspath(inp[-1]), os.path.abspath(cae[-1])
nums = [a for a in argv if a.isdigit()]
cpus = int(nums[-1]) if nums else 1
double = any(a.lower() == "double" for a in argv)
job = os.path.splitext(os.path.basename(inp))[0]
name = "Model-" + job.replace("Job-", "")
try:
    from abaqus import mdb
    from abaqusConstants import ANALYSIS, SINGLE, DOUBLE_PLUS_PACK
    log("input file: %s (%s)" % (inp, "found" if os.path.exists(inp) else "NOT FOUND"))
    m = mdb.ModelFromInputFile(name=name, inputFileName=inp)
    m = mdb.models[name]
    log("imported model %s: %d parts, %d instances, %d steps (%s), %d boundary conditions, "
        "%d loads" % (name, len(m.parts), len(m.rootAssembly.instances), len(m.steps),
                      ", ".join(m.steps.keys()), len(m.boundaryConditions), len(m.loads)))
    if "Model-1" in mdb.models.keys() and len(mdb.models.keys()) > 1:
        del mdb.models["Model-1"]              # the empty default model
    try:
        mdb.Job(name=job, model=name, type=ANALYSIS, numCpus=cpus, numDomains=cpus,
                explicitPrecision=DOUBLE_PLUS_PACK if double else SINGLE)
        log("job %s created (%d CPUs, %s precision)" % (job, cpus, "double" if double else "single"))
    except Exception as e:                     # the model is still saved without a job
        log("job not created (%s) - create it in the Job module" % e)
    mdb.saveAs(pathName=cae)
    log("saved %s  (models in it: %s)" % (cae, ", ".join(mdb.models.keys())))
except Exception:
    log("FAILED:\n" + traceback.format_exc())
finally:
    with open(os.path.join(os.path.dirname(cae), "inp_to_cae.log"), "w") as f:
        f.write("\n".join(LOG) + "\n")
