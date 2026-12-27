"""Build the DeepVariant toolchain for v1.36 on KCL CREATE, once.

    MYCOAMR_DV_ROOT=/scratch/users/$USER/mycoamr/dv python3 hpc/setup_v136_dv.py

The install body is taken from kaggle/deepvariant_v136_1, which already builds
DeepVariant WITHOUT a container -- micromamba plus pip plus the official GCS
release binaries -- which is the only way it could work here, since CREATE has
no apptainer, singularity, podman or docker. That notebook also carries two
hard-won fixes worth keeping verbatim: GNU parallel is required by
run_deepvariant's make_examples sharding, and every Bazel zipapp hardcodes
PYTHON_BINARY = '/usr/bin/python3' and must be rewritten to the env's 3.10
interpreter or it re-execs under the system python and dies.

Relocated out of per-node /tmp into shared scratch so the array's tasks share
one install rather than each downloading TensorFlow again.

All four hosts it needs were checked reachable from CREATE on 2026-12-27:
micro.mamba.pm, pypi.org, storage.googleapis.com and raw.githubusercontent.com.
"""

import json
import os
import subprocess
import urllib.request

ROOT = os.environ.get("MYCOAMR_DV_ROOT", os.getcwd() + "/dv")
os.makedirs(ROOT + "/bin", exist_ok=True)

# DeepVariant from official GCS release binaries (bioconda package ships no
# binaries - its recipe's binary install is commented out; pip has no wheel).
# Layout mirrors the Docker image: $DL/bin/{make_examples,call_variants,
# postprocess_variants} zipapps + $DL/models/wgs savedmodel, with the
# upstream runner patched from /opt/deepvariant to $DL.
import glob, os, shutil
# NOT `tar -xj`: CREATE's login node has no bzip2, so the pipe the notebook
# used fails there. python3's tarfile reads bz2 natively.
if not os.path.exists(ROOT + "/bin/micromamba"):
    urllib.request.urlretrieve(
        "https://micro.mamba.pm/api/micromamba/linux-64/latest", ROOT + "/mm.tar.bz2"
    )
    import tarfile
    tarfile.open(ROOT + "/mm.tar.bz2", "r:bz2").extract("bin/micromamba", ROOT)
    os.chmod(ROOT + "/bin/micromamba", 0o755)
# GNU parallel is required by run_deepvariant (make_examples sharding:
# `seq 0 N | parallel ... make_examples --task {}`); the original env omitted
# it, consistent with the ~5s exit-1 failures after the env print in the log.
if not os.path.exists(ROOT + "/dvenv/bin/bwa"):
    subprocess.run(ROOT + "/bin/micromamba create -y -p " + ROOT + "/dvenv -c bioconda -c conda-forge python=3.10 bwa samtools parallel", shell=True, check=True)
DV_PREFIX = subprocess.check_output([ROOT + "/bin/micromamba", "run", "-p", ROOT + "/dvenv", "bash", "-c", "echo $CONDA_PREFIX"], text=True).strip()
print("DV_PREFIX", DV_PREFIX)
subprocess.run([DV_PREFIX + "/bin/pip", "install", "--quiet", "tensorflow==2.16.1", "pysam", "etils[epath]", "ml_collections", "intervaltree", "pillow", "psutil", "IPython", "mock"], check=True)
BASE = "https://storage.googleapis.com/deepvariant"
DL = ROOT + "/deepvariant-1.10.0"
os.makedirs(DL + "/bin", exist_ok=True)
os.makedirs(DL + "/models/wgs/variables", exist_ok=True)
os.makedirs(DL + "/models/wgs_small", exist_ok=True)
for name in ("make_examples", "call_variants", "postprocess_variants", "vcf_stats_report", "runtime_by_region_vis"):
    urllib.request.urlretrieve(f"{BASE}/binaries/DeepVariant/1.10.0/DeepVariant-1.10.0/{name}.zip", f"{DL}/bin/{name}.zip")
    with open(f"{DL}/bin/{name}", "w") as fh:
        fh.write(f"#!/bin/sh\nexec {DV_PREFIX}/bin/python -u {DL}/bin/{name}.zip \"$@\"\n")
    os.chmod(f"{DL}/bin/{name}", 0o755)

# CRITICAL FIX (2026-12-15 failure): each Bazel zipapp's __main__.py hardcodes
# PYTHON_BINARY = '/usr/bin/python3' and re-execs itself with the SYSTEM
# python (Kaggle: 3.13, no pysam, and its tfrecord_reader.so reference to
# _PyThreadState_UncheckedGet is undefined there), silently ignoring the
# dv-env python the wrapper scripts above invoke. Rewrite PYTHON_BINARY in
# every zipapp to the dv-env interpreter (python=3.10, per upstream docs).
import zipfile as _zipfile
for _name in ("make_examples", "call_variants", "postprocess_variants", "vcf_stats_report", "runtime_by_region_vis"):
    _zp = f"{DL}/bin/{_name}.zip"
    _zin = _zipfile.ZipFile(_zp)
    _patched = _zp + ".patched"
    with _zipfile.ZipFile(_patched, "w", _zipfile.ZIP_DEFLATED) as _zout:
        for _item in _zin.infolist():
            _data = _zin.read(_item.filename)
            if _item.filename == "__main__.py":
                _old = b"PYTHON_BINARY = '/usr/bin/python3'"
                assert _old in _data, f"{_name}: PYTHON_BINARY pattern not found in __main__.py"
                _data = _data.replace(_old, f"PYTHON_BINARY = '{DV_PREFIX}/bin/python'".encode())
            _zout.writestr(_item, _data)
    _zin.close()
    os.replace(_patched, _zp)
    print("patched zipapp interpreter:", _name, flush=True)
SM = f"{BASE}/models/DeepVariant/1.10.0/savedmodels/deepvariant.wgs.savedmodel"
for fname in ("fingerprint.pb", "model.example_info.json", "saved_model.pb"):
    urllib.request.urlretrieve(f"{SM}/{fname}", f"{DL}/models/wgs/{fname}")
for fname in ("variables.data-00000-of-00001", "variables.index"):
    urllib.request.urlretrieve(f"{SM}/variables/{fname}", f"{DL}/models/wgs/variables/{fname}")
urllib.request.urlretrieve(f"{BASE}/models/DeepVariant/1.10.0/smallmodels/deepvariant.wgs.smallmodel/model.keras", f"{DL}/models/wgs_small/model.keras")
jpath = DL + "/models/wgs/model.example_info.json"
j = json.load(open(jpath))
flags = j.get("flags_for_calling", {})
if "trained_small_model_path" in flags:
    flags["trained_small_model_path"] = DL + "/models/wgs_small/model.keras"
    json.dump(j, open(jpath, "w"))
urllib.request.urlretrieve("https://raw.githubusercontent.com/google/deepvariant/r1.10/scripts/run_deepvariant.py", DL + "/run_deepvariant.py")
src = open(DL + "/run_deepvariant.py").read().replace("/opt/deepvariant/bin", DL + "/bin").replace("/opt/models/wgs", DL + "/models/wgs")
open(DL + "/run_deepvariant.py", "w").write(src)
os.makedirs(ROOT + "/dv_shim", exist_ok=True)
with open(ROOT + "/dv_shim/run_deepvariant", "w") as fh:
    fh.write(f"#!/bin/sh\nexec {DV_PREFIX}/bin/python -u {DL}/run_deepvariant.py \"$@\"\n")
os.chmod(ROOT + "/dv_shim/run_deepvariant", 0o755)
os.environ["PATH"] = ROOT + "/dv_shim:" + DV_PREFIX + "/bin:" + os.environ["PATH"]
for tool in ("bwa", "samtools", "run_deepvariant"):
    print(tool, shutil.which(tool))
assert shutil.which("run_deepvariant"), "run_deepvariant shim missing"

# Diagnostics (the 2026-12-15 failure died ~5s after the env print with its
# stdout block-buffered, so Kaggle captured no child error): verify the
# runner, the sharding tools, and that each binary zipapp actually starts.
print(shutil.which("run_deepvariant"), shutil.which("parallel"), shutil.which("seq"))
_v = subprocess.run([DV_PREFIX + "/bin/python", "-u", DL + "/run_deepvariant.py", "--version"],
                    capture_output=True, text=True, timeout=300)
print("run_deepvariant --version rc", _v.returncode, (_v.stdout + _v.stderr)[:300])
for _b in ("make_examples", "call_variants", "postprocess_variants"):
    _r = subprocess.run([DL + "/bin/" + _b, "--helpshort"], capture_output=True, text=True, timeout=300)
    print(_b, "rc", _r.returncode, (_r.stdout + _r.stderr)[:300].replace(chr(10), " | "))
    _out = _r.stdout + _r.stderr
    # absl --helpshort prints the flags help and exits rc=1 by design;
    # a healthy binary shows the help text with no traceback.
    assert "Traceback" not in _out and "ModuleNotFoundError" not in _out and "ImportError" not in _out, f"{_b} --helpshort rc={_r.returncode}: {_out[:800]}"


print("DV_ROOT", ROOT)
print("DV_PREFIX", DV_PREFIX)
print("SETUP_OK")
