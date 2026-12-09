"""Runs every check and writes the outputs to ../outputs. Usage: python scripts/run_all.py [--with-search]
verify.py, interpolate.py and dvr_example.py need only the Python standard library.
audit_volkova.py and density.py need numpy; find_certificates.py (optional, --with-search) needs numpy and scipy."""
import subprocess, sys, os
here = os.path.dirname(os.path.abspath(__file__)); out = os.path.join(here, "..", "outputs")
jobs = ["verify.py", "interpolate.py", "dvr_example.py", "audit_volkova.py", "density.py"]
if "--with-search" in sys.argv: jobs.insert(0, "find_certificates.py")
ok = True
for j in jobs:
    print(f"== {j}", flush=True)
    r = subprocess.run([sys.executable, os.path.join(here, j)], capture_output=True, text=True)
    open(os.path.join(out, j.replace(".py", ".txt")), "w", encoding="utf8").write(r.stdout + r.stderr)
    print(r.stdout[-1500:] + r.stderr[-1500:]); ok &= r.returncode == 0
    if r.returncode: print(f"!! {j} exited with code {r.returncode}")
print("ALL SCRIPTS FINISHED" + ("" if ok else " (WITH ERRORS)"))
sys.exit(0 if ok else 1)
