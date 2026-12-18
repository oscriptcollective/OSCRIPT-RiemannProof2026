"""
run_quick_checks.py  -  runs every quick script in this folder, one after another,
and saves everything they print to QUICK_CHECKS_RESULTS.txt.

    py run_quick_checks.py

(The long preregistered test is separate:  py lattice_mirror.py)
"""
import subprocess, sys, os, time
HERE=os.path.dirname(os.path.abspath(__file__))
scripts=["lat.py","tri.py","sixfold.py","wind.py","triad_sign.py","quarter.py","horizon_q8.py",
         "triads.py","ring.py","phased_ring2.py","group_lift.py","ihara_clock.py","cayley_G.py","modular_time.py","horizon_residue.py","evaporation.py","z6.py","which_su2.py","generation_test.py","horizon_pin.py","graviweak_test.py","quadrant_test.py","proton_mass_test.py","quaternion_gas.py","polar_seam.py","balance.py","control_toll.py","engine_primes.py","abc_multiplicity.py","koide_phase.py","evert_twice.py","time_from_imbalance.py","decay_angle_census.py","unpairable.py"]
out=[]
for s in scripts:
    print(f"=== {s} ...",flush=True); t=time.time()
    r=subprocess.run([sys.executable,os.path.join(HERE,s)],capture_output=True,text=True,cwd=HERE)
    block=f"\n{'='*70}\n{s}  ({time.time()-t:.0f}s)\n{'='*70}\n{r.stdout}{r.stderr}"
    print(block); out.append(block)
open(os.path.join(HERE,"QUICK_CHECKS_RESULTS.txt"),"w",encoding="utf-8").write("".join(out))
print("\nSaved QUICK_CHECKS_RESULTS.txt")
