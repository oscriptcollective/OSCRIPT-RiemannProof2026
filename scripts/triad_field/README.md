# Scripts for "Beneath the quarks: a field of triads" (The Edge of Eternity, section 15)

Install once:

    py -m pip install numpy scipy

Each script runs with one command and no settings. Each states its predictions at the top, written before it was first run, and saves what it prints to a matching `_results.txt` file. The results from the runs reported in the paper are included.

| Script | What it tests | Time |
|---|---|---|
| `py triad_strands_test.py` | Strands of +1/3 (PRO), -1/3 (CON) and 0 (balance) in triads: with PRO and CON never sharing a triad. Exact fractions. | seconds |
| `py borromean_braid_test.py` | The Borromean braid and its powers: linking, crossings, handedness, exact Jones polynomials | seconds |
| `py o_particle_toy.py` | Three quantum oscillators joined only three ways: can energy reach a resting oscillator? | about 4 minutes |
| `py o_particle_imbalance.py` | The vacuum shimmer in the lowest-energy state; slight imbalance (detuning) against sharing; patterned against chaotic | about 10 minutes |
| `py prime_races_ratio.py` | Fifteen prime races up to 10^8: does one ratio, imbalance over shimmer, decide who leads? | seconds |
| `py braid_to_clock.py` | Three-strand braids sent to the clock's group 2T x S3: spinor behaviour, where the fermion braid lands, handedness, and whether all 144 elements are reached | seconds |
| `py triad_network_test.py` | Spin-1/2 triads linked strand by strand: the leftover spin, two pairing inside while the third reaches out, binding of triads against pairs, and entanglement across the link | under a minute |
| `py ratio_that_holds.py` | One curve of imbalance against bond: solar neutrinos at four energies, the toy triad, quark mixing | seconds |

Notes. `o_particle_imbalance.py` runs at bond g = 0.02; the paper also reports a repeat at g = 0.04, which you can reproduce by changing the line `g = 0.02` to `g = 0.04`. `ratio_that_holds.py` contains the toy-triad numbers from both runs.
